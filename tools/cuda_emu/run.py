#!/usr/bin/env python3
"""obpm_cuda を GPU 無しで実行し、CPU 版 obpm と数値を比較する (Linux + gcc 専用)

  python3 tools/cuda_emu/run.py [--work <dir>] [--obpm bin/obpm] [--only <名前>] [--asan] [入力.ofd ...]
  python3 tools/cuda_emu/run.py --mpi [--work <dir>] [--obpm bin/obpm_mpi]   # MPI 版 (FDTD)

仕組み : .cu のカーネル起動 `k<<<g, b>>>(args)` を関数呼び出しに書き換え、CUDA ランタイムの
代わりに emu_cuda.h / emu.cpp を使って g++ でビルドする (obpm_emu)。カーネルは全スレッドを
順番に実行し、__syncthreads はコルーチンで再現する。入力を省略すると、下の CASES
(data/sample から断面・ステップ数を減らして作る) を実行する。

--mpi では obpm_cuda_mpi を同じ方法でビルドし、obpm_mpi との比較を tools/check_mpi_ranks.py に
任せる (領域分割を変えて実行する)。

--asan は AddressSanitizer を付けてビルドし、ホスト・デバイスの配列外アクセスでその場で止める。
未初期化の変数には、常に決まった値 (大きな負の数) を入れてビルドする。

分かること   : CUDA 版の式・配列の添字・転送の向き・ホスト側の配線が CPU 版と一致するか、
               ホストからデバイスメモリへの直接アクセス、未初期化の読み出し
分からないこと : スレッド間の競合 (順番に実行するため)、実機の丸め (FMA)・性能・メモリ不足。
               GPU 実機での確認の代わりにはならない
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import h5py
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
ASAN = False

CU = ["bpm/FDBPMpropagator.cu", "bpm/wabpm.cu", "src/cuda_Main.cu"] + [
    f"cuda/{n}.cu" for n in ("check_gpu", "cuda_memory", "info_gpu",
                             "memallocfree2_gpu", "memallocfree3_gpu", "solve_bpm")]

# (名前, 元のサンプル, 除く行の先頭, 加える行, 許容する相対差)
# 倍精度の経路は反復の打ち切り (相対 1e-10) と float での保存、近軸カーネルは float の丸めが差になる
WIRE = [(r"^([xy]mesh = \S+) (?:80|40) ", r"\1 50 "), (r"^zmesh = 0 (?:200 20e-6|50 5e-6)$", "zmesh = 0 12 1.2e-6"),
        (r" 0 (?:20|5)e-6$", " 0 1.2e-6")]
FIBER = [(r"^zmesh = 0 200 200e-6$", "zmesh = 0 12 12e-6"), (r" 0 200e-6$", " 0 12e-6")]
FV, VM, FB, SY = "fullvec_nanowire.ofd", "vector_modes.ofd", "fiber.ofd", "fullvec_symmetry.ofd"
NU, DR = "nonuniform_mesh.ofd", "dispersive_drude.ofd"
EDIT = {"yee_si_nanowire.ofd": [(r"^([xy]mesh = \S+) 36 ", r"\1 24 ")], FB: FIBER, NU: [(r"^ymesh = -20e-6 80 20e-6$", "ymesh = -20e-6 20 20e-6")],
        DR: [(r"^([xy]mesh = \S+) 80 ", r"\1 40 "), (r"^zmesh = 0 100 ", "zmesh = 0 10 ")]}   # 他は WIRE
CASES = [
    ("fullvec_mode0", FV, (), (), 1e-6),
    ("fullvec_angle30", FV, ("polarization",), ("polarization = full 30",), 1e-6),
    ("fullvec_gauss_pml", FV, ("launch",), ("beam = 0.6e-6", "pml = 0.4e-6"), 1e-6),
    ("fullvec_superposition", VM, ("modes",), ("launch = mode 0 2:0.5",), 1e-6),
    ("fullvec_wideangle1", FV, (), ("wideangle = 1",), 1e-6),
    ("fullvec_wideangle2", FV, (), ("wideangle = 2",), 1e-5),
    ("fullvec_evdamp_frames", FV, (), ("evdamp = 0.1", "frames = 5 complex"), 1e-6),
    ("fullvec_tpa_sweep", FV, (), ("tpa = 3 100", "powersweep = 1 1000 3 log"), 1e-6),
    ("fullvec_modes_excite30", VM, ("polarization",), ("polarization = full 30",), 1e-6),
    # 90 度ではモード 1 (x 偏波) との結合率が理論上 0 で、/trace/overlap が丸め誤差同士の比較になる
    ("fullvec_mode1_excite60", VM, ("polarization", "modes"),
     ("polarization = full 60", "modes = 1 excite"), 1e-6),
    ("fullvec_wa2_evdamp", VM, (), ("wideangle = 2", "evdamp = 0.1"), 1e-5),
    ("fullvec_uniform", FV, ("launch", "geometry = 3"), ("beam = 0.6e-6",), 1e-6),
    ("fullvec_sym_mode0", SY, (), ("modes = 2",), 1e-6),
    ("fullvec_sym_anti", SY, ("symmetry", "launch"),
     ("symmetry = x sym", "symmetry = y anti", "beam = 0.6e-6", "evdamp = 0.1"), 1e-6),
    ("fullvec_sym_angle90", SY, ("polarization", "launch"),
     ("polarization = full 90", "beam = 0.6e-6", "wideangle = 2", "tpa = 3 100"), 1e-5),
    # 境界のセルの平均化。z で断面が変わる形状 (角錐) では毎回計算し直す
    ("smooth_paraxial", FB, (), ("smooth = 4", "material = 1 2.13 0 1 0", "geometry = 4 43 3e-6 9e-6 0 0 6e-6 6e-6 3e-6 3e-6"), 1e-4),
    ("smooth_fullvec_taper", FV, ("launch",), ("beam = 0.6e-6", "smooth = 4", "taper = 0.8"), 1e-6),
    # Yee 格子 : 対称境界なし / あり (Ex が偶・奇)、PML、TPA、複素フレーム、増分形と分離しない広角
    ("yee_gauss_pml", FV, ("launch",), ("beam = 0.6e-6", "pml = 0.4e-6", "yee = 1", "smooth = 4", "frames = 5 complex"), 1e-6),
    ("yee_sym_modes_tpa", SY, (), ("modes = 2 excite", "yee = 1", "evdamp = 0.1", "tpa = 3 100"), 1e-6),
    ("yee_sym_anti_wa2", SY, ("symmetry", "launch"),
     ("symmetry = x anti", "symmetry = y anti", "beam = 0.6e-6", "wideangle = 2", "yee = 1", "tpa = 3 100"), 1e-5),
    # 偽の成長モードで電力が増える条件 (同じ倍率の警告が出ること)
    ("yee_growth_warning", "yee_si_nanowire.ofd", ("modes", "evdamp"), ("beam = 0.2e-6",), 1e-4),
    # TPA 係数の面積平均 (近軸はツイスト、拡張経路は z で断面が変わる形状)
    ("smooth_tpa_twist", FB, (), ("smooth = 4", "tpa = 3 100000", "twist = 2e6"), 1e-4),
    ("smooth_tpa_pyramid_wa", FB, (), ("smooth = 4", "material = 1 2.13 0 1 0", "geometry = 4 43 3e-6 9e-6 0 0 6e-6 6e-6 3e-6 3e-6",
      "tpa = 4 100000", "wideangle = 1"), 1e-5),
    # 交差項の不動点反復が発散し、BiCGSTAB で解き直す条件 (広角、シリコンの角柱)。界は分離した式の性質で成長する
    ("fullvec_cross_krylov", FV, ("launch", "refindex", "material"),
     ("material = 1 1.0 0 1 0", "material = 1 12.1104 0 1 0", "refindex = 2.6", "beam = 0.4e-6", "wideangle = 1"), 1e-5),
    ("scalar_wideangle2", FV, ("polarization",), ("wideangle = 2",), 1e-5),
    # 縮退の無い矩形コア : y 偏波の基本モード、斜めの合成、neff が 2 番目のモードの excite。最後は y 偏波がカットオフ (警告)
    ("fullvec_rect_y", FV, ("polarization", "geometry = 3"),
     ("geometry = 3 1 -0.6e-6 0.6e-6 -0.3e-6 0.3e-6 0 20e-6", "polarization = full 90", "modes = 3"), 1e-6),
    ("fullvec_rect_45", FV, ("polarization", "geometry = 3"),
     ("geometry = 3 1 -0.6e-6 0.6e-6 -0.3e-6 0.3e-6 0 20e-6", "polarization = full 45"), 1e-6),
    ("fullvec_tall_excite", FV, ("launch", "geometry = 3"),
     ("geometry = 3 1 -0.3e-6 0.3e-6 -0.6e-6 0.6e-6 0 20e-6", "modes = 1 excite"), 1e-6),
    # y 偏波の基本モードが 9 番目以降 (目標の近くを直接解く経路)
    ("fullvec_wide_90", FB, ("xmesh", "ymesh", "beam", "refindex"),
     ("xmesh = -4e-6 40 4e-6", "ymesh = -0.6e-6 24 0.6e-6", "material = 1 12.1104 0 1 0",
      "geometry = 4 1 -3.5e-6 3.5e-6 -0.11e-6 0.11e-6 -1 1", "refindex = 2.2", "polarization = full 90", "launch = mode 0"), 1e-6),
    ("paraxial_pml_mode", FB, ("xmesh", "ymesh", "beam"),     # モードが pml に届くときの警告
     ("xmesh = -7e-6 30 7e-6", "ymesh = -7e-6 30 7e-6", "launch = mode 0", "pml = 2e-6"), 1e-4),
    ("fullvec_cutoff_45", FV, ("polarization", "geometry = 3"),
     ("geometry = 3 1 -0.6e-6 0.6e-6 -0.1e-6 0.1e-6 0 20e-6", "polarization = full 45"), 1e-6),
    ("semivec_modes", VM, ("polarization",), ("polarization = x",), 1e-6),
    ("semivec_wa2_evdamp", FV, ("polarization",),
     ("polarization = x", "wideangle = 2", "evdamp = 0.05"), 1e-5),
    ("semivec_evdamp", FV, ("polarization",), ("polarization = y", "evdamp = 0.05"), 1e-6),
    ("nonuniform_mesh", NU, (), (), 1e-4),
    ("dispersive_sweep", DR, (), (), 1e-4),
    ("paraxial_scalar", FB, (), (), 1e-4),
    # 1 セルの方向は一様 (2 次元の計算)
    ("slab_paraxial_x1", FB, ("xmesh",), ("xmesh = -0.1e-6 1 0.1e-6", "pml = 3e-6", "launch = mode 0"), 1e-4),
    ("slab_paraxial_y1", FB, ("ymesh",), ("ymesh = -0.1e-6 1 0.1e-6", "launch = mode 0", "bend = 2e-3 0"), 1e-4),
    ("slab_full_x1", FV, ("xmesh",), ("xmesh = -0.1e-6 1 0.1e-6", "pml = 0.4e-6"), 1e-6),
    ("slab_wideangle2_y1", FV, ("ymesh", "polarization"), ("ymesh = -0.1e-6 1 0.1e-6", "polarization = x", "wideangle = 2", "pml = 0.4e-6"), 1e-5),
    ("slab_wideangle1_x1", FV, ("xmesh", "polarization"), ("xmesh = -0.1e-6 1 0.1e-6", "polarization = y", "wideangle = 1", "beamtilt = 0 10"), 1e-6),
    ("paraxial_pml", FB, (), ("pml = 3e-6", "beamtilt = 40"), 1e-4),
    ("paraxial_pml_anti", FB, ("xmesh", "beam"),
     ("xmesh = 0 30 15e-6", "beam = 4e-6 5e-6 0", "symmetry = x anti", "pml = 3e-6"), 1e-4),
    ("paraxial_frames", FB, (), ("frames = 5 complex",), 1e-4),
    ("paraxial_tpa_sweep", FB, (), ("tpa = 3 1e4", "powersweep = 1 1000 3 log"), 1e-4),
    # 高次モードの励振 (縮退した LP11 の向き)
    ("paraxial_lp11", FB, ("geometry = 3",),
     ("geometry = 3 13 -10e-6 10e-6 -10e-6 10e-6 0 100e-6", "launch = mode 0 1", "modes = 3"), 1e-4),
    ("paraxial_modes_bend", FB, (), ("modes = 2 excite", "bend = 5e-3"), 1e-4),
    ("paraxial_taper_twist", FB, (), ("twist = 1e4", "taper = 0.9"), 1e-4),
    ("paraxial_sym_taper_tpa", FB, (),
     ("symmetry = x anti", "symmetry = y sym", "taper = 0.8", "tpa = 3 1e4"), 1e-4),
    ("scalar_wa_sym_taper_tpa", FB, (),
     ("symmetry = x anti", "wideangle = 1", "taper = 0.8", "tpa = 3 1e4"), 1e-4),
    # ビームの中心は feed の座標そのもの (格子点に丸めない)。1 点の掃引と、無効な load
    ("paraxial_feed_offset", FB, ("feed",),
     ("feed = X 0.33e-6 -0.71e-6 0 1 0 0", "wlsweep = 1", "load = Z 0 0 2e-6 R 50"), 1e-4),
    # 近軸の吸収 : 弱い損失、金属 (1 ステップで界が消える)、mm 級の領域の端部吸収体
    ("paraxial_weak_loss", FB, ("material", "refindex"),
     ("material = 1 2.085136 1e-3 1 0", "material = 1 2.1025 2e-3 1 0", "refindex = 1.45"), 1e-4),
    ("paraxial_metal", FB, (),
     ("material = 1 1 2e6 1 0", "geometry = 4 1 9e-6 1 -1 1 -1 1"), 1e-4),
    ("paraxial_mm", FB, ("xmesh", "ymesh", "beam", "refindex"),
     ("xmesh = -5e-3 60 5e-3", "ymesh = -5e-3 60 5e-3", "beam = 1e-3", "refindex = 1"), 1e-4),
    # z で変わる構造 (途中で切れるコア)。屈折率は変わったスライスだけ GPU へ送る
    ("paraxial_z_varying", FB, ("geometry = 3",),
     ("geometry = 3 13 -4.1e-6 4.1e-6 -4.1e-6 4.1e-6 0 10e-6",
      "geometry = 3 13 -4.1e-6 4.1e-6 -4.1e-6 4.1e-6 20e-6 100e-6"), 1e-4),
    # 1 セルしかない軸 (補間が配列の外を読まない)
    ("paraxial_1cell_taper_tpa", FB, ("ymesh",),
     ("ymesh = -15e-6 1 15e-6", "taper = 0.8", "tpa = 3 1e4"), 1e-4),
]


def sh(cmd, **kw):
    return subprocess.run(cmd, capture_output=True, text=True, **kw)


def pkg(names, fallback):
    for n in names:
        r = sh(["pkg-config", "--cflags", "--libs", n])
        if r.returncode == 0:
            return r.stdout.split()
    return fallback


def cmake_list(name, pat):
    """CMakeLists.txt の set(<name> ...) に並ぶソースのうち pat に一致するもの"""
    with open(os.path.join(ROOT, "CMakeLists.txt"), encoding="utf-8") as fp:
        cm = fp.read()
    i = cm.index(f"set({name}\n")
    return re.findall(r"\}/(" + pat + r")\b", cm[i:cm.index(")", i)])


def build(work, mpi=False):
    """.cu を変換して obpm_emu (mpi なら obpm_mpi_emu) をビルドする"""
    cu = CU
    if mpi:
        cu = cmake_list("CUDA_SOURCES2", r"cuda/\S+\.cu") + ["src/cuda_mpi_Main.cu"] + sorted(
            "cuda_mpi/" + f for f in os.listdir(os.path.join(ROOT, "cuda_mpi")) if f.endswith(".cu"))
    obj = os.path.join(work, ("obj_mpi" if mpi else "obj") + ("_asan" if ASAN else ""))
    os.makedirs(obj, exist_ok=True)
    launch = re.compile(r"(\w+)\s*<<<(.+?)>>>\s*\(((?:[^()]|\((?:[^()]|\([^()]*\))*\))*)\)\s*;")
    emu = f"-D__CUDACC__ -D__NVCC__ -include {HERE}/emu_cuda.h"
    jobs = []
    for f in cu:
        with open(os.path.join(ROOT, f), encoding="utf-8") as fp:
            src = fp.read()
        if "Main" not in f:   # Main の "<<<" はロゴの文字列
            src = launch.sub(r"{ auto f_ = [&]{ \1(\3); }; auto l_ = [&](auto g, auto b, auto...)"
                             r"{ emu_launch(g, b, EMU_FIBER, f_); }; l_(\2); }", src)
            if "<<<" in re.sub(r"//.*", "", src):
                sys.exit(f"{f}: 変換できないカーネル起動があります")
        # 起動時に大きさを決める共有メモリは、固定長で代用する
        src = re.sub(r"extern\s+__shared__\s+(\w+)\s+(\w+)\[\];", r"__shared__ \1 \2[4096];", src)
        out = os.path.join(obj, f.replace("/", "_")[:-3] + "_cu.cpp")
        with open(out, "w", encoding="utf-8") as fp:
            fp.write(src)
        # __syncthreads を使うのは近軸カーネル (起動は solve_bpm.cu) と FDTD の総和
        fiber = "-DEMU_FIBER=true" if ("FDBPM" in f or "solve_bpm" in f or "average" in f) else ""
        jobs.append((f"g++ -std=c++17 {emu} {fiber}", out))
    csrc = cmake_list("SOURCES2", r"sol/\S+\.c")
    if mpi:
        csrc += cmake_list("MPI_SOURCES2", r"mpi/\S+\.c")
    else:
        jobs += [("g++ -std=c++17", os.path.join(ROOT, f))
                 for f in ("bpm/wabpm.cpp", "bpm/vmodes.cpp")]
    jobs += [("gcc -std=gnu99", os.path.join(ROOT, f)) for f in csrc]
    jobs.append(("g++ -std=c++17", os.path.join(HERE, "emu.cpp")))
    h5 = pkg(["hdf5-serial", "hdf5"], ["-I/usr/include/hdf5/serial",
                                       "-L/usr/lib/x86_64-linux-gnu/hdf5/serial", "-lhdf5"])
    if mpi:
        h5 = (pkg(["hdf5-openmpi"], ["-I/usr/include/hdf5/openmpi",
                                     "-L/usr/lib/x86_64-linux-gnu/hdf5/openmpi", "-lhdf5"])
              + pkg(["ompi-c"], ["-lmpi"]) + ["-D_MPI", "-DOMPI_SKIP_MPICXX"])
    eig = [a for a in pkg(["eigen3"], ["-I/usr/include/eigen3"]) if a.startswith("-I")]
    # 模擬用ヘッダ (thrust/complex.h, cuComplex.h) を本物より先に見つけさせる
    inc = [f"-I{HERE}", f"-I{ROOT}/include", f"-I{ROOT}/cuda"] + [a for a in h5 if a.startswith(("-I", "-D"))] + eig

    # 未初期化の変数に決まった値 (大きな負の数) を入れて、偶然動くのを防ぐ (GCC 12 以降)
    pat = "-ftrivial-auto-var-init=pattern"
    chk = [pat] if sh(["g++", pat, "-x", "c++", "-c", "/dev/null", "-o", os.devnull]).returncode == 0 else []
    if ASAN:
        chk += ["-fsanitize=address", "-g"]

    def cc(job):
        o = os.path.join(obj, os.path.basename(job[1]) + ".o")
        r = sh(job[0].split() + ["-O2", "-w", "-fopenmp"] + chk + inc + ["-c", job[1], "-o", o])
        return o, r.stderr if r.returncode else ""

    with ThreadPoolExecutor(os.cpu_count()) as ex:
        res = list(ex.map(cc, jobs))
    err = "".join(e for _, e in res)
    exe = os.path.join(work, ("obpm_mpi_emu" if mpi else "obpm_emu") + ("_asan" if ASAN else ""))
    if not err:
        r = sh(["g++", "-fopenmp"] + (["-fsanitize=address"] if ASAN else []) + [o for o, _ in res] + ["-o", exe]
               + [a for a in h5 if a.startswith(("-L", "-l", "-W"))] + ["-lm"])
        err = r.stderr if r.returncode else ""
    if err:
        sys.exit("ビルド失敗:\n" + err[:6000])
    return exe


def make_input(case, path):
    _, base, drop, add, _ = case
    with open(os.path.join(ROOT, "data/sample", base), encoding="utf-8") as fp:
        lines = [l.rstrip() for l in fp if not l.startswith("#")]
    lines = [l for l in lines if not (drop and l.startswith(tuple(drop)))]
    for pat, rep in EDIT.get(base, WIRE):
        new = [re.sub(pat, rep, l) for l in lines]
        if new == lines:
            sys.exit(f"{base}: '{pat}' に一致する行がありません (サンプルが変わった?)")
        lines = new
    i = lines.index("end")
    with open(path, "w", encoding="utf-8") as fp:
        fp.write("\n".join(lines[:i] + list(add) + lines[i:]) + "\n")


def compare(pa, pb):
    """HDF5 の浮動小数データを比較し、(最大の相対差, その名前, 個数) を返す"""
    worst, name, n = 0.0, "-", 0
    with h5py.File(pa) as a, h5py.File(pb) as b:
        keys = [[], []]
        for f, k in ((a, keys[0]), (b, keys[1])):
            f.visititems(lambda p, o: k.append(p) if isinstance(o, h5py.Dataset) else None)
        diff = set(keys[0]) ^ set(keys[1])
        if diff:
            return float("inf"), "データセットの有無: " + ", ".join(sorted(diff)), 0
        for k in keys[0]:
            if a[k].dtype.kind != "f":
                continue
            x, y = a[k][()].astype(float), b[k][()].astype(float)
            if x.shape != y.shape:
                return float("inf"), "形状: " + k, 0
            # 対称性で 0 になる量は丸めの残りしか入らず、比を取ると CPU の違いだけで不一致になるので、尺度に下限を設ける。
            # ビーム中心は座標の大きさ (um)、モードとの重なり (0 〜 1) は 1e-6 (許容値 1e-6 なら 1e-12 の差まで検出する)、
            # 各モードの電力は断面の総パワー、界の成分 (Ex / Ey の実部と虚部) と伝搬マップは全成分の最大値の 1e-6 倍 (重なりと同じ規則)
            ref = max(np.abs(x).max(), 1e-6 if ("centroid" in k or "overlap" in k) else 1e-300)
            if "modal_power" in k:
                ref = max(ref, 1e-6 * np.abs(a["/trace/power"][()]).max())
            for fam in (("field/Efinal",), ("field/frames_r", "field/frames_i"), ("field/Ixz", "field/Iyz")):
                if k.startswith(fam):
                    ref = max([ref] + [1e-6 * np.abs(a[q][()]).max() for q in keys[0] if q.startswith(fam)])
            d = float(np.abs(x - y).max() / ref)
            n += 1
            if np.isnan(d):      # NaN は後続の値で上書きされないよう無限大として扱う
                d = float("inf")
            if d > worst:
                worst, name = d, k
    # ログの出力電力 (HDF5 とは別に集計している)
    dirs = [os.path.dirname(f) for f in (pa, pb)]
    # 波長掃引では CUDA 版は波長ごと、CPU 版は最終波長だけをログに書くので、最後の値を比べる
    vals = [("ログの output power", *[
        np.array([float(re.findall(r"output power = (\S+)", open(os.path.join(d, "obpm.log")).read())[-1])])
        for d in dirs])]
    for csv in ("spectrum.csv", "activation_curve.csv"):    # 全波長 / 全入力パワーの結果
        f = [os.path.join(d, csv) for d in dirs]
        if any(map(os.path.exists, f)):
            t = [np.loadtxt(x, delimiter=",", skiprows=1, ndmin=2) if os.path.exists(x) else np.zeros((0, 0))
                 for x in f]
            vals.append((csv, *t))
    # 警告 (偏波・カットオフ・端に届くモードなど) も同じ条件で出ること
    warn = [set(re.findall(r"^\*\*\* warning.*", open(os.path.join(d, "obpm.log"), encoding="utf-8").read(), re.M)) for d in dirs]
    if warn[0] != warn[1]:
        return float("inf"), "警告が違う: " + " / ".join(sorted(warn[0] ^ warn[1])), n
    for key, x, y in vals:
        if x.shape != y.shape:
            return float("inf"), f"{key} (形が違う)", n
        d = np.max(np.abs(x - y) / np.maximum(np.abs(x), 1e-300))
        if not d <= worst:
            worst, name = d if d == d else float("inf"), key
    return worst, name, n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", default=os.path.join(ROOT, "build", "cuda_emu"))
    ap.add_argument("--obpm", help="比較する CPU 版 (既定 bin/obpm、--mpi では bin/obpm_mpi)")
    ap.add_argument("--mpi", action="store_true", help="MPI 版 (obpm_cuda_mpi) を obpm_mpi と比較する")
    ap.add_argument("--only", default="", help="この文字列を名前に含むケースだけ実行する")
    ap.add_argument("--asan", action="store_true", help="AddressSanitizer 付きでビルドする")
    ap.add_argument("inputs", nargs="*")
    args = ap.parse_args()
    global ASAN
    ASAN = args.asan
    work = os.path.abspath(args.work)
    obpm = os.path.abspath(args.obpm or os.path.join(ROOT, "bin", "obpm_mpi" if args.mpi else "obpm"))
    emu = build(work, args.mpi)
    print("built", emu, flush=True)
    if args.mpi:
        return subprocess.call([sys.executable, os.path.join(ROOT, "tools", "check_mpi_ranks.py"),
                                "--bin", emu, "--ref-bin", obpm, "--work", os.path.join(work, "case_mpi")])
    cases = ([(os.path.splitext(os.path.basename(p))[0], p, None, None, 1e-4) for p in args.inputs]
             or [c for c in CASES if args.only in c[0]])
    env = dict(os.environ, OMP_NUM_THREADS="1", ASAN_OPTIONS="detect_leaks=0:use_sigaltstack=0")

    def one(case):
        d = os.path.join(work, "case", case[0])
        shutil.rmtree(d, ignore_errors=True)
        for v, cmd in (("cpu", [obpm, "-n", "1"]), ("cuda", [emu])):
            os.makedirs(os.path.join(d, v))
            ofd = os.path.join(d, v, "in.ofd")
            if case[2] is None:
                shutil.copy(case[1], ofd)
                src = os.path.dirname(os.path.abspath(case[1]))
                for f in os.listdir(src):   # ripfile など
                    if f.endswith(".csv"):
                        shutil.copy(os.path.join(src, f), os.path.join(d, v))
            else:
                make_input(case, ofd)
            r = sh(cmd + ["-no-fdtd-out", "in.ofd"], cwd=os.path.join(d, v), env=env)
            log = os.path.join(d, v, "obpm.log")
            if r.returncode or not os.path.exists(log) or "normal end" not in open(log).read():
                return case, None, f"{v} が異常終了 (rc = {r.returncode}) {r.stderr[-300:]}", 0
        return (case,) + compare(*[os.path.join(d, v, "time_series_data.h5") for v in ("cpu", "cuda")])

    bad = 0
    with ThreadPoolExecutor(os.cpu_count()) as ex:
        for case, worst, name, n in ex.map(one, cases):
            ok = (worst is not None) and (worst <= case[4])
            bad += not ok
            val = "" if worst is None else f"max diff {worst:.1e} (tol {case[4]:.0e}), {n} datasets, "
            print(f"[{' OK ' if ok else 'FAIL'}] {case[0]:24s} {val}{name}", flush=True)
    print(f"{'FAILED' if bad else 'PASSED'} : {bad} failure(s)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
