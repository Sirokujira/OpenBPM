#!/usr/bin/env python3
"""obpm_cuda を GPU 無しで実行し、CPU 版 obpm と数値を比較する (Linux + gcc 専用)

  python3 tools/cuda_emu/run.py [--work <dir>] [--obpm bin/obpm] [--only <名前>] [入力.ofd ...]

仕組み : .cu のカーネル起動 `k<<<g, b>>>(args)` を関数呼び出しに書き換え、CUDA ランタイムの
代わりに emu_cuda.h / emu.cpp を使って g++ でビルドする (obpm_emu)。カーネルは全スレッドを
順番に実行し、__syncthreads はコルーチンで再現する。入力を省略すると、下の CASES
(data/sample から断面・ステップ数を減らして作る) を実行する。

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

CU = ["bpm/FDBPMpropagator.cu", "bpm/wabpm.cu", "src/cuda_Main.cu"] + [
    f"cuda/{n}.cu" for n in ("check_gpu", "cuda_memory", "info_gpu",
                             "memallocfree2_gpu", "memallocfree3_gpu", "solve_bpm")]

# (名前, 元のサンプル, 除く行の先頭, 加える行, 許容する相対差)
# 倍精度の経路は反復の打ち切り (相対 1e-10) と float での保存、近軸カーネルは float の丸めが差になる
WIRE = [(r"^([xy]mesh = \S+) (?:80|40) ", r"\1 50 "), (r"^zmesh = 0 (?:200 20e-6|50 5e-6)$", "zmesh = 0 12 1.2e-6"),
        (r" 0 (?:20|5)e-6$", " 0 1.2e-6")]
FIBER = [(r"^zmesh = 0 200 200e-6$", "zmesh = 0 12 12e-6"), (r" 0 200e-6$", " 0 12e-6")]
FV, VM, FB, SY = "fullvec_nanowire.ofd", "vector_modes.ofd", "fiber.ofd", "fullvec_symmetry.ofd"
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
    ("fullvec_wa2_evdamp", VM, (), ("wideangle = 2", "evdamp = 0.1"), 1e-5),
    ("fullvec_uniform", FV, ("launch", "geometry = 3"), ("beam = 0.6e-6",), 1e-6),
    ("fullvec_sym_mode0", SY, (), ("modes = 2",), 1e-6),
    ("fullvec_sym_anti", SY, ("symmetry", "launch"),
     ("symmetry = x sym", "symmetry = y anti", "beam = 0.6e-6", "evdamp = 0.1"), 1e-6),
    ("fullvec_sym_angle90", SY, ("polarization", "launch"),
     ("polarization = full 90", "beam = 0.6e-6", "wideangle = 2", "tpa = 3 100"), 1e-5),
    ("scalar_wideangle2", FV, ("polarization",), ("wideangle = 2",), 1e-5),
    ("semivec_modes", VM, ("polarization",), ("polarization = x",), 1e-6),
    ("semivec_wa2_evdamp", FV, ("polarization",),
     ("polarization = x", "wideangle = 2", "evdamp = 0.05"), 1e-5),
    ("semivec_evdamp", FV, ("polarization",), ("polarization = y", "evdamp = 0.05"), 1e-6),
    ("paraxial_scalar", FB, (), (), 1e-4),
    ("paraxial_pml", FB, (), ("pml = 3e-6", "beamtilt = 40"), 1e-4),
    ("paraxial_frames", FB, (), ("frames = 5 complex",), 1e-4),
    ("paraxial_tpa_sweep", FB, (), ("tpa = 3 1e4", "powersweep = 1 1000 3 log"), 1e-4),
    ("paraxial_modes_bend", FB, (), ("modes = 2 excite", "bend = 5e-3"), 1e-4),
    ("paraxial_taper_twist", FB, (), ("twist = 1e4", "taper = 0.9"), 1e-4),
]


def sh(cmd, **kw):
    return subprocess.run(cmd, capture_output=True, text=True, **kw)


def pkg(names, fallback):
    for n in names:
        r = sh(["pkg-config", "--cflags", "--libs", n])
        if r.returncode == 0:
            return r.stdout.split()
    return fallback


def build(work):
    """.cu を変換して obpm_emu をビルドする"""
    obj = os.path.join(work, "obj")
    os.makedirs(obj, exist_ok=True)
    launch = re.compile(r"(\w+)\s*<<<(.+?)>>>\s*\(((?:[^()]|\((?:[^()]|\([^()]*\))*\))*)\)\s*;")
    emu = f"-D__CUDACC__ -D__NVCC__ -include {HERE}/emu_cuda.h"
    jobs = []
    for f in CU:
        with open(os.path.join(ROOT, f), encoding="utf-8") as fp:
            src = fp.read()
        if "Main" not in f:   # Main の "<<<" はロゴの文字列
            src = launch.sub(r"{ auto f_ = [&]{ \1(\3); }; auto l_ = [&](auto g, auto b)"
                             r"{ emu_launch(g, b, EMU_FIBER, f_); }; l_(\2); }", src)
            if "<<<" in re.sub(r"//.*", "", src):
                sys.exit(f"{f}: 変換できないカーネル起動があります")
        out = os.path.join(obj, os.path.basename(f)[:-3] + "_cu.cpp")
        with open(out, "w", encoding="utf-8") as fp:
            fp.write(src)
        # __syncthreads を使うのは近軸カーネル (起動は solve_bpm.cu) だけ
        fiber = "-DEMU_FIBER=true" if ("FDBPM" in f or "solve_bpm" in f) else ""
        jobs.append((f"g++ -std=c++17 {emu} {fiber}", out))
    with open(os.path.join(ROOT, "CMakeLists.txt"), encoding="utf-8") as fp:
        cm = fp.read()
    i = cm.index("set(SOURCES2")
    csrc = re.findall(r"\}/(sol/\S+\.c)\b", cm[i:cm.index(")", i)])
    jobs += [("gcc -std=gnu99", os.path.join(ROOT, f)) for f in csrc]
    jobs += [("g++ -std=c++17", os.path.join(ROOT, f))
             for f in ("bpm/wabpm.cpp", "bpm/modes.cpp", "bpm/vmodes.cpp")]
    jobs.append(("g++ -std=c++17", os.path.join(HERE, "emu.cpp")))
    h5 = pkg(["hdf5-serial", "hdf5"], ["-I/usr/include/hdf5/serial",
                                       "-L/usr/lib/x86_64-linux-gnu/hdf5/serial", "-lhdf5"])
    eig = [a for a in pkg(["eigen3"], ["-I/usr/include/eigen3"]) if a.startswith("-I")]
    # 模擬用ヘッダ (thrust/complex.h, cuComplex.h) を本物より先に見つけさせる
    inc = [f"-I{HERE}", f"-I{ROOT}/include"] + [a for a in h5 if a.startswith(("-I", "-D"))] + eig

    def cc(job):
        o = os.path.join(obj, os.path.basename(job[1]) + ".o")
        r = sh(job[0].split() + ["-O2", "-w", "-fopenmp"] + inc + ["-c", job[1], "-o", o])
        return o, r.stderr if r.returncode else ""

    with ThreadPoolExecutor(os.cpu_count()) as ex:
        res = list(ex.map(cc, jobs))
    err = "".join(e for _, e in res)
    exe = os.path.join(work, "obpm_emu")
    if not err:
        r = sh(["g++", "-fopenmp"] + [o for o, _ in res] + ["-o", exe]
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
    for pat, rep in (FIBER if base == FB else WIRE):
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
            # ビーム中心は 0 付近の値になるので、座標の大きさ (um) を尺度にする
            ref = max(np.abs(x).max(), 1e-6 if "centroid" in k else 1e-300)
            d = float(np.abs(x - y).max() / ref)
            n += 1
            if np.isnan(d):      # NaN は後続の値で上書きされないよう無限大として扱う
                d = float("inf")
            if d > worst:
                worst, name = d, k
    # ログの出力電力 (HDF5 とは別に集計している)
    p = [float(re.search(r"output power = (\S+)", open(os.path.join(os.path.dirname(f), "obpm.log")).read())[1])
         for f in (pa, pb)]
    d = abs(p[0] - p[1]) / max(abs(p[0]), 1e-300)
    if d > worst or np.isnan(d):
        worst, name = d if d == d else float("inf"), "ログの output power"
    return worst, name, n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", default=os.path.join(ROOT, "build", "cuda_emu"))
    ap.add_argument("--obpm", default=os.path.join(ROOT, "bin", "obpm"))
    ap.add_argument("--only", default="", help="この文字列を名前に含むケースだけ実行する")
    ap.add_argument("inputs", nargs="*")
    args = ap.parse_args()
    work, obpm = os.path.abspath(args.work), os.path.abspath(args.obpm)
    emu = build(work)
    print("built", emu, flush=True)
    cases = ([(os.path.splitext(os.path.basename(p))[0], p, None, None, 1e-4) for p in args.inputs]
             or [c for c in CASES if args.only in c[0]])
    env = dict(os.environ, OMP_NUM_THREADS="1")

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
