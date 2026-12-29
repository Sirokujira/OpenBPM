#!/usr/bin/env python3
"""obpm_mpi (FDTD) の検証 : 領域分割を変えても結果が 1 ランクと一致するか

  python3 tools/check_mpi_ranks.py --bin bin/obpm_mpi [--work <作業ディレクトリ>]

--ref-bin <obpm_mpi> を付けると、基準の 1 ランクだけを別の実行ファイルで計算する。
tools/cuda_emu/run.py --mpi が、CUDA + MPI 版の模擬実行と CPU 版の比較に使う。

比較するもの:
  - time_series_data.h5 の全データセット (相対差 1e-12 以下。集約の丸めだけを許す)
  - obpm.out の近傍界 E / H (float。ビット一致)。ランク 0 に集める経路 (comm_near3d) の確認
  - 正常終了 (ハングは時間切れとして検出する)
あわせて平面波入射では、領域と物体を z に 0.5m 平行移動しても近傍界が変わらないことを確認する
(入射パルスの出発点が領域の位置から決まっていないと、結果が座標原点の取り方に依存する)。
"""
import argparse
import os
import re
import shutil
import subprocess
import sys

import h5py
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
INPUT = os.path.join(os.path.dirname(HERE), "tests", "mpi_dipole.ofd")
TOL = 1e-12
TOL_REF = 1e-5   # --ref-bin : 別の実装との差。平面波の入射波などで float の丸めが異なる

# (名前, 入力の置き換え, 分割)
SPLITS = ["2 1 1", "4 1 1", "7 1 1", "1 2 1", "1 1 2", "2 2 2"]   # 4, 7 は不均等分割
CASES = [
    ("mur", [], SPLITS),
    ("pml", [("abc = 0", "abc = 1 4 2 1e-5")], SPLITS),
    ("load_dispersion", [("abc = 0", "abc = 0\nload = Z 5e-3 0 0 L 1e-8\nload = Z -10e-3 10e-3 0 C 1e-12"),
                         ("material = 1 2.2 0.01 1 0", "material = 2 2.0 1.0 1e-10 1e-11")], ["3 1 1", "2 2 2"]),
    ("planewave", [("feed = Z 0 0 0 1 0 50", "planewave = 60 30 1")], ["3 1 1", "2 2 2"]),
    ("pbc", [("feed = Z 0 0 0 1 0 50", "planewave = 0 0 1"), ("abc = 0", "abc = 0\npbc = 1 1 0")], ["3 1 1", "2 2 2"]),
]


SHIFT = "z + 0.5m"
TOL_SHIFT = 1e-5    # 座標の値が変わるので float の丸めの分だけは許す


def shift_z(text):
    """zmesh / geometry / point の z 座標をすべて 0.5m ずらす"""
    out = []
    for line in text.split("\n"):
        t = line.split()
        z = {"zmesh": range(2, len(t), 2), "geometry": (8, 9), "point": (5,)}.get(t[0] if t else "", ())
        for i in z:
            t[i] = repr(float(t[i]) + 0.5)
        out.append(" ".join(t))
    return "\n".join(out)


def load(d):
    out = {}
    with h5py.File(os.path.join(d, "time_series_data.h5")) as f:
        f.visititems(lambda n, o: out.__setitem__(n, o[()]) if isinstance(o, h5py.Dataset) else None)
    tail = 12 * int(out["metadata/NN"]) * int(out["metadata/NFreq2"]) * 4 + 8   # 末尾は近傍界と要素数
    with open(os.path.join(d, "obpm.out"), "rb") as f:
        near = np.frombuffer(f.read()[-tail:-8], "f4")
    return out, near


def compare(a, b):
    """(最大の相対差, そのデータセット名)"""
    if a.keys() != b.keys():
        return np.inf, "データセットの構成 " + str(sorted(a.keys() ^ b.keys()))
    worst = (0.0, "-")
    for k, x in a.items():
        x, y = np.asarray(x), np.asarray(b[k])
        if x.shape != y.shape:
            return np.inf, k + " の形状"
        if x.dtype.names:
            x, y = (np.stack([v[n] for n in v.dtype.names]) for v in (x, y))
        if x.dtype.kind not in "fiu":
            d = 0.0 if np.array_equal(x, y) else np.inf
        elif x.size == 0:
            continue
        else:
            x, y = x.astype(float), y.astype(float)
            d = np.abs(x - y).max() / (np.abs(x).max() or 1)
            d = float(d) if d == d else np.inf      # NaN は不一致とみなす
        if d > worst[0]:
            worst = d, k
    return worst


def near_diff(a, b):
    """近傍界の最大の相対差"""
    if a.shape != b.shape:
        return np.inf
    d = np.abs(a.astype(float) - b).max() / np.abs(a).max()
    return float(d) if d == d else np.inf


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", default="bin/obpm_mpi")
    ap.add_argument("--work", default="/tmp/mpi_ranks")
    ap.add_argument("--ref-bin", help="基準 (1 ランク) を計算する実行ファイル (省略時は --bin と同じ)")
    ap.add_argument("--opts", default="", help="--bin に追加で渡すオプション (例: --opts=-vector)")
    ap.add_argument("--timeout", type=int, default=60)
    args = ap.parse_args()
    exe, bad = os.path.abspath(args.bin), 0
    env = dict(os.environ, OMP_NUM_THREADS="1", OMPI_ALLOW_RUN_AS_ROOT="1", OMPI_ALLOW_RUN_AS_ROOT_CONFIRM="1")
    with open(INPUT, encoding="utf-8") as f:
        src = f.read()

    for name, repl, splits in CASES:
        tol = TOL
        if args.ref_bin:            # 分割の網羅は --bin だけの検証に任せる (2x2x2 で 3 方向とも通信する)
            tol, splits = TOL_REF, ["3 1 1", "2 2 2"]
        text = src
        for old, new in repl:
            text, n = re.subn("(?m)^" + re.escape(old) + "$", new, text)
            assert n == 1, old
        ref = None
        runs = [("1 1 1", exe)] + [(sp, exe) for sp in splits]
        if name == "planewave" and not args.ref_bin:
            runs.append((SHIFT, exe))
        if args.ref_bin:
            runs.insert(0, ("1 1 1", os.path.abspath(args.ref_bin)))
        for irun, (sp, prog) in enumerate(runs):
            d = os.path.join(args.work, name + "_" + ("ref" if irun == 0 else ("shift" if sp == SHIFT else sp.replace(" ", "x"))))
            shutil.rmtree(d, ignore_errors=True)
            os.makedirs(d)
            with open(os.path.join(d, "in.ofd"), "w", encoding="utf-8") as f:
                f.write(shift_z(text) if sp == SHIFT else text)
            split = "1 1 1" if sp == SHIFT else sp
            np_ = int(np.prod([int(v) for v in split.split()]))
            cmd = ["mpirun", "--oversubscribe", "-n", str(np_), prog, "-p", *split.split(), "in.ofd"]
            if irun or not args.ref_bin:
                cmd[-1:-1] = args.opts.split()
            try:
                r = subprocess.run(cmd, cwd=d, env=env, capture_output=True, text=True, timeout=args.timeout)
                ok, why = r.returncode == 0 and "normal end" in r.stdout, (r.stdout + r.stderr)[-300:]
            except subprocess.TimeoutExpired:
                ok, why = False, "時間切れ (ハング)"
            if ok:
                cur = load(d)
                if ref is None:
                    ref = cur
                    e = np.abs(cur[1]).max()
                    ok, why = bool(0 < e < np.inf), f"基準 (近傍界の最大 {e:.4g})"
                elif sp == SHIFT:
                    n = near_diff(ref[1], cur[1])
                    ok, why = n <= TOL_SHIFT, f"平行移動による近傍界の差 {n:.1e}"
                else:
                    w, k = compare(ref[0], cur[0])
                    n = near_diff(ref[1], cur[1])      # 同じ実装どうしならビット一致を求める
                    ok = w <= tol and n <= (tol if args.ref_bin else 0)
                    why = f"HDF5 最大差 {w:.1e} ({k}), obpm.out の近傍界の差 {n:.1e}"
            bad += not ok
            print(f"[{' OK ' if ok else 'FAIL'}] {name:16s} {sp}  {why}", flush=True)
            if ref is None:
                break
    # -p の値の抜け : 配列の外を読まずにエラーで終わる (終了コード 1)
    if not args.ref_bin:
        for opts in (["-p"], ["-p", "2", "1", "in.ofd"]):
            r = subprocess.run(["mpirun", "--oversubscribe", "-n", "1", exe, *opts], cwd=args.work, env=env,
                               capture_output=True, text=True, timeout=args.timeout)
            ok = r.returncode == 1 and "invalid or missing value" in r.stdout
            bad += not ok
            print(f"[{' OK ' if ok else 'FAIL'}] 引数の誤り {' '.join(opts):16s} 終了コード {r.returncode}", flush=True)
    print(f"{'FAILED' if bad else 'PASSED'} : {bad} failure(s)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
