#!/usr/bin/env python3
"""
不均一メッシュの検証 (data/sample/nonuniform_mesh.ofd)。

BPM は等間隔格子で解くため、不均一メッシュは読み込み時に等間隔へ置き直す
(sol/input2.c の setup_uniform_mesh)。形状が入力どおりに解かれていることを解析解で確認する:

  1. スラブの基本モードの neff (コア幅が正しいか) : 平板の分散方程式の厳密解から、
     y 方向の閉じ込め (Dirichlet) の分 (pi/Ly)^2 を引いた値
  2. 損失区間の透過率 (z 方向の区間長が正しいか) : exp(-sigma*eta0*L/neff)
  3. HDF5 の座標 (/metadata の Xn, Zn) が、計算に使った等間隔の格子になっていること

使い方:
  tests/check_nonuniform_mesh.py --bin <obpm> --ofd <nonuniform_mesh.ofd> [--workdir DIR]
"""
import argparse
import math
import os
import re
import subprocess
import sys
import tempfile

# Windows のコンソール/パイプは cp1252 等になるため UTF-8 に強制する
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

import h5py
import numpy as np

C0, ETA0 = 2.99792458e8, 376.730313668
N1, N2, W, LY = 1.5, 1.45, 3e-6, 40e-6
SIGMA, LLOSS = 1000.0, 10e-6


def slab_te0(k0):
    """k0*(W/2)*sqrt(n1^2 - n^2) = atan(sqrt((n^2 - n2^2)/(n1^2 - n^2))) の解"""
    lo, hi = N2 + 1e-12, N1 - 1e-12
    for _ in range(200):
        n = (lo + hi) / 2
        p, q = math.sqrt(N1**2 - n**2), math.sqrt(n**2 - N2**2)
        if k0 * W / 2 * p > math.atan2(q, p):
            lo = n
        else:
            hi = n
    return lo


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--ofd", required=True)
    ap.add_argument("--workdir")
    args = ap.parse_args()
    work = args.workdir or tempfile.mkdtemp()
    os.makedirs(work, exist_ok=True)
    r = subprocess.run([os.path.abspath(args.bin), "-n", "2", "-no-fdtd-out", os.path.abspath(args.ofd)],
                       cwd=work, capture_output=True)
    if r.returncode != 0:
        sys.exit(f"solver failed (exit {r.returncode})")
    with open(os.path.join(work, "obpm.log"), encoding="utf-8", errors="replace") as f:
        log = f.read()
    with h5py.File(os.path.join(work, "time_series_data.h5"), "r") as f:
        power = f["/trace/power"][()]
        xn, zn = f["/metadata/Xn"][()], f["/metadata/Zn"][()]

    k0 = 2 * math.pi * 1.93414489e14 / C0
    neff_ref = math.sqrt(slab_te0(k0)**2 - (math.pi / LY / k0)**2)
    neff = float(re.search(r"mode 1 : neff = (\S+)", log)[1])
    t_ref = math.exp(-SIGMA * ETA0 * LLOSS / neff_ref)
    t = float(power[-1] / power[0])

    bad = 0

    def check(name, ok, text):
        nonlocal bad
        bad += not ok
        print(f"[{' OK ' if ok else 'FAIL'}] {name}: {text}")

    # 許容値 : dx = 83nm の離散化誤差は (kx*dx)^2/24 の程度で neff に約 2e-5
    # (実測 1.7e-5)。透過率は損失区間 100 セルに対し 1 セル分 (ln T で 0.025) 未満
    check("neff", abs(neff - neff_ref) < 1e-4, f"{neff:.6f} (解析解 {neff_ref:.6f})")
    check("transmission", abs(math.log(t / t_ref)) < 0.02, f"{t:.5f} (解析解 {t_ref:.5f})")
    for name, p in (("Xn", xn), ("Zn", zn)):
        d = np.diff(p)
        check(name, np.ptp(d) < 1e-6 * d.max(), f"等間隔 {d.mean():.4e} [m], 範囲 {p[0]:.3e} - {p[-1]:.3e}")
    check("warning", log.count("mesh is not uniform") == 2, "x と z の警告")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
