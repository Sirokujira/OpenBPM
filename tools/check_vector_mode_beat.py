#!/usr/bin/env python3
"""data/sample/vector_mode_beat.ofd の検証 : HE11 + TE01 のビート周期

  python3 tools/check_vector_mode_beat.py time_series_data.h5 obpm.log

ビーム中心 y の振動周期を余弦の最小二乗で求め、励振に使った 2 本の neff から決まる理論値
L = 2 n0 λ / (neff1^2 - neff2^2) (近軸 BPM) と比較する。励振したモードが伝搬演算子の
固有関数でなければ (スカラーのモードを使うなど) 周期も波形も合わない。
"""
import re
import sys

import h5py
import numpy as np

# 許容差 : z の離散化 (Cayley 型) による位相誤差は (k0 X n0 dz/2)^2/12 < 1e-4、
# 周期の当てはめの分解能は 2.6 周期で 1e-3 以下
TOL_PERIOD = 5e-3
TOL_SHAPE = 0.02    # 余弦からのずれ (rms / 振幅)

log = open(sys.argv[2], encoding="utf-8").read()
neff = [float(v) for v in re.findall(r"neff=([\d.]+)", re.search(r"launch : full-vector.*", log)[0])]
lam = float(re.search(r"lambda : (\S+)", log)[1])
n0 = float(re.search(r"n_0 : ([\d.]+)", log)[1])
theory = 2 * n0 * lam / (neff[0] ** 2 - neff[1] ** 2)
with h5py.File(sys.argv[1]) as f:
    z, c = f["/trace/z"][:], f["/trace/centroid_y"][:]


def fit(period):
    k = 2 * np.pi / period
    a = np.c_[np.cos(k * z), np.sin(k * z), np.ones_like(z)]
    s = np.linalg.lstsq(a, c, rcond=None)[0]
    return np.sqrt(np.mean((a @ s - c) ** 2)) / np.hypot(s[0], s[1])


ps = theory * np.linspace(0.9, 1.1, 2001)
r = np.array([fit(p) for p in ps])
period, shape = ps[r.argmin()], r.min()
err = period / theory - 1
ok = abs(err) < TOL_PERIOD and shape < TOL_SHAPE
print(f"{'OK' if ok else 'FAIL'}: beat period {period * 1e6:.4f} um vs theory {theory * 1e6:.4f} um "
      f"({err * 100:+.3f}%), residual/amplitude {shape:.4f}, neff {neff}")
sys.exit(0 if ok else 1)
