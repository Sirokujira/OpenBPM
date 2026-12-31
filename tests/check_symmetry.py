#!/usr/bin/env python3
"""
対称境界 (symmetry) の検証 : 半領域の計算が全領域の計算と一致すること。

x = 0 に関して対称な構造では、全領域で x0 に置いたビームの解 E(x, y) から、
  対称 (sym)    の解 = E(x, y) + E(-x, y)
  反対称 (anti) の解 = E(x, y) - E(-x, y)
が厳密に決まる (線形性)。半領域の計算をこれと比較する。伝搬の 2 経路 (近軸 / 広角) について、
z で変わらない構造と、テーパ (taper) で縮む構造を確認する。テーパでは縮小の中心が鏡像面に
なっていないと一致しない。屈折率の出力 /field/n_out_r も全領域と比較する。

あわせて、TPA の β の領域がテーパで屈折率と同じく縮むことを解析解で確認する。屈折率が一様で
回折が無視できる長さでは、点 (x, y) の強度は I = I0 / (1 + β I0 l) となる。l は、縮んでいく
β の領域 (半幅 a (1 - (1 - taper) z / L)) に点 (x, y) が入っている長さである。

使い方:
  tests/check_symmetry.py --bin <obpm> [--workdir DIR]
"""
import argparse
import math
import os
import subprocess
import sys
import tempfile

# Windows のコンソール/パイプは cp1252 等になるため UTF-8 に強制する
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

import h5py
import numpy as np

BASE = """OpenBPM 2 2
title = symmetry check
xmesh = {x}
ymesh = -24e-6 60 24e-6
zmesh = 0 100 60e-6
material = 1 2.0967 0 1 0
material = 1 2.1121 0 1 0
geometry = 2 1 -24e-6 24e-6 -24e-6 24e-6 0 60e-6
geometry = 3 13 -9.6e-6 9.6e-6 -9.6e-6 9.6e-6 0 60e-6
feed = Z 0 0 0 1 0 0
beam = 2e-6 7e-6 0
frequency2 = 1.93414489e14 1.93414489e14 0
{opt}
end
"""


# 屈折率は一様で、β だけが中央の角柱にある (dx = 0.4um, L = 20um << zR = 293um)
L, A, W, TAPER = 20e-6, 9.6e-6, 10e-6, 0.5
N = math.sqrt(2.0967)
BETA = 1e6      # [cm/GW] = 1e-5 [m/W]
TPA = f"""OpenBPM 2 2
title = tpa taper check
xmesh = -24e-6 120 24e-6
ymesh = -24e-6 120 24e-6
zmesh = 0 100 {L}
material = 1 2.0967 0 1 0
material = 1 2.0967 0 1 0
geometry = 2 1 -24e-6 24e-6 -24e-6 24e-6 0 {L}
geometry = 3 1 -{A} {A} -{A} {A} 0 {L}
feed = Z 0 0 0 1 0 0
beam = {W}
refindex = {N}
frequency2 = 1.93414489e14 1.93414489e14 0
taper = {TAPER}
tpa = 3 {BETA}
"""


def tpa_theory():
    """入力 1 W (|E|^2 の半径 W のガウシアン) に対する透過率"""
    d = 0.1e-6
    x = np.arange(-24e-6 + d / 2, 24e-6, d)
    X, Y = np.meshgrid(x, x)
    i0 = np.exp(-2 * (X**2 + Y**2) / W**2)
    i0 /= i0.sum() * d * d
    r = np.maximum(abs(X), abs(Y))
    ell = np.clip((1 - r / A) / (1 - TAPER), 0, 1) * L
    return (i0 / (1 + BETA * 1e-11 * i0 * ell)).sum() * d * d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--workdir")
    args = ap.parse_args()
    work = args.workdir or tempfile.mkdtemp()

    bad = 0
    n0 = iyz = stat = None     # 直前の計算の参照屈折率、出口での中心列の強度、重心と幅

    def run(name, half, opt, text=None):
        d = os.path.join(work, name)
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, "in.ofd"), "w", encoding="utf-8") as f:
            f.write(text or BASE.format(x="0 60 24e-6" if half else "-24e-6 120 24e-6", opt=opt))
        r = subprocess.run([os.path.abspath(args.bin), "-n", "2", "-no-fdtd-out", "in.ofd"],
                           cwd=d, capture_output=True)
        if r.returncode != 0:
            sys.exit(f"solver failed (exit {r.returncode}): {name}")
        with h5py.File(os.path.join(d, "time_series_data.h5"), "r") as f:
            nonlocal n0, iyz, stat
            stat = np.array([f["/trace/" + k][()] for k in ("centroid_x", "width_x", "centroid_y", "width_y")])
            n0, iyz = float(f["/metadata/n_0"][()]), f["/field/Iyz"][-1]
            return (f["/field/Efinal_r"][()] + 1j * f["/field/Efinal_i"][()], f["/field/n_out_r"][()],
                    f["/trace/power"][()])


    def check(name, ok, text):
        nonlocal bad
        bad += not ok
        print(f"[{' OK ' if ok else 'FAIL'}] {name}: {text}")

    # 重心と幅は、鏡像を含めたビーム全体の値になること (中心に入れたガウシアン)
    for path, opt in (("近軸", ""), ("広角", "wideangle = 2\n")):
        st = []
        for half in (False, True):
            text = BASE.format(x="0 60 24e-6" if half else "-24e-6 120 24e-6", opt=opt + ("symmetry = x" if half else ""))
            run(f"stat{len(opt)}{half}", half, "", text.replace("beam = 2e-6 7e-6 0", "beam = 2e-6 0 0"))
            st.append(stat)
        d = np.abs(st[0] - st[1]).max() / st[0][1].max()
        check(f"{path} 重心と幅", d < 1e-4, f"全領域との差 {d:.1e} (幅に対する比)")

    for path, opt in (("近軸", ""), ("広角", "wideangle = 1\n")):
        for tname, topt in (("一様", ""), ("テーパ", "taper = 0.5\n")):
            tag = f"{len(opt)}_{len(topt)}"
            e, n, _ = run("full" + tag, False, opt + topt)
            m = e.shape[1] // 2
            n0_full = n0
            plus, minus = e[:, m:], e[:, m - 1::-1]
            for sym, ref in (("sym", plus + minus), ("anti", plus - minus)):
                h, nh, _ = run(sym + tag, True, opt + topt + f"symmetry = x {sym}")
                d = np.linalg.norm(h - ref) / np.linalg.norm(ref)
                dn = np.abs(nh - n[:, m:]).max()
                # 許容値 : 近軸は float の丸めと電力補正 (fieldCorrection) の差で 1e-4 台、広角は倍精度
                tol = 1e-3 if not opt else 1e-5
                check(f"{path} {tname} {sym}", d < tol and dn < 1e-5, f"界の差 {d:.1e} (許容 {tol:.0e}), n_out の差 {dn:.1e}")
                # 既定の参照屈折率と伝搬マップは、鏡像面 (全領域の中央) の値になること
                di = np.abs(iyz - np.abs(h[:, 0])**2).max() / np.abs(h).max()**2
                check(f"{path} {tname} {sym} 中心", n0 == n0_full and di < 1e-5,
                      f"n_0 {n0:.6f} / 全領域 {n0_full:.6f}, /field/Iyz と鏡像面の強度の差 {di:.1e}")

    theory = tpa_theory()
    for path, opt in (("近軸", ""), ("広角", "wideangle = 1\n")):
        _, _, p = run(f"tpa{len(opt)}", False, "", TPA + opt + "end\n")
        # 許容値 1% : 格子 0.4um による領域境界の誤差と回折 (w の変化 0.2%) の見積り。
        # β の領域が縮まない場合の透過率は 5% 以上小さくなる
        check(f"{path} TPA + テーパ", abs(p[-1] / theory - 1) < 0.01, f"透過率 {p[-1]:.5f} / 解析解 {theory:.5f}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
