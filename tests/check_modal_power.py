#!/usr/bin/env python3
"""
各モードが運ぶ電力 (/trace/modal_power) の検証。

無損失で z に一様な導波路では、放射や他のモードが混ざっていても、各モードの振幅は z に依らない。
屈折率差が大きい半ベクトル・完全ベクトルのモードは互いに直交しないので、単純な内積 (/trace/overlap) では一定にならない。
分離誤差の無い wideangle = 2 で調べる。

  1. ガウシアンで励振 : 放射が混ざっても一定 (x / y / 完全ベクトル / Yee 格子 / 対称境界 / 縮退した組の途中で本数が尽きる場合)
  2. 直交しない 2 つのモードを係数 1 : 0.5 で励振 : 電力の比が 1 : 0.25 で、励振していないモードは 0
  3. スカラーでは overlap x power に等しい

使い方:
  tests/check_modal_power.py --bin <obpm> [--workdir DIR]
"""
import argparse
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

import h5py

HEAD = """OpenBPM 2 2
title = modal power
zmesh = 0 40 4e-6
material = 1 2.085 0 1 0
material = 1 12.1104 0 1 0
geometry = 2 1 -1 1 -1 1 -1 1
geometry = 3 1 {hx} {hy} -1 1
feed = Z 0 0 0 1 0 0
frequency2 = 1.93414489e14 1.93414489e14 0
solver = 100 10 1e-3
abc = 0
refindex = {n0}
wideangle = 2
"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--workdir", default="/tmp/modal_power_test")
    args = ap.parse_args()
    exe = os.path.abspath(args.bin)

    def run(job):
        name, wide, extra = job
        d = os.path.join(args.workdir, name)
        shutil.rmtree(d, ignore_errors=True)
        os.makedirs(d)
        half = "symmetry" in extra
        sq = "square" in name
        lx, nx = (1.6e-6, 40) if wide else (1.2e-6, 30)
        L = HEAD.format(hx="-0.55e-6 0.55e-6" if wide else "-0.15e-6 0.15e-6" if sq else "-0.25e-6 0.25e-6",
                        hy="-0.15e-6 0.15e-6" if sq else "-0.11e-6 0.11e-6", n0=2.6 if wide else 2.0)
        L += f"xmesh = {0 if half else -lx / 2} {nx // 2 if half else nx} {lx / 2}\nymesh = -0.6e-6 30 0.6e-6\n{extra}\nend\n"
        with open(os.path.join(d, "in.ofd"), "w", encoding="utf-8") as f:
            f.write(L)
        r = subprocess.run([exe, "-n", "1", "-no-fdtd-out", "in.ofd"], cwd=d, capture_output=True, timeout=120)
        out = {"log": r.stdout.decode("utf-8", "replace")}
        with h5py.File(os.path.join(d, "time_series_data.h5"), "r") as f:
            for k in ("overlap", "modal_power", "power"):
                out[k] = f["/trace/" + k][:] if "/trace/" + k in f else None
            out["pin"] = float(f["/metadata/power_in"][()])
        return name, out

    g = "beam = 0.3e-6\nmodes = "
    jobs = [("x", 0, f"polarization = x\n{g}2"), ("y", 0, f"polarization = y\n{g}1"),
            ("full", 0, f"polarization = full 90\n{g}2"), ("yee", 0, f"polarization = full 90\nyee = 1\n{g}2"),
            ("yee_sym", 0, f"polarization = full 0\nyee = 1\nsymmetry = x\n{g}1"),
            ("yee_sym90", 0, f"polarization = full 90\nyee = 1\nsymmetry = x\n{g}1"),
            ("yee_square_modes1", 0, f"polarization = full 30\nyee = 1\n{g}1"), ("scalar", 0, f"{g}2"),
            ("two_full", 1, "polarization = full 0\nmodes = 5\nlaunch = mode 0:1 2:0.5"),
            ("two_yee", 1, "polarization = full 0\nyee = 1\nmodes = 5\nlaunch = mode 0:1 2:0.5")]
    with ThreadPoolExecutor(2) as ex:
        res = dict(ex.map(run, jobs))

    bad = 0

    def check(ok, name, detail):
        nonlocal bad
        bad += not ok
        print(f"[{' OK ' if ok else 'FAIL'}] {name:34s} {detail}")

    for name, _, extra in jobs:
        r = res[name]
        mp, ov = r["modal_power"], r["overlap"]
        if mp is None or len(mp) == 0:
            check(False, name, "modal_power がない")
            continue
        top = mp.max()
        if name.startswith("two"):
            p = mp[:, -1] / mp[0, -1]
            want = [1, 0, 0.25] + [0] * (len(p) - 3)
            err = max(abs(a - b) for a, b in zip(p, want))
            dev = (mp.max(axis=1) - mp.min(axis=1)).max() / top
            check(len(p) >= 3 and err < 1e-6 and dev < 1e-6, name + " : 1 : 0.5 の重ね合わせ",
                  f"電力比の誤差 {err:.1e}、z での変化 {dev:.1e} (overlap は {[round(float(v), 3) for v in ov[:, -1]]})")
        elif name == "scalar":
            d = abs(mp - ov * r["power"]).max() / top
            check(d < 1e-12, name + " : overlap x power", f"差 {d:.1e}")
        else:
            dev = (mp.max(axis=1) - mp.min(axis=1)).max() / top
            o = ov[mp[:, 0].argmax()]
            check(top > 0.1 * r["pin"] and dev < 1e-6, name + " : ガウシアン励振",
                  f"z での変化 {dev:.1e} (overlap は {o.min():.3f} 〜 {o.max():.3f})")
    print(f"{'FAILED' if bad else 'PASSED'} : {bad} failure(s)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
