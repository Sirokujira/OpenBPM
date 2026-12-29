#!/usr/bin/env python3
"""
近軸 (既定の経路) の吸収と電力の検証。

  1. 弱い吸収 : 1 ステップの減衰が単精度の分解能より小さくても、P/P0 = exp(-2*k0*n''*z)
  2. 強い吸収 : 1 ステップでほとんど消える媒質でも同じ式 (0 除算で NaN にならない)
  3. mm 級の領域 : 端部吸収体の減衰が大きくても結果が有限で、ビーム幅が理論どおり
  4. ビームから離れた金属 : そのセルの界が 0 になるだけで、全体の電力は保存する
  5. 屈折率差の大きいスラブの導波モード : 減衰が、同じ差分演算子 (複素 n^2) の固有値と一致する。
     近軸と広角 (wideangle = 2) の両方
  6. セル数の多い断面 : 界から求めた電力 (/trace/power) が保存する
  7. pml と長い伝搬 : 導波モードの電力に単精度の丸めが溜まらない

使い方:
  tests/check_absorption.py --bin <obpm> [--workdir DIR]
"""
import argparse
import cmath
import math
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

import h5py
import numpy as np

C0 = 2.99792458e8
F0 = 1.93414489e14
K0 = 2 * math.pi * F0 / C0
EPS0 = 8.8541878128e-12


def index(epsr, sigma):
    """複素屈折率 nr + i*ni (ni > 0 が吸収)"""
    n = cmath.sqrt(complex(epsr, -sigma / (2 * math.pi * F0 * EPS0)))
    return complex(n.real, -n.imag)


def sigma_of(epsr, ni):
    """n'' = ni になる導電率 (nr は sqrt(epsr + ni^2))"""
    return 2 * math.sqrt(epsr + ni * ni) * ni * 2 * math.pi * F0 * EPS0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--workdir", default="/tmp/absorption_test")
    args = ap.parse_args()
    exe = os.path.abspath(args.bin)

    def run(name, body):
        d = os.path.join(args.workdir, name)
        shutil.rmtree(d, ignore_errors=True)
        os.makedirs(d)
        with open(os.path.join(d, "in.ofd"), "w", encoding="utf-8") as f:
            f.write(f"OpenBPM 2 2\n{body}\nfeed = Z 0 0 0 1 0 0\nfrequency2 = {F0} {F0} 0\nend\n")
        r = subprocess.run([exe, "-n", "2", "-no-fdtd-out", "in.ofd"], cwd=d, capture_output=True, timeout=300)
        if r.returncode:
            return None
        with h5py.File(os.path.join(d, "time_series_data.h5"), "r") as f:
            return {"T": f["/trace/power"][-1] / f["/metadata/power_in"][()], "w": f["/trace/width_x"][-1],
                    "trace": f["/trace/power"][:] / f["/metadata/power_in"][()]}

    results = []

    def check(name, got, want, tol, rel=True):
        err = abs(got - want) / (abs(want) if rel else 1)
        ok = err <= tol             # NaN は不合格
        results.append(ok)
        print(f"[{' OK ' if ok else 'FAIL'}] {name}  {got:.6g} (理論 {want:.6g}、差 {err:.1e} <= {tol:g})", flush=True)

    def uniform(ni, nz, dz, half=20e-6, n=40, w=6e-6):
        s = sigma_of(2.25, ni)
        nr = index(2.25, s).real
        return (f"xmesh = {-half} {n} {half}\nymesh = {-half} {n} {half}\nzmesh = 0 {nz} {nz * dz}\n"
                f"material = 1 2.25 {s} 1 0\ngeometry = 2 1 -1 1 -1 1 -1 1\nbeam = {w}\nrefindex = {nr}")

    # 5. スラブ (y は 1 セル)。コア n = 3.48、クラッド 1.444、コアだけに吸収
    nx, half, core, nz, dz = 60, 0.9e-6, 0.15e-6, 200, 20e-9
    dx = 2 * half / nx
    ec, sc = 3.48 ** 2, sigma_of(3.48 ** 2, 1e-3)
    x = -half + dx * (np.arange(nx) + 0.5)
    n2 = np.where(np.abs(x) < core, index(ec, sc) ** 2, 1.444 ** 2 + 0j)
    A = (np.diag(np.full(nx - 1, 1.0), 1) + np.diag(np.full(nx - 1, 1.0), -1) - 2 * np.eye(nx)) / (dx * K0) ** 2
    ev = np.linalg.eigvals(A + np.diag(n2))
    neff = cmath.sqrt(ev[np.argmax(ev.real)])
    slab = (f"xmesh = {-half} {nx} {half}\nymesh = -1e-6 1 1e-6\nzmesh = 0 {nz} {nz * dz}\n"
            f"material = 1 {1.444 ** 2} 0 1 0\nmaterial = 1 {ec} {sc} 1 0\n"
            f"geometry = 2 1 -1 1 -1 1 -1 1\ngeometry = 3 1 {-core} {core} -1 1 -1 1\nrefindex = {neff.real}\nlaunch = mode")

    jobs = {
        "weak1": uniform(5 / (2 * K0), 1000, 0.1e-6),
        "weak2": uniform(0.05 / (2 * K0), 1000, 0.1e-6),
        "strong": uniform(1.5, 5, 1e-6),
        "strong1": uniform(4.0, 2, 4e-6),
        "mm": "xmesh = -1e-3 100 1e-3\nymesh = -1e-3 100 1e-3\nzmesh = 0 40 4e-3\nbeam = 100e-6\nrefindex = 1.0",
        # 金属 (n'' = 6.8) の板をビームから 4 ウェスト以上離して置く。dz = 2 um で 1 ステップの減衰は exp(-110)
        "metal": ("xmesh = -20e-6 60 20e-6\nymesh = -20e-6 60 20e-6\nzmesh = 0 10 20e-6\n"
                  f"material = 1 2.25 0 1 0\nmaterial = 1 1 {sigma_of(1.0, 6.8)} 1 0\ngeometry = 2 1 -1 1 -1 1 -1 1\n"
                  "geometry = 3 1 -1 -14e-6 -1 1 -1 1\nbeam = 3e-6\nrefindex = 1.5"),
        "slab0": slab, "slab2": slab + "\nwideangle = 2",
        "large": "xmesh = -50e-6 700 50e-6\nymesh = -50e-6 700 50e-6\nzmesh = 0 3 3e-6\nbeam = 10e-6\nrefindex = 1.0",
    }
    # 裾が pml に届かない強く閉じ込めたモード。壁に届く強度は exp(-2*γ*8um) = 1e-9 程度
    jobs["pml"] = ("xmesh = -10e-6 80 10e-6\nymesh = -10e-6 80 10e-6\nzmesh = 0 3000 3000e-6\n"
                   "material = 1 2.085136 0 1 0\nmaterial = 1 2.4025 0 1 0\ngeometry = 2 1 -1 1 -1 1 -1 1\n"
                   "geometry = 3 1 -1e-6 1e-6 -1e-6 1e-6 -1 1\npml = 3e-6\nlaunch = mode 0\nrefindex = 1.49")
    with ThreadPoolExecutor(2) as ex:
        res = dict(zip(jobs, ex.map(lambda k: run(k, jobs[k]), jobs)))
    for k, r in res.items():
        if r is None:
            results.append(False)
            print(f"[FAIL] {k} : obpm が異常終了")
            res[k] = {"T": float("nan"), "w": float("nan"), "trace": np.array([float("nan")])}

    # 1. 減衰量 1 - T を比べる。/trace/power は単精度の界の和なので、T に 1e-7 程度の丸めが残る
    check("弱い吸収 5 /m、dz = 0.1 um : 減衰量", 1 - res["weak1"]["T"], -math.expm1(-5 * 1e-4), 5e-4)
    check("弱い吸収 0.05 /m、dz = 0.1 um : 減衰量", 1 - res["weak2"]["T"], -math.expm1(-0.05 * 1e-4), 0.05)
    # 2. 対数で比べる (T は 1e-26、1e-113)
    check("強い吸収 n'' = 1.5 : ln T", math.log(max(res["strong"]["T"], 1e-300)), -2 * K0 * 1.5 * 5e-6, 1e-4)
    t = res["strong1"]["trace"]
    check("強い吸収 n'' = 4、1 ステップで exp(-130) : 有限", float(np.all(np.isfinite(t)) and t[-1] < 1e-30), 1, 0)
    # 3. レイリー長 pi*w0^2/lambda = 20 mm に対し 4 mm
    zr = math.pi * (100e-6) ** 2 / (C0 / F0)
    check("2 mm 角、dz = 100 um : 電力", res["mm"]["T"], 1, 1e-6)
    check("2 mm 角、dz = 100 um : ビーム幅", res["mm"]["w"], 100e-6 * math.sqrt(1 + (4e-3 / zr) ** 2), 5e-3)
    check("離れた金属 : 電力", res["metal"]["T"], 1, 1e-2)
    # 5. 固有値との差は、近軸の ADI の分離誤差と launch = mode のモード (実数の屈折率で求める) の差
    want = 2 * K0 * neff.imag
    for k, name in (("slab0", "近軸"), ("slab2", "広角")):
        check(f"スラブのモードの減衰 [1/m] ({name})", -math.log(max(res[k]["T"], 1e-300)) / (nz * dz), want, 5e-3)
    check("700 x 700 セル : 電力", res["large"]["T"], 1, 1e-6)

    # 7. 入射直後の放射を除いて後半の 1500 ステップで比べる。残る放射の減衰が 3e-6 程度、
    # 係数が単精度だと 1 ステップあたり 1.3e-7 ずつ増えて 2e-4 になる
    t = res["pml"]["trace"]
    check("pml、導波モードを 1500 ステップ : 電力", t[-1] / t[len(t) // 2], 1, 2e-5)

    print(f"{'FAILED' if not all(results) else 'PASSED'} : {results.count(False)} failure(s)")
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main())
