#!/usr/bin/env python3
"""
2 次元 (スラブ) の計算、つまり x か y が 1 セルしかない入力の検証。1 セルの方向は一様として扱う。

  1. モードの neff が対称スラブの分散方程式の厳密解に一致し、1 セルの幅に依らない (近軸・広角、全偏波、x / y の入れ替え)
  2. 励振したモードが形を保ち、位相が exp(-i k0 (neff^2 - n0^2)/(2 n0) z) で進む (近軸)
  3. pml を付けても、まっすぐな無損失の導波路は減衰しない
  4. 曲げた導波路の放射損失が、等角写像した 1 次元の固有値問題 (複素座標伸長) の虚部に一致する
  5. 平らな境界に斜めに入射したビームの反射率が、横波数ごとの Fresnel の式に一致する
  6. 屈折率差が大きくても、無損失のスカラーは wideangle = 1 で電力を保存する (2 次元では x と y の分離の誤差が無い)

使い方:
  tests/check_slab.py --bin <obpm> [--workdir DIR]
"""
import argparse
import math
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

import h5py
import numpy as np

F0 = 1.93414489e14
K0 = 2 * math.pi * F0 / 2.99792458e8
N1, N2, W = 1.5, 1.45, 2e-6


def exact(tm):
    """対称スラブの基本モード : κ tan(κ W/2) = r γ (TE は r = 1、TM は r = (N1/N2)^2)"""
    r = (N1 / N2) ** 2 if tm else 1.0
    lo, hi = N2 + 1e-12, N1 - 1e-12
    for _ in range(200):
        n = (lo + hi) / 2
        k, g = K0 * math.sqrt(N1 ** 2 - n * n), K0 * math.sqrt(n * n - N2 ** 2)
        a = k * W / 2
        # 基本モードは a < π/2。n が小さいほど左辺が大きい
        if a >= math.pi / 2 or k * math.tan(a) > r * g:
            lo = n
        else:
            hi = n
    return (lo + hi) / 2


def bend_loss(tm, R, dx=25e-9, x0=-7e-6, x1=13e-6, wp=4e-6):
    """曲げ損失 [1/m]。n exp(x/R) の 1 次元の固有値を、外側に複素座標伸長を置いて逆反復で求める"""
    n = round((x1 - x0) / dx)
    xf = x0 + np.arange(n + 1) * dx
    xc = (xf[:-1] + xf[1:]) / 2

    def s(x):
        return 1 - 4j * np.clip((x - (x1 - wp)) / wp, 0, 1) ** 2
    e = (np.where(abs(xc) < W / 2, N1, N2) * np.exp(xc / R)) ** 2
    g = 1 / s(xf) / dx ** 2
    if tm:   # 磁界の形 : n^2 d/dx (1/n^2 dH/dx)
        g[1:-1] *= 2 / (e[1:] + e[:-1])
        g[0] /= e[0]
        g[-1] /= e[-1]
    a = (e if tm else 1) / s(xc) / K0 ** 2
    A = np.diag(e - a * (g[:-1] + g[1:])) + np.diag(a[:-1] * g[1:-1], 1) + np.diag(a[1:] * g[1:-1], -1)
    v = np.exp(-(xc / W) ** 2).astype(complex)
    q = exact(tm) ** 2
    B = np.linalg.inv(A - q * np.eye(n))
    for _ in range(60):
        u = B @ v
        mu = (v @ u) / (v @ v)
        v = u / np.abs(u).max()
    return -2 * K0 * np.sqrt(q + 1 / mu).imag


def reflectance(Ei, Er, dx, n1, n2, tm):
    """反射波の電力 / 入射波のスペクトルに Fresnel の式を掛けた電力。Ei は反射する前、Er は反射した後の界"""
    n = len(Ei)
    x = (np.arange(n) + 0.5 - n / 2) * dx
    k = 2 * math.pi * np.fft.fftfreq(n, dx)
    A, B = np.abs(np.fft.fft(Ei)) ** 2, np.abs(np.fft.fft(np.where(x < 0, Er, 0))) ** 2
    s = np.sign(k[np.argmax(A)])
    i = np.where((k * s > 0) & (A > 1e-2 * A.max()))[0]
    kx = np.abs(k[i])
    q = (n1 / n2) ** 2 if tm else 1.0
    k2 = np.sqrt(kx ** 2 - K0 ** 2 * (n1 ** 2 - n2 ** 2) + 0j)
    return B[(-i) % n].sum() / (A[i] * np.abs((kx - q * k2) / (kx + q * k2)) ** 2).sum()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--workdir", default="/tmp/slab_test")
    args = ap.parse_args()
    exe = os.path.abspath(args.bin)

    def run(job):
        """pol, wideangle, 1 セルの幅の半分, 一様な方向 (0 = y, 1 = x), H = 半幅, z, dz, 参照屈折率, 追加の行"""
        i, (pol, wa, half, tr, H, L, dz, n0, extra, *opt) = job
        n1, n2, core = opt if opt else (N1, N2, (-W / 2, W / 2))
        d = os.path.join(args.workdir, str(i))
        shutil.rmtree(d, ignore_errors=True)
        os.makedirs(d)
        a, b = ("y", "x") if tr else ("x", "y")
        g = f"-1 1 {core[0]} {core[1]}" if tr else f"{core[0]} {core[1]} -1 1"
        with open(os.path.join(d, "in.ofd"), "w", encoding="utf-8") as f:
            f.write(f"OpenBPM 2 2\ntitle = slab\n{a}mesh = {-H} {round(2 * H / 50e-9)} {H}\n{b}mesh = {-half} 1 {half}\n"
                    f"zmesh = 0 {round(L / dz)} {L}\nmaterial = 1 {n2 ** 2} 0 1 0\nmaterial = 1 {n1 ** 2} 0 1 0\n"
                    f"geometry = 2 1 -1 1 -1 1 -1 1\ngeometry = 3 1 {g} -1 1\nfeed = Z 0 0 0 1 0 0\n"
                    f"frequency2 = {F0} {F0} 0\nsolver = 100 10 1e-3\nabc = 0\nrefindex = {n0}\n"
                    f"polarization = {pol}\nwideangle = {wa}\n{extra}\nend\n")
        r = subprocess.run([exe, "-n", "1", "-no-fdtd-out", "in.ofd"], cwd=d, capture_output=True, timeout=120)
        log = r.stdout.decode("utf-8", "replace")
        out = {"neff": [float(v) for v in re.findall(r"mode \d+ : neff = (\S+)", log)], "warn": "*** warning" in log}
        with h5py.File(os.path.join(d, "time_series_data.h5"), "r") as f:
            out["z"], out["p"] = f["/trace/z"][:], f["/trace/power"][:]
            out["ov"] = f["/trace/overlap"][:].ravel()[-1] if "/trace/overlap" in f else float("nan")
            out["E"] = (f["/field/Efinal_r"][:] + 1j * f["/field/Efinal_i"][:]).ravel()
        return out

    results = []

    def check(name, got, want, tol):
        ok = abs(got - want) <= tol
        results.append(ok)
        print(f"[{' OK ' if ok else 'FAIL'}] {name} : {got:.6g} (期待 {want:.6g} ± {tol:.1g})")

    te, tm = exact(0), exact(1)
    jobs, R = {}, 150e-6
    n0 = 1.48
    for pol, wa in (("scalar", 0), ("scalar", 1), ("x", 0), ("y", 0), ("full 0", 0)):
        for half in (1e-6, 0.05e-6):
            for tr in (0, 1):
                # 位相を見る近軸は、分離して解く x と y の片方しか無いので ADI の誤差が残らないよう dz を細かくする
                jobs["neff", pol, wa, half, tr] = (pol, wa, half, tr, 8e-6, 4e-6, 0.05e-6, n0,
                                                   "modes = 2 excite" if pol == "full 0" else "modes = 1 excite")
    for pol, wa in (("scalar", 0), ("scalar", 1), ("scalar", 2), ("x", 0), ("full 0", 0)):
        for tr in (0, 1):
            jobs["pml", pol, wa, tr] = (pol, wa, 1e-6, tr, 10e-6, 200e-6, 0.5e-6, 1.482, "launch = mode 0\npml = 3e-6")
    for pol, wa in (("scalar", 0), ("scalar", 1), ("scalar", 2), ("y", 0), ("x", 0), ("full 0", 2)):
        jobs["bend", pol, wa] = (pol, wa, 1e-6, 0, 12e-6, 600e-6, 0.5e-6, 1.484,
                                 f"launch = mode 0\npml = 3e-6 1e-8\nbend = {R} 0")
    # 反射 : 1.5 から 1.6 へ、境界に対して 15 度で入射。反射波の中心が境界から 50 um 離れるまで伝搬する
    for pol, wa, tr in (("scalar", 0, 0), ("scalar", 1, 0), ("scalar", 1, 1), ("x", 1, 0)):
        for name, L in (("ref0", 30e-6), ("ref1", 317e-6)):
            b, t = ("0 -35e-6", "0 15") if tr else ("-35e-6 0", "15 0")
            jobs[name, pol, wa, tr] = (pol, wa, 1e-6, tr, 120e-6, L, 0.1e-6, 1.5, f"beam = 8e-6 {b}\nbeamtilt = {t}\npml = 8e-6",
                                       1.6 if name == "ref1" else 1.5, 1.5, (0, 1))
    for tr in (0, 1):
        jobs["power", tr] = ("scalar", 1, 1e-6, tr, 3e-6, 5e-6, 0.05e-6, 2.8, "beam = 0.3e-6", 3.48, 1.0, (-0.15e-6, 0.15e-6))
    with ThreadPoolExecutor(2) as ex:
        res = dict(zip(jobs, ex.map(run, enumerate(jobs.values()))))

    # 1. 50 nm の格子の誤差は 1e-5
    for (_, pol, wa, half, tr), r in ((k, r) for k, r in res.items() if k[0] == "neff"):
        name = f"{pol} wideangle = {wa}、{'x' if tr else 'y'} が 1 セル (幅 {2e6 * half:g} um)"
        want = [tm if (pol == "x" and not tr) or (pol == "y" and tr) else te] if pol != "full 0" else [te, tm]
        for m, w in enumerate(want):
            check(f"{name} : neff_{m + 1}", r["neff"][m] if m < len(r["neff"]) else float("nan"), w, 2e-5)
        if pol == "full 0":
            continue        # x 偏波で励振するモードの番号が向きで変わる。形は下の pml と曲げで見る
        check(f"{name} : 重なり", r["ov"], 1, 1e-4)
        if (pol, wa) == ("scalar", 0):
            got = np.angle(np.sum(r["E"]))
            check(f"{name} : 位相 [rad]", got, -K0 * (te ** 2 - n0 ** 2) / (2 * n0) * 4e-6, 2e-3)
    # 2. 1 セルの方向にも PML を置くと 3.6e4 /m になる
    for (_, pol, wa, tr), r in ((k, r) for k, r in res.items() if k[0] == "pml"):
        h = len(r["p"]) // 2
        a = -math.log(r["p"][-1] / r["p"][h]) / (r["z"][-1] - r["z"][h])
        check(f"{pol} wideangle = {wa}、{'x' if tr else 'y'} が 1 セル、pml : 減衰 [1/m]", a, 0, 0.5)
        results.append(not r["warn"])
        if r["warn"]:
            print("[FAIL] 1 セルの方向について pml の警告が出た")
    # 3. 差は、伝搬の参照屈折率と z の刻みによるもの (0.5 % 程度) と基準解の格子 (0.3 %)
    loss = {t: bend_loss(t, R) for t in (0, 1)}
    for (_, pol, wa), r in ((k, r) for k, r in res.items() if k[0] == "bend"):
        h = len(r["p"]) // 2
        a = -np.polyfit(r["z"][h:], np.log(r["p"][h:]), 1)[0]
        check(f"{pol} wideangle = {wa}、曲げ半径 150 um : 放射損失 / 固有値", a / loss[pol in ("x", "full 0")], 1, 0.02)

    # 4. 差は格子によるもの (50 nm で 0.6〜0.8 %、2 次で減る)。分離の誤差があると wideangle = 1 で -3〜-4 % になる
    for (_, pol, wa, tr), r in ((k, r) for k, r in res.items() if k[0] == "ref1"):
        e = reflectance(res["ref0", pol, wa, tr]["E"], r["E"], 50e-9, 1.5, 1.6, pol == "x")
        check(f"{pol} wideangle = {wa}、{'x' if tr else 'y'} が 1 セル、斜め入射 : 反射率 / Fresnel", e, 1, 0.015)
    # 5. 端からの漏れは無い (壁で反射する)。/trace/power の丸め程度まで保存する
    for tr in (0, 1):
        p = res["power", tr]["p"]
        check(f"3.48 / 1.0、wideangle = 1、{'x' if tr else 'y'} が 1 セル : 電力の最大 / 入射", p.max() / p[0], 1, 1e-6)
        results.append(not res["power", tr]["warn"])
        if res["power", tr]["warn"]:
            print("[FAIL] 電力を保存するのに警告が出た")

    print(f"{'FAILED' if not all(results) else 'PASSED'} : {results.count(False)} failure(s)")
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main())
