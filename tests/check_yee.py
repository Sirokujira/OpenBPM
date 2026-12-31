#!/usr/bin/env python3
"""
完全ベクトルの Yee 格子 (yee = 1) の検証 (入力から HDF5 出力まで)。

  1. シリコン細線 (空気中) : HE11 の neff が厳密解に合い、基本モードを 100 ステップ伝搬しても電力が変わらない
  2. 対称境界 : 1/2・1/4 領域の結果 (neff・電力・Ey の割合・モードの重なり・電界) が全領域と一致する
  3. ガウシアン励振 : 中心の対称性、入射電力、出力の電界と強度が互いに合う (どれもセル中心の値)
  4. 弱い屈折率差 : 従来の格子とほぼ同じ結果になる (テーパ・曲げ・PML・傾き・広角)
  5. TPA : 減衰が従来の格子と合う
  6. 完全ベクトル以外で指定すると警告し、結果は省略時と一致する。yee = 0 は省略時と一致する
  7. 偽の成長で電力が増えたら警告する。evdamp で止めたときは警告しない

使い方:
  tests/check_yee.py --bin <obpm> [--workdir DIR]
"""
import argparse
import os
import re
import shutil
import subprocess
import sys

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

import h5py
import numpy as np

HE11 = 2.754070          # n = 3.48 / 1, 直径 0.5 um, 波長 1.55 um の厳密解 (tests/test_fullvec.cpp と同じ)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--workdir", default="/tmp/yee_test")
    args = ap.parse_args()
    exe = os.path.abspath(args.bin)
    results = []

    def check(name, ok, detail=""):
        results.append(bool(ok))
        print(f"[{' OK ' if ok else 'FAIL'}] {name}  {detail}")

    def run(name, x, y, z, geom, extra):
        d = os.path.join(args.workdir, name)
        if os.path.isdir(d):
            shutil.rmtree(d)
        os.makedirs(d)
        with open(os.path.join(d, "in.ofd"), "w", encoding="utf-8") as f:
            f.write(f"OpenBPM 2 2\nxmesh = {x}\nymesh = {y}\nzmesh = {z}\n{geom}\nfeed = Z 0 0 0 1 0 0\n"
                    f"frequency2 = 1.93414489e14 1.93414489e14 0\nsolver = 100 10 1e-3\npolarization = full\n{extra}\nend\n")
        p = subprocess.run([exe, "-n", "2", "-no-fdtd-out", "in.ofd"], cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        r = {"rc": p.returncode, "out": p.stdout.decode("utf-8", "replace")}
        if p.returncode == 0:
            with h5py.File(os.path.join(d, "time_series_data.h5"), "r") as f:
                f.visititems(lambda n, o: r.__setitem__("/" + n, o[()]) if isinstance(o, h5py.Dataset) else None)
            r["ex"] = r["/field/Efinal_r"] + 1j * r["/field/Efinal_i"]
            r["ey"] = r["/field/Efinal_y_r"] + 1j * r["/field/Efinal_y_i"] if "/field/Efinal_y_r" in r else None
            m = re.search(r"Ey power fraction at z_end = (\S+)", r["out"])
            r["py"] = float(m[1]) if m else None
        else:
            print(r["out"][-600:])
        return r

    # 1, 2. シリコン細線 (refindex を neff に合わせると evdamp による減衰が基本モードにかからない)
    si = "material = 1 12.1104 0 1 0\ngeometry = 2 13 -0.25e-6 0.25e-6 -0.25e-6 0.25e-6 0 5e-6"
    ex = "refindex = 2.753347\nyee = 1\nsmooth = 16\nevdamp = 0.6\nmodes = 1 excite"
    full, half = "-0.45e-6 36 0.45e-6", "0 18 0.45e-6"
    a = run("si", full, full, "0 100 5e-6", si, ex)
    ne, p = a["/modes/neff"][0], a["/trace/power"]
    check("シリコン細線 HE11 の neff", abs(ne / HE11 - 1) < 1e-3, f"{ne:.6f} (厳密 {HE11:.6f})")
    check("基本モードの伝搬", abs(p / p[0] - 1).max() < 1e-6 and a["/trace/overlap"][0].min() > 1 - 1e-6,
          f"電力の変化 {abs(p / p[0] - 1).max():.1e}、重なりの最小 {a['/trace/overlap'][0].min():.8f}")
    for name, x, y, s, k in (("x", half, full, "symmetry = x sym", 2), ("x, y", half, half, "symmetry = x sym\nsymmetry = y sym", 4)):
        b = run(f"si_sym{k}", x, y, "0 100 5e-6", si, ex + "\n" + s)
        ny, nx = b["ex"].shape
        d = max(abs(a[c][-ny:, -nx:] - b[c]).max() for c in ("ex", "ey"))
        md = max(abs(abs(a[c][-ny:, -nx:]) / abs(a[c]).max() - abs(b[c]) / abs(b[c]).max()).max() for c in ("/modes/mode1", "/modes/mode1_y"))
        dp = abs(b["/trace/power"] * k / p - 1).max()
        check(f"対称境界 {name}", abs(b["/modes/neff"][0] - ne) < 1e-8 and d < 1e-5 and md < 1e-5 and dp < 1e-6 and abs(b["py"] - a["py"]) < 1e-6
              and b["/trace/overlap"][0].min() > 1 - 1e-6, f"neff の差 {abs(b['/modes/neff'][0] - ne):.1e}、電界 {d:.1e}、電力 {dp:.1e}")

    # 3. ガウシアン励振 (45 度偏波)。一様媒質なので対称性が正確に保たれる
    w = 1.5e-6
    b = run("gauss", "-6e-6 60 6e-6", "-6e-6 60 6e-6", "0 20 4e-6", "material = 1 2.25 0 1 0\ngeometry = 2 1 -1 1 -1 1 -1 1",
            f"polarization = full 45\nbeam = {w}\nyee = 1\nframes = 1 complex")
    dA = (12e-6 / 60) ** 2
    sym = max(abs(abs(b[c]) - abs(b[c][::-1, ::-1])).max() for c in ("ex", "ey"))
    cx = max(abs(b["/trace/centroid_x"]).max(), abs(b["/trace/centroid_y"]).max())
    P0 = np.pi * w * w / 2
    check("ガウシアン : 中心の対称性", sym < 1e-6 and cx < 1e-12, f"電界 {sym:.1e}、重心 {cx:.1e} m")
    # 面の上で計算するので、電力は離散和の精度で解析値に合う (領域の端の |E|^2 は e^-32)
    check("ガウシアン : 電力", abs(b["/trace/power"][-1] / P0 - 1) < 1e-5 and np.ptp(b["/trace/power"]) / P0 < 1e-6, f"{b['/trace/power'][-1] / P0:.5f}")
    I = abs(b["ex"]) ** 2 + abs(b["ey"]) ** 2
    F = b["/field/frames"][-1]
    # 振幅の平均の 2 乗と 2 乗の平均の差は (dx dE/dx / 2)^2 <= (dx / w)^2 e^-1 / 2 = 0.33 %
    check("ガウシアン : 強度と電界が合う", abs(F - I).max() / I.max() < 5e-3 and abs(b["/field/frames_r"][-1] - b["ex"].real).max() < 1e-6, f"{abs(F - I).max() / I.max():.1e}")

    # 4, 5. 弱い屈折率差 (1.46 / 1.45) のファイバ。2 つの格子の差は格子の幅の 2 乗で減る
    #       (0.5 / 0.25 / 0.125 um で 1 - 重なり = 9e-4 / 2.4e-4 / 6e-5)
    smf = "material = 1 2.1025 0 1 0\nmaterial = 1 2.1316 0 1 0\ngeometry = 2 1 -1 1 -1 1 -1 1\ngeometry = 3 13 -4e-6 4e-6 -3e-6 3e-6 -1 1"
    m = "-12e-6 96 12e-6"
    for name, extra in (("テーパ・曲げ", "taper = 0.8\nbend = 5e-3"), ("PML・傾き", "pml = 3e-6\nbeamtilt = 6 4"),
                        ("分離しない広角", "wideangle = 2\nmodes = 2"), ("モード励振・偏波角 30 度", "launch = mode 0\npolarization = full 30"),
                        ("TPA", "tpa = 3 100\npowersweep = 10 100 2")):
        r = [run(f"weak{len(results)}_{y}", m, m, "0 50 100e-6", smf, f"refindex = 1.455\nbeam = 3e-6\nsmooth = 8\nyee = {y}\n{extra}") for y in (0, 1)]
        i0, i1 = (abs(q["ex"]) ** 2 + abs(q["ey"]) ** 2 for q in r)
        t0, t1 = (q["/trace/power"][-1] / q["/trace/power"][0] for q in r)
        ov = abs((r[0]["ex"].conj() * r[1]["ex"] + r[0]["ey"].conj() * r[1]["ey"]).sum()) ** 2 / (i0.sum() * i1.sum())
        ok = ov > 0.9995 and abs(t1 / t0 - 1) < 2e-3 and abs(r[0]["py"] - r[1]["py"]) < 1e-3
        check(f"弱い屈折率差 ({name})", ok, f"重なり {ov:.6f}、透過率 {t0:.5f} / {t1:.5f}、Ey {r[0]['py']:.5f} / {r[1]['py']:.5f}")

    # 6. 省略時と一致
    def same(a, b):
        ks = [k for k in a if k.startswith("/") and "cputime" not in k and "elapsed" not in k and "iter_time" not in k]
        return a["rc"] == b["rc"] == 0 and all(np.array_equal(a[k], b[k], equal_nan=a[k].dtype.kind == "f") if hasattr(a[k], "dtype") else a[k] == b[k] for k in ks)

    for name, pol in (("yee = 0", "full"), ("半ベクトルで指定", "x"), ("スカラーで指定", "scalar")):
        y = 0 if pol == "full" else 1
        a, b = (run(f"off_{pol}{len(t)}", m, m, "0 10 20e-6", smf, f"polarization = {pol}\nbeam = 3e-6{t}") for t in ("", f"\nyee = {y}"))
        check(f"{name} : 省略時と一致", same(a, b) and (("keyword 'yee" in b["out"]) == bool(y)))

    # 7. シリコン細線にガウシアンを入れて長く伝搬すると、evdamp なしでは偽の成分が指数的に増える。利得の無い構造なので警告する
    for name, damp in (("evdamp なし", 0), ("evdamp = 0.6", 0.6)):
        r = run(f"grow{damp}", full, full, "0 100 5e-6", si, f"refindex = 2.754\nyee = 1\nsmooth = 16\nbeam = 0.2e-6\nevdamp = {damp}")
        g = (r["/trace/power"] / r["/metadata/power_in"]).max()
        check(f"電力の増加の警告 ({name})", ("the power grew to" in r["out"]) == (damp == 0) and (g > 100) == (damp == 0), f"最大 {g:.3g} 倍")

    print(f"{'FAILED' if not all(results) else 'PASSED'} : {results.count(False)} failure(s)")
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main())
