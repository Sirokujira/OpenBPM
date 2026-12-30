#!/usr/bin/env python3
"""
境界のセルの平均化 (smooth = <n>) の検証。

  1. 円形コア (完全ベクトル) : HE11 の neff が厳密解に単調に近づき、誤差が格子の幅にほぼ比例して減る
  2. 円形コア (スカラー) : LP01 の neff の誤差が、格子と中心の位置に依らず小さい
  3. 平板 (スカラー / 半ベクトル) : 境界が格子線に載っていないときの TE0 / TM0 の neff が厳密解に合う。平均化しないより正確
  4. 格子線に載った矩形・金属のコア・smooth = 1・ripfile : 結果が平均化しない場合と完全に一致する
  5. 出力される屈折率 (/field/n_out) から求めた断面積が解析値に一致する。損失も面積で平均される
  6. z で構造が変わるとき、断面が z ごとに更新される (z で切り替わる柱、円錐状の形状)
  7. 近軸と広角で、テーパを使っても同じ断面が使われる
  8. TPA 係数も面積で平均される : 円の中だけに TPA を付けた一様媒質で、透過率が強度の式の積分値に合う
  9. TPA の透過率が z の刻みに依らず厳密解に合う

使い方:
  tests/check_smooth.py --bin <obpm> [--workdir DIR]
"""
import argparse
import math
import os
import re
import shutil
import subprocess
import sys

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

import h5py
import numpy as np

F0 = 1.93414489e14
K0 = 2 * math.pi * F0 / 2.99792458e8
SIO2 = 2.085136


def slab(n1, n2, d, tm):
    """対称な平板 (厚さ d) の基本モードの neff。分散方程式 u tan(u) = r w を二分法で解く"""
    v2 = (K0 * d / 2) ** 2 * (n1 * n1 - n2 * n2)
    r = (n1 / n2) ** 2 if tm else 1.0
    lo, hi = 0.0, min(math.pi / 2, math.sqrt(v2))
    for _ in range(200):
        u = (lo + hi) / 2
        if u * math.tan(u) < r * math.sqrt(max(v2 - u * u, 0)):
            lo = u
        else:
            hi = u
    return math.sqrt(n1 * n1 - (u / (K0 * d / 2)) ** 2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--workdir", default="/tmp/smooth_test")
    args = ap.parse_args()
    exe = os.path.abspath(args.bin)
    results = []

    def check(name, ok, detail=""):
        results.append(bool(ok))
        print(f"[{' OK ' if ok else 'FAIL'}] {name}  {detail}")

    def run(name, xm, ym, zm, shapes, extra, clad=SIO2, nref=1.5):
        """shapes : (形状と座標の文字列, "比誘電率 導電率" または分散性材料の行)"""
        L = [f"xmesh = {xm}", f"ymesh = {ym}", f"zmesh = {zm}", f"material = 1 {clad} 0 1 0", "geometry = 2 1 -1 1 -1 1 -1 1"]
        for k, (g, m) in enumerate(shapes):
            L += [f"material = {m}", f"geometry = {k + 3} {g}"]
        d = os.path.join(args.workdir, name)
        shutil.rmtree(d, ignore_errors=True)
        os.makedirs(d)
        if "ripfile" in extra:
            np.savetxt(os.path.join(d, "n.csv"), np.where(np.hypot(*np.mgrid[-19.5:20, -19.5:20]) < 6, 2.0, 1.444), delimiter=",")
        with open(os.path.join(d, "in.ofd"), "w", encoding="utf-8") as f:
            f.write("OpenBPM 2 2\n" + "\n".join(L) + f"\nrefindex = {nref}\n{extra}\nfeed = Z 0 0 0 1 0 0\nfrequency2 = {F0} {F0} 0\nend\n")
        r = subprocess.run([exe, "-n", "1", "-no-fdtd-out", "in.ofd"], cwd=d, capture_output=True, timeout=200)
        res = {"out": r.stdout.decode("utf-8", "replace"), "rc": r.returncode}
        res["neff"] = [float(v) for v in re.findall(r"^mode \d+ : neff = (\S+)", res["out"], re.M)]
        if r.returncode == 0:
            with h5py.File(os.path.join(d, "time_series_data.h5"), "r") as f:
                f.visititems(lambda k, o: res.__setitem__("/" + k, o[()]) if isinstance(o, h5py.Dataset) else None)
        else:
            check(f"{name} : 正常終了", False, res["out"][-200:])
            res["neff"] = [math.nan]
        return res

    def disk(r, cx=0.0, cy=0.0, m="1 4.0 0 1 0"):
        return (f"13 {cx - r} {cx + r} {cy - r} {cy + r} -1 1", m)

    # 1. SiN の円形細線。厳密解は円形ステップコアの HE11 の分散方程式の根。
    #    比誘電率を等方に平均するので誤差は格子の幅の 1 次。上限は実測の約 1.1 倍
    exact, err = 1.689505, []
    for n, lim in ((30, 4.0e-3), (50, 2.5e-3), (80, 1.35e-3), (120, 8.5e-4)):
        m = f"-1.2e-6 {n} 1.2e-6"
        ne = run(f"he{n}", m, m, "0 2 2e-8", [disk(0.4e-6)], "polarization = full\nmodes = 1\nsmooth = 8", nref=1.69)["neff"]
        err.append(abs(ne[0] - exact) if ne else math.nan)
        check(f"円形細線 (完全ベクトル) {2400 / n:.0f} nm", err[-1] < lim, f"誤差 {err[-1]:.2e} < {lim}")
    p = math.log(err[0] / err[-1]) / math.log(4)
    check("円形細線 : 誤差が格子の幅にほぼ比例", err == sorted(err, reverse=True) and p > 0.9, f"次数 {p:.2f}")

    # 2. SMF。LP01 の厳密解 1.447188783。中心と格子のずれを変える
    e = {0: [], 8: []}
    for n in (40, 48, 60):
        for s in (0, 0.3e-6):
            for sm in e:
                m = f"-15e-6 {n} 15e-6"
                ne = run(f"smf{n}_{s}_{sm}", m, m, "0 2 2e-6", [disk(4.5e-6, s, 0.6 * s, "1 2.1025 0 1 0")], f"modes = 1\nsmooth = {sm}", nref=1.446)["neff"]
                e[sm].append(abs(ne[0] - 1.447188783) if ne else math.nan)
    check("SMF (スカラー) : 6 通りの格子と位置", max(e[8]) < 0.4 * max(e[0]) and max(e[8]) < 2.5e-5,
          f"誤差の最大 {max(e[8]):.1e} (平均化なし {max(e[0]):.1e})")

    # 3. 厚さ 0.5 um の平板を 40 nm の格子の途中に置く。y は端で E = 0 なので 1 方向だけの構造にはできず、長い矩形の
    #    モード 1, 2 から平板の値を外挿する : (4 n1^2 - n2^2) / 3 (data/sample/semivector_modes.ofd と同じ)
    for pol, tm in (("scalar", False), ("x", True)):
        ex = slab(1.7, 1.444, 0.5e-6, tm)
        err = {}
        for sm in (0, 16):
            err[sm] = []
            for s in (0.004e-6, 0.012e-6, 0.018e-6):
                r = run(f"slab_{pol}_{s}_{sm}", "-1.6e-6 80 1.6e-6", "-8e-6 40 8e-6", "0 2 2e-8",
                        [(f"1 {s - 0.25e-6} {s + 0.25e-6} -1 1 -1 1", "1 2.89 0 1 0")], f"polarization = {pol}\nmodes = 2\nsmooth = {sm}", nref=1.55)
                n1, n2 = (r["neff"] + [math.nan] * 2)[:2]
                err[sm].append(abs(math.sqrt((4 * n1 ** 2 - n2 ** 2) / 3) - ex))
        check(f"格子線に載らない平板 ({'TM' if tm else 'TE'}0)", max(err[16]) < 0.4 * max(err[0]),
              f"厳密 {ex:.6f}、誤差の最大 {max(err[16]):.1e} (平均化なし {max(err[0]):.1e})")

    # 4. 平均化しても変わらない場合
    def same(a, b):
        ks = [k for k in a if k.startswith("/") and "cputime" not in k and "elapsed" not in k and "iter_time" not in k]
        return a["rc"] == b["rc"] == 0 and all(np.array_equal(a[k], b[k], equal_nan=a[k].dtype.kind == "f") if hasattr(a[k], "dtype") else a[k] == b[k] for k in ks)

    m, w = "-1e-6 40 1e-6", 2 * math.pi * F0
    ga = 1e-6 * w
    be = 21 * (w * w + ga * ga) / ga
    box = "1 -0.25e-6 0.25e-6 -0.2e-6 0.2e-6 -1 1"
    for name, shapes, ex in (("格子線に載った矩形", [(box, "1 4 0 1 0")], "polarization = x\nmodes = 1"),
                             ("金属の円柱", [disk(0.33e-6, 0.01e-6, 0, f"2 1 {be} {-be} {ga}")], "beam = 0.3e-6"),
                             ("ripfile", [], "ripfile = n.csv\nbeam = 0.3e-6")):
        a, b = (run(f"same{len(results)}_{sm}", m, m, "0 10 1e-7", shapes, f"{ex}\nsmooth = {sm}", nref=1.6) for sm in (0, 8))
        check(f"{name} : 平均化しない場合と一致", same(a, b))
    check("ripfile との併用 : 警告", "keyword 'smooth" in b["out"])
    a, b = (run(f"one_{len(t)}", m, m, "0 10 1e-7", [disk(0.33e-6)], "beam = 0.3e-6" + t, nref=1.6) for t in ("", "\nsmooth = 1"))
    check("smooth = 1 : 省略時と一致", same(a, b))

    # 5. 断面積 : ∫(n^2 - n_clad^2) dA / (n_core^2 - n_clad^2)。16 x 16 点の標本化の誤差 (約 1e-4) を見込む
    r = run("area", m, m, "0 2 2e-8", [disk(0.33e-6, 0.013e-6, 0.007e-6, "1 4.0 2000 1 0")], "beam = 0.3e-6\nsmooth = 16", nref=1.6)
    n = r["/field/n_out_r"].astype(float) + 1j * r["/field/n_out_i"]
    da, S = (2e-6 / 40) ** 2, math.pi * 0.33e-6 ** 2
    ei = 2000 / (w * 8.8541878128e-12)
    check("屈折率の分布の断面積", abs(((n ** 2).real - SIO2).sum() * da / (4 - SIO2) / S - 1) < 5e-4, f"{((n ** 2).real - SIO2).sum() * da / (4 - SIO2) / S:.6f}")
    check("損失の面積平均", abs(abs((n ** 2).imag.sum()) * da / ei / S - 1) < 5e-4, f"{abs((n ** 2).imag.sum()) * da / ei / S:.6f}")

    # 6. z の途中で半径 0.3 -> 0.4 um に変わる柱と、Z 方向に細くなる角錐 : 最後のスライスの断面積
    step = [("13 -0.3e-6 0.3e-6 -0.3e-6 0.3e-6 0 0.5e-7", "1 4 0 1 0"), ("13 -0.4e-6 0.4e-6 -0.4e-6 0.4e-6 0.5e-7 1e-7", "1 4 0 1 0")]
    for name, extra in (("近軸", ""), ("広角", "\nwideangle = 1")):
        r = run(f"zstep{len(extra)}", m, m, "0 10 1e-7", step, "beam = 0.3e-6\nsmooth = 16" + extra, nref=1.6)
        got = (r["/field/n_out_r"].astype(float) ** 2 - SIO2).sum() * da / (4 - SIO2)
        check(f"z で切り替わる柱 ({name})", abs(got / (math.pi * 0.4e-6 ** 2) - 1) < 5e-4, f"{got / (math.pi * 0.4e-6 ** 2):.6f}")

    r = run("pyramid", m, m, "0 10 1e-7", [("43 -1e-7 1e-7 0.01e-6 0 1e-6 1e-6 0.6e-6 0.4e-6", "1 4 0 1 0")], "beam = 0.3e-6\nsmooth = 64", nref=1.6)
    # 辺が軸に平行なので、標本化の誤差は最大で分割の幅 (50 / 64 nm) / 辺の長さ の和 = 0.32%
    f = 1.95e-7 / 2e-7          # 最後のスライスの中心
    want = (1e-6 - f * 0.4e-6) * (1e-6 - f * 0.6e-6)
    got = (r["/field/n_out_r"].astype(float) ** 2 - SIO2).sum() * da / (4 - SIO2)
    check("角錐 : 最後のスライスの断面積", abs(got / want - 1) < 5e-3, f"{got / want:.6f}")

    # 7. テーパ : 入力断面を縮小して使う。近軸と広角で出力の屈折率が同じ
    a, b = (run(f"taper{len(x)}", m, m, "0 10 1e-7", [disk(0.4e-6)], "beam = 0.3e-6\ntaper = 0.8\nsmooth = 8" + x, nref=1.6) for x in ("", "\nwideangle = 1"))
    d = abs(a["/field/n_out_r"].astype(float) - b["/field/n_out_r"]).max()
    check("テーパ : 近軸と広角の屈折率が一致", d < 1e-5, f"差 {d:.1e}")

    # 8. 屈折率差の無い円 (半径 a、中心を格子からずらす) だけに TPA を付け、回折しない距離 (0.05 um << zR = 73 um。円の縁の
    #    段差がぼける幅も 0.15 um で格子より小さい) を通す。
    #    各点の強度は I(L) = I / (1 + beta I d) (d = その点が円の中にある距離) なので、断面で積分した値と比べる。
    #    セルの中の強度の差による誤差が見えないように、吸収が弱い条件 (約 0.2 %) で吸収率の相対誤差をみる。
    #    残る誤差は離散化の (dx / w0)^2 = 1 % 程度 (格子を半分にすると約 1/4 になる)。テーパでは断面の補間の分が加わる
    w0, xo, yo, be8 = 5e-6, 0.13e-6, -0.21e-6, 1.6e6
    t = (np.arange(2400) + 0.5) / 2400 * 30e-6 - 15e-6
    X, Y = np.meshgrid(t, t)
    G = np.exp(-2 * (X ** 2 + Y ** 2) / w0 ** 2)
    G /= G.sum() * (t[1] - t[0]) ** 2                              # P_in = 1 W
    for name, extra, ratio in (("近軸", "", 1), ("広角", "wideangle = 1", 1), ("完全ベクトル", "polarization = full", 1),
                               ("Yee 格子", "polarization = full\nyee = 1", 1), ("近軸 + テーパ", "taper = 0.5", 0.5),
                               ("広角 + テーパ", "wideangle = 1\ntaper = 0.5", 0.5)):
        e = {}
        for a in (0.9e-6, 1.05e-6, 1.2e-6):
            d = np.zeros_like(G)
            for iz in range(10):
                s = 1 - (1 - ratio) * iz / 10
                d += ((X - xo * s) ** 2 + (Y - yo * s) ** 2 < (a * s) ** 2) * 5e-9
            want = (G / (1 + be8 * 1e-11 * G * d)).sum() * (t[1] - t[0]) ** 2
            for sm in (0, 16):
                r = run(f"tpa{len(results)}_{a}_{sm}", "-15e-6 60 15e-6", "-15e-6 60 15e-6", "0 10 5e-8", [disk(a, xo, yo, "1 2.085136 0 1 0")],
                        f"beam = {w0}\ntpa = 3 {be8}\nsmooth = {sm}\n{extra}", nref=1.444)
                e.setdefault(sm, []).append(abs((1 - r["/trace/power"][-1] / r["/metadata/power_in"]) / (1 - want) - 1))
        check(f"TPA の面積平均 ({name})", max(e[16]) < 2e-2 and max(e[16]) < 0.3 * max(e[0]),
              f"吸収率 {1 - want:.5f}、相対誤差の最大 {max(e[16]):.1e} (平均化なし {max(e[0]):.1e})")

    # 9. 一様媒質の全体に TPA を付けたガウシアンの透過率は ln(1 + s) / s (s = beta I0 L、回折なし)。z の刻みに依らない
    s9 = 2.0
    b9 = s9 / (2 / (math.pi * w0 ** 2) * 5e-8) * 1e11
    for name, extra in (("近軸", ""), ("広角", "wideangle = 1"), ("Yee 格子", "polarization = full\nyee = 1")):
        t9 = []
        for nz in (2, 20):
            r = run(f"tpaz{len(results)}_{nz}", "-15e-6 60 15e-6", "-15e-6 60 15e-6", f"0 {nz} 5e-8", [("1 -1 1 -1 1 -1 1", "1 2.085136 0 1 0")],
                    f"beam = {w0}\ntpa = 3 {b9}\n{extra}", nref=1.444)
            t9.append(r["/trace/power"][-1] / r["/metadata/power_in"])
        check(f"TPA の減衰式 ({name})", max(abs(t - math.log(1 + s9) / s9) for t in t9) < 1e-3,
              f"厳密 {math.log(1 + s9) / s9:.5f}、2 ステップ {t9[0]:.5f}、20 ステップ {t9[1]:.5f}")

    print(f"{'FAILED' if not all(results) else 'PASSED'} : {results.count(False)} failure(s)")
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main())
