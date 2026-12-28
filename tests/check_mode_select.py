#!/usr/bin/env python3
"""
モード解析とモード励振で、正しいモードが選ばれることの検証。

  1. スカラー (modes = n) : 近接した組のある多モード導波路で、本数・順番・neff が、同じ差分演算子を
     numpy で直接解いた固有値と一致する。金属に接する導波路でも一致する。対称性の高い構造 (3 x 3 のコアの列、
     リング形のコア) で上位のモードを見落とさない。金属の表面波 (誘電体の屈折率より neff が大きい) も求まる
  2. 完全ベクトルの基本モード (launch = mode 0) : 屈折率差の大きい細線で、指定した偏波のモードが励振される
  3. 偏波角 : 円形コア (格子や中心の位置に依らず)、わずかに縦長のコア、離れた 2 コア、対称境界で、励振した界の向きが
     指定どおりになる。片方の偏波が導波しない構造では、そのことを警告する
  4. 基板の屈折率より neff が低い状態を導波モードとして返さない
  5. 複素の固有値が導波域に現れても、その下の導波モードを取りこぼさない
  6. 縮退した LP11 の向きが x 軸に揃う
  7. 近接した固有値が多いコアの列でも最上位のモードを見落とさない。階段状の角の見かけの状態を返さない
  8. 傾いた細線では、励振した界の実際の角度を知らせる。混成したモードを 2 つ混ぜない
  9. 離れた 2 コアの基本モードは左右の電力が等しい (偶モードだけが励振される)

使い方:
  tests/check_mode_select.py --bin <obpm> [--workdir DIR]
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
AIR, SIO2, SI = 1.0, 2.085136, 12.1104


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--workdir", default="/tmp/mode_select_test")
    args = ap.parse_args()
    exe = os.path.abspath(args.bin)

    def case(lx, nx, ly, ny, clad, shapes, extra, nref=1.6, nz=2, dz=10e-9, x0=None):
        """領域 lx x ly [m] (x の始端は x0、省略時 -lx / 2)。shapes : (形状, x1, x2, y1, y2, 比誘電率)"""
        x0 = -lx / 2 if x0 is None else x0
        L = [f"xmesh = {x0} {nx} {x0 + lx}", f"ymesh = {-ly / 2} {ny} {ly / 2}", f"zmesh = 0 {nz} {nz * dz}",
             f"material = 1 {clad} 0 1 0", "geometry = 2 1 -1 1 -1 1 -1 1"]
        for k, s in enumerate(shapes):
            eps = s[5]
            # 負の比誘電率は分散性材料で与える : eps = einf + be / (ce + i w) の代わりに ae = 0, 虚部 ~ 0
            if eps < 0:
                w = 2 * math.pi * F0
                g = 1e-6 * w
                be = (1 - eps) * (w * w + g * g) / g
                L.append(f"material = 2 1 {be} {-be} {g}")
            else:
                L.append(f"material = 1 {eps} 0 1 0")
            L.append(f"geometry = {k + 3} {s[0]} {s[1]} {s[2]} {s[3]} {s[4]} -1 1")
        return "\n".join(L + [f"refindex = {nref}"]) + "\n" + extra

    def run(name, body):
        d = os.path.join(args.workdir, name)
        shutil.rmtree(d, ignore_errors=True)
        os.makedirs(d)
        with open(os.path.join(d, "in.ofd"), "w", encoding="utf-8") as f:
            f.write(f"OpenBPM 2 2\n{body}\nfeed = Z 0 0 0 1 0 0\nfrequency2 = {F0} {F0} 0\nend\n")
        r = subprocess.run([exe, "-n", "1", "-no-fdtd-out", "in.ofd"], cwd=d, capture_output=True, timeout=200)
        out = r.stdout.decode("utf-8", "replace")
        res = {"rc": r.returncode, "out": out, "neff": [float(v) for v in re.findall(r"^mode \d+ : neff = (\S+)", out, re.M)]}
        if r.returncode == 0:
            with h5py.File(os.path.join(d, "time_series_data.h5"), "r") as f:
                res["E"] = f["/field/Efinal_r"][:] + 1j * f["/field/Efinal_i"][:]
                res["n"] = f["/field/n_out_r"][:]
                res["eta"] = f["/trace/overlap"][:, -1] if "/trace/overlap" in f else []
                if "/field/Efinal_y_r" in f:
                    Ey = f["/field/Efinal_y_r"][:] + 1j * f["/field/Efinal_y_i"][:]
                    px, py = (abs(res["E"]) ** 2).sum(), (abs(Ey) ** 2).sum()
                    res["ey"] = py / (px + py)
                    # 偏波の向き [度] (0 〜 180) : 2 成分の強度と相関から
                    res["ang"] = math.degrees(math.atan2(2 * np.vdot(res["E"], Ey).real, px - py)) / 2 % 180
        return res

    results = []

    def check(name, ok, detail=""):
        results.append(bool(ok))
        print(f"[{' OK ' if ok else 'FAIL'}] {name}  {detail}", flush=True)

    def exact(n2, dx, dy, thr):
        """スカラーの差分演算子の固有値から neff (領域外は E = 0)"""
        ny, nx = n2.shape
        A = np.diag(n2.ravel())
        for m, step, h in ((nx, 1, dx), (ny, nx, dy)):
            c = 1 / (h * K0) ** 2
            i = np.arange(nx * ny)
            A[i, i] -= 2 * c
            j = i[(i % nx < nx - 1)] if step == 1 else i[: nx * (ny - 1)]
            A[j, j + step] += c
            A[j + step, j] += c
        v = np.linalg.eigvalsh(A)[::-1]
        return np.sqrt(v[v > thr])

    si_x = case(1.6e-6, 64, 1.2e-6, 48, SIO2, [(1, -225e-9, 225e-9, -110e-9, 110e-9, SI)], "launch = mode 0\nmodes = 2\n", 2.2)
    si_y = case(1.2e-6, 48, 1.6e-6, 64, SIO2, [(1, -110e-9, 110e-9, -225e-9, 225e-9, SI)], "launch = mode 0\nmodes = 2\n", 2.2)

    def smf(n, w, h, shape, clad, core, extra):
        return case(48e-6, n, 48e-6, n, clad, [(shape, -w / 2, w / 2, -h / 2, h / 2, core)], extra, 1.446, 2, 1e-6)

    def strip(w, h, extra):
        return case(4e-6, 80, 3e-6, 60, AIR, [(1, -1, 1, -1, -h / 2, SIO2), (1, -w / 2, w / 2, -h / 2, h / 2, 4.0)], extra, 1.6)

    def pair(d, extra):   # 5 um 角のコア 2 本、中心の間隔 d
        w = 2.5e-6
        return case(64e-6, 64, 24e-6, 24, SIO2, [(1, s * d / 2 - w, s * d / 2 + w, -w, w, 2.1316) for s in (-1, 1)], extra, 1.446, 2, 1e-6)

    off = [(13, -4.4e-6, 4.6e-6, -4.9e-6, 4.1e-6, 2.1025)]   # 中心が (0.1, -0.4) um の円形コア

    jobs = {
        "offset": case(3.2e-6, 32, 3.2e-6, 32, SIO2, [(13, -1.04e-6, 1e-6, -0.96e-6, 1.08e-6, 4.0)], "modes = 8", 1.8),
        "ellipse": case(3.2e-6, 32, 3.2e-6, 32, SIO2, [(13, -1.02e-6, 1.02e-6, -0.95e-6, 0.95e-6, 4.0)], "modes = 8", 1.8),
        "metal": case(4e-6, 40, 4e-6, 40, AIR, [(1, -1, 1, -1, -0.5e-6, -100.0), (1, -0.6e-6, 0.6e-6, -0.5e-6, 0.5e-6, 2.25)], "modes = 3", 1.3),
        "nine": case(28e-6, 40, 28e-6, 40, SIO2, [(1, x - 2.8e-6, x + 2.8e-6, y - 2.8e-6, y + 2.8e-6, 2.12)
                                                  for x in (-8.4e-6, 0, 8.4e-6) for y in (-8.4e-6, 0, 8.4e-6)], "modes = 4", 1.45, 2, 1e-6),
        "ring": case(42.67e-6, 48, 42.67e-6, 48, SIO2, [(13, -r, r, -r, r, e) for r, e in ((16e-6, 2.13), (12e-6, SIO2))],
                     "polarization = full\nmodes = 2 excite", 1.45, 2, 1e-6),
        "spp": case(8e-6, 48, 3.2e-6, 48, SIO2, [(1, -1, 1, -1, -0.8e-6, -20.0)], "polarization = full\nmodes = 3", 1.45),
        "spp90": case(8e-6, 48, 3.2e-6, 48, SIO2, [(1, -1, 1, -1, -0.8e-6, -20.0)], "polarization = full 90\nlaunch = mode 0\nmodes = 1", 1.45),
        "si0": si_x + "polarization = full 0", "si90": si_x + "polarization = full 90", "si45": si_x + "polarization = full 45",
        "tall0": si_y + "polarization = full 0",
        "tall_excite": si_y.replace("launch = mode 0\nmodes = 2", "modes = 1 excite") + "polarization = full 0",
        "strip1": strip(0.8e-6, 0.4e-6, "polarization = x\nmodes = 8 excite"),
        "strip0": strip(0.4e-6, 0.2e-6, "polarization = x\nmodes = 1 excite"),
        "complex": case(3.2e-6, 64, 1.8e-6, 36, AIR, [(1, -0.8e-6, 0.8e-6, -0.2e-6, 0.2e-6, SI)], "polarization = full\nmodes = 15", 2.5),
        "lp11": case(24e-6, 48, 24e-6, 48, SIO2, [(13, -7e-6, 7e-6, -7e-6, 7e-6, 2.1316)], "launch = mode 1", 1.45),
        "half90": case(1e-6, 32, 1.32e-6, 48, SIO2, [(1, -1, 0.4e-6, -0.11e-6, 0.11e-6, SI)],
                       "polarization = full 90\nsymmetry = x\nmodes = 3 excite", 2.2, x0=0),
        "one30": case(2e-6, 64, 1.2e-6, 48, AIR, [(1, -1, 1, -1, -0.125e-6, SIO2), (1, -0.34375e-6, 0.34375e-6, -0.125e-6, 0.125e-6, SI)],
                      "polarization = full 30\nlaunch = mode 0\nmodes = 1", 2.2),
        # 反対称の面 : LP11 に当たる目標が TE01 (TM01) と HE21 に半分ずつ分かれる。混ぜずに neff が最大のものを使う
        **{k: case(2e-6, 40, 4e-6, 40, 1.0, [(13, -0.8e-6, 0.8e-6, -0.8e-6, 0.8e-6, 2.0852)],
                   f"polarization = full\nsymmetry = x {a}\nsymmetry = y {b}\nlaunch = mode 0\nmodes = 2", 1.2, x0=0)
           .replace("ymesh = -2e-06 40 2e-06", "ymesh = 0 40 2e-6") for k, a, b in (("te01", "sym", "anti"), ("tm01", "anti", "sym"))},
        # 幅の広い Si : y 偏波の基本モードは上から 36 番目
        "wide90": case(14e-6, 80, 0.9e-6, 30, SIO2, [(1, -6.5e-6, 6.5e-6, -0.11e-6, 0.11e-6, SI)], "polarization = full 90\nlaunch = mode 0", 2.0),
        "excite_cut": case(1.6e-6, 64, 1.2e-6, 48, SIO2, [(1, -225e-9, 225e-9, -50e-9, 50e-9, SI)],
                           "polarization = full 90\nmodes = 1 excite", 1.6),
        "pml": case(14e-6, 28, 14e-6, 28, 2.0851, [(13, -4.1e-6, 4.1e-6, -4.1e-6, 4.1e-6, 2.1005)], "launch = mode 0\npml = 2e-6", 1.45),
        "cut90": case(1.6e-6, 64, 1.2e-6, 48, SIO2, [(1, -225e-9, 225e-9, -50e-9, 50e-9, SI)],
                      "polarization = full 90\nlaunch = mode 0", 2.2),
        "pair90": pair(24e-6, "polarization = full 90\nmodes = 4 excite"), "pair45": pair(24e-6, "polarization = full 45\nmodes = 1 excite"),
        "pair": pair(16e-6, "launch = mode 0"), "pair_x": pair(16e-6, "polarization = x\nlaunch = mode 0"),
        "slab": case(3e-6, 60, 1e-6, 10, SIO2, [(1, -0.25e-6, 0.25e-6, -1, 1, 12.0)], "launch = mode 0", 2.5),
        "few": case(24e-6, 48, 24e-6, 48, SIO2, [(13, -4e-6, 4e-6, -4e-6, 4e-6, 2.1025)], "launch = mode 0 9", 1.446),
    }
    # モードの neff が近接した多数のコア : 環状の 8 本と 5 x 5 の列
    ring8 = [(round(22.7e-6 * math.cos(k * math.pi / 4), 9), round(22.7e-6 * math.sin(k * math.pi / 4), 9)) for k in range(8)]
    jobs["ring8"] = case(58e-6, 58, 58e-6, 58, SIO2, [(13, x - 2.2e-6, x + 2.2e-6, y - 2.2e-6, y + 2.2e-6, 2.105136) for x, y in ring8],
                         "polarization = full\nmodes = 1", 1.445, 2, 1e-6)
    grid = (-13.75e-6, -6.75e-6, 0.25e-6, 7.25e-6, 14.25e-6)
    jobs["array25"] = case(37e-6, 74, 37e-6, 74, SIO2,
                           [(1, x - 1.75e-6, x + 0.75e-6, y - 1.75e-6, y + 0.75e-6, 2.285136 + 0.0013 * ((5 * j + i) % 3))
                            for j, y in enumerate(grid) for i, x in enumerate(grid)], "modes = 3", 1.446, 2, 1e-6)
    # ごく小さい格子 : 初めの数回で全ての本数が収束する
    jobs["small"] = case(0.54e-6, 8, 0.6e-6, 9, SIO2, [(1, -0.14e-6, 0.14e-6, -0.14e-6, 0.14e-6, SI)], "modes = 1", 2.0)
    # 空気中の Si の円柱 : 階段状の角に、neff が Si の屈折率を超える見かけの状態が現れる
    jobs["rod"] = case(1e-6, 50, 1e-6, 50, AIR, [(13, -0.25e-6, 0.25e-6, -0.25e-6, 0.25e-6, SI)], "polarization = full\nmodes = 1", 2.6)
    # 45 度・30 度に傾いた細線 (2 つの三角形)。導波する偏波は 1 つだけ
    for k, L, ang, w, h, a in (("tilt45", 4.8e-6, 45, 1e-6, 0.15e-6, 45), ("tilt30", 4e-6, 30, 0.9e-6, 0.15e-6, 0)):
        c, s = math.cos(math.radians(ang)), math.sin(math.radians(ang))
        p = [(x * w / 2 * c - y * h / 2 * s, x * w / 2 * s + y * h / 2 * c) for x, y in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
        geo = "".join(f"geometry = 3 33 -1 1 {p[i][0]} {p[j][0]} {p[l][0]} {p[i][1]} {p[j][1]} {p[l][1]}\n" for i, j, l in ((0, 1, 2), (0, 2, 3)))
        for ex, e in (("", "launch = mode 0\nmodes = 1\n"), ("_exc", "modes = 1 excite\n")):
            jobs[k + ex] = case(L, 80, L, 80, 2.085, [], f"material = 1 4 0 1 0\n{geo}{e}polarization = full {a}", 1.5)
    # 基板付きの Si 細線 : y 偏波のモードが高次モードと混成する。混ぜるとうなりが出る
    jobs["hybrid90"] = case(2e-6, 80, 1.4e-6, 56, 2.6, [(1, -1, 1, -1, -0.1e-6, SIO2), (1, -0.325e-6, 0.325e-6, -0.1e-6, 0.1e-6, SI)],
                            "polarization = full 90\nlaunch = mode 0\nmodes = 3", 1.8)
    # 38, 42, 60 : 以前のモードソルバでは y 偏波になっていた格子
    for n in (38, 42, 48, 60):
        jobs[f"circle{n}"] = smf(n, 9e-6, 9e-6, 13, SIO2, 2.1025, "polarization = full\nmodes = 1 excite")
    for a in (0, 30, 90):
        jobs[f"tiny{a}"] = smf(48, 16e-6, 18e-6, 1, 2.08715809, 2.090916, f"polarization = full {a}\nmodes = 2 excite")
        jobs[f"off{a}"] = case(48e-6, 48, 48e-6, 48, SIO2, off, f"polarization = full {a}\nlaunch = mode 0", 1.446, 2, 1e-6)
        jobs[f"offe{a}"] = case(48e-6, 48, 48e-6, 48, SIO2, off, f"polarization = full {a}\nmodes = 1 excite", 1.446, 2, 1e-6)
    with ThreadPoolExecutor(2) as ex:
        res = dict(zip(jobs, ex.map(lambda k: run(k, jobs[k]), jobs)))
    for k, r in res.items():
        if r["rc"]:
            check(f"{k} : 正常終了", False, f"rc = {r['rc']}")
            r.update(E=np.full((2, 2), np.nan), n=np.full((2, 2), np.nan), eta=[np.nan], ey=np.nan, ang=np.nan)

    # 1. 本数・順番・値
    for k, name, thr in (("offset", "中心のずれた円形コア", SIO2), ("ellipse", "わずかに楕円のコア", SIO2)):
        want = exact(res[k]["n"].astype(float) ** 2, 1e-7, 1e-7, thr)[:8]
        got = np.array(res[k]["neff"])
        ok = len(got) == len(want)
        check(f"{name} : 本数・順番・neff", ok and abs(got - want).max() < 2e-6,
              f"{len(got)} 本 (厳密 {len(want)} 本)" + (f"、差 {abs(got - want).max():.1e}" if ok else ""))
    n2 = np.where(res["metal"]["n"] < 0.5, -100.0, res["metal"]["n"].astype(float) ** 2)
    want = exact(n2, 1e-7, 1e-7, 1.0)[:3]
    got = np.array(res["metal"]["neff"])
    check("金属の基板 : neff", len(got) == len(want) and abs(got - want).max() < 2e-5, f"{got} (厳密 {want.round(6)})")

    want = exact(res["nine"]["n"].astype(float) ** 2, 0.7e-6, 0.7e-6, SIO2)[:4]
    got = np.array(res["nine"]["neff"])
    check("3 x 3 のコア : neff", len(got) == 4 and abs(got - want).max() < 2e-6, f"{got} (厳密 {want.round(6)})")
    # 期待値は、同じ差分式を疎行列に組んで直接解いた固有値
    for k, name, want in (("ring", "リング形のコア (完全ベクトル)", [1.454880, 1.454880]), ("spp", "金属の表面波", [1.49950, 1.49048, 1.47537])):
        got = np.array(res[k]["neff"])
        check(f"{name} : neff", len(got) == len(want) and abs(got - want).max() < 1e-5, f"{got}")
    r = res["spp90"]
    check("金属の表面波の励振", r["ey"] > 0.9 and abs(r["eta"][0] - 1) < 1e-3, f"Ey {r['ey']:.4f}、重なり {r['eta'][0]:.5f}")
    check("リング形のコアの excite : x 偏波の基本モード", res["ring"]["ey"] < 1e-3 and abs(res["ring"]["eta"][0] - 1) < 1e-3, f"Ey {res['ring']['ey']:.1e}")

    # 2. 細線の偏波
    for k, name, lo, hi, m in (("si0", "Si 細線 x 偏波", 0, 0.1, 0), ("si90", "Si 細線 y 偏波", 0.9, 1, 1),
                               ("tall0", "縦長の Si 細線 x 偏波", 0, 0.1, 1)):
        r = res[k]
        check(f"{name} : Ey の電力比とモード {m + 1}", lo <= r["ey"] <= hi and abs(r["eta"][m] - 1) < 1e-3,
              f"Ey {r['ey']:.4f}、重なり {r['eta'][m]:.5f}")
    r = res["si45"]
    check("Si 細線 45 度 : 2 偏波のモードを等分に励振", len(r["eta"]) == 2 and max(abs(np.array(r["eta"]) - 0.5)) < 0.01, f"{r['eta']}")

    # 3. 偏波角
    for n in (38, 42, 48, 60):
        r = res[f"circle{n}"]
        check(f"円形コア {n} x {n} セル、角度 0 : x 偏波", r["ey"] < 1e-4 and abs(r["eta"][0] - 1) < 1e-3, f"Ey {r['ey']:.1e}")
    # tiny : neff の差が約 1e-7 で、1 本目が y 偏波。off : 2 本のモードの偏波の軸が x, y から約 26 度傾いている
    for k, name in (("tiny", "わずかに縦長のコア (excite)"), ("off", "中心が格子からずれた円形コア"), ("offe", "同 (excite)")):
        got = [res[f"{k}{a}"]["ang"] for a in (0, 30, 90)]
        err = max(abs((g - a + 90) % 180 - 90) for g, a in zip(got, (0, 30, 90)))
        check(f"{name}、角度 0 / 30 / 90", err < 0.1 and not any("warning" in res[f"{k}{a}"]["out"] for a in (0, 30, 90)),
              f"誤差 {err:.3f} 度")
    r = res["tall_excite"]
    check("縦長の Si 細線の excite、角度 0 : x 偏波", r["ey"] < 0.1 and "warning" not in r["out"], f"Ey {r['ey']:.4f}")
    r = res["half90"]
    check("Si 細線の半領域の excite、角度 90 : y 偏波", r["ey"] > 0.9 and "warning" not in r["out"], f"Ey {r['ey']:.4f}")
    for a in (45, 90):
        r = res[f"pair{a}"]
        check(f"離れた 2 コアの excite、角度 {a}", abs(r["ang"] - a) < 0.1, f"{r['ang']:.3f} 度")
    r = res["one30"]
    check("x 偏波だけが導波する細線、角度 30 : 警告", r["ey"] < 0.1 and "no y-polarized fundamental mode is guided" in r["out"]
          and "Only the x-polarized one is launched" in r["out"], f"Ey {r['ey']:.4f}")
    out = res["cut90"]["out"]
    check("y 偏波がカットオフの細線、角度 90 : 未収束と区別した警告",
          "no y-polarized fundamental mode is guided" in out and "did not converge" not in out)

    # 4. 基板
    check("基板付きの細線 : 1 本", len(res["strip1"]["neff"]) == 1 and res["strip1"]["neff"][0] > math.sqrt(SIO2), f"{res['strip1']['neff']}")
    check("カットオフ以下の細線 : 0 本で警告", not res["strip0"]["neff"] and "Falling back to Gaussian" in res["strip0"]["out"])

    # 5. 複素の固有値
    # 下の 3 本の期待値は、同じ差分式を疎行列に組んで直接解いた固有値。複素の組の実部は 1.610710
    got = res["complex"]["neff"]
    ok = len(got) == 15 and max(abs(np.array(got[-3:]) - (1.525220, 1.167273, 1.022893))) < 2e-6
    check("複素の固有値の下のモード", ok and "complex eigenvalues" in res["complex"]["out"], f"{len(got)} 本、下の 3 本 {got[-3:]}")

    # 6. LP11 : x 方向に並ぶ 2 つの山 (x について奇、y について偶)
    E = res["lp11"]["E"]
    p = (abs(E) ** 2).sum()
    odd, even = (abs(E - E[:, ::-1]) ** 2).sum() / (4 * p), (abs(E + E[::-1]) ** 2).sum() / (4 * p)
    check("LP11 の向き", odd > 0.999 and even > 0.999, f"x 奇 {odd:.6f}、y 偶 {even:.6f}")
    # 7. 偶奇のモードの neff の差が小さい (2e-6) 2 コアの基本モード
    for k, name in (("pair", "スカラー"), ("pair_x", "半ベクトル")):
        p = (abs(res[k]["E"]) ** 2).sum(0)
        r = p[: len(p) // 2].sum() / p[len(p) // 2:].sum()
        check(f"離れた 2 コアの基本モード ({name}) : 左右の電力比", abs(r - 1) < 1e-3, f"{r:.5f}")

    check("領域の端に届くモードの警告", "the launched mode reaches the edge" in res["slab"]["out"])
    check("pml に届くモードの警告", "the launched mode reaches the pml" in res["pml"]["out"])
    for k, name in (("te01", "TE01"), ("tm01", "TM01")):
        eta = res[k]["eta"]
        check(f"反対称の面 : {name} だけを励振", eta[0] > 0.999 and eta[1] < 1e-3, f"重なり {eta[0]:.6f}, {eta[1]:.6f}")
    # 期待値は、同じ差分式を疎行列に組んで直接解いた固有値
    r = res["wide90"]
    m = re.search(r"full-vector fundamental mode, neff = (\S+)", r["out"])
    ne = float(m.group(1).rstrip(",")) if m else 0
    check("幅の広い Si、角度 90 : y 偏波の基本モード", r["ey"] > 0.99 and abs(ne - 2.228091) < 2e-6 and "warning" not in r["out"], f"Ey {r['ey']:.4f}、neff {ne}")
    check("y 偏波がカットオフの excite : モード 1 を使うと警告", "Mode 1 is launched instead" in res["excite_cut"]["out"])
    # 期待値は、同じ差分式を疎行列に組んで直接解いた固有値
    for k, name, want in (("ring8", "環状の 8 コア", 1.445062), ("array25", "5 x 5 のコアの列", 0), ("rod", "空気中の Si の円柱", 2.742210), ("small", "8 x 9 セル", 0)):
        got = res[k]["neff"]
        if not want:
            d = 0.5e-6 if k == "array25" else None
            want = exact(res[k]["n"].astype(float) ** 2, d or 0.54e-6 / 8, d or 0.6e-6 / 9, SIO2)[0]
        check(f"{name} : neff", got and abs(got[0] - want) < 2e-6, f"{got[:1]} (直接解いた値 {want:.6f})")
    check("空気中の Si の円柱 : 見かけの状態の数を表示", "spurious state(s)" in res["rod"]["out"])
    for ex in ("", "_exc"):
        r = res["tilt45" + ex]
        check(f"45 度に傾いた細線、角度 45 {ex}", abs(r["ang"] - 45) < 1 and "warning" not in r["out"], f"{r['ang']:.2f} 度")
        r = res["tilt30" + ex]
        m = re.search(r"The launched mode is polarized at (\S+) \[deg\]", r["out"])
        check(f"30 度に傾いた細線、角度 0 {ex} : 実際の角度を警告", m and abs(float(m.group(1)) - r["ang"]) < 0.2 and abs(r["ang"] - 30) < 2,
              f"{r['ang']:.2f} 度")
    r = res["hybrid90"]
    check("高次モードと混成した細線、角度 90 : 1 つのモードだけを励振", "beat length" not in r["out"] and "fundamental mode, neff" in r["out"] and r["ey"] > 0.5,
          f"Ey {r['ey']:.4f}")
    check("見つからないモードの番号を表示", re.search(r"launch = mode 9: mode not found \(1 guided", res["few"]["out"]))

    print(f"{'FAILED' if not all(results) else 'PASSED'} : {results.count(False)} failure(s)")
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main())
