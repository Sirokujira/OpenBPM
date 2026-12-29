#!/usr/bin/env python3
"""
完全ベクトルのモード励振 (modes = 1 excite) で偏波角が効くことの検証。

円形コアの基本モードは 2 偏波が縮退するので、偏波角 t で励振すると次が厳密に成り立つ
(data/sample/vector_modes.ofd の modes / polarization だけを書き換えて実行する):

  1. 中心の電界の向きが偏波角になる : Ey/Ex = tan(t)
  2. 対角線 y = x の鏡映で 30 度と 60 度の界が入れ替わる : Ex(30) = Ey(60)^T, Ey(30) = Ex(60)^T
  3. /modes は指定した 1 本だけを出力する
また、縮退の無い楕円コアの 90 度では、neff が最大のモード (x 偏波) ではなく y 偏波の基本モードを使う。

使い方:
  tests/check_excite_angle.py --bin <obpm> --ofd <vector_modes.ofd> [--workdir DIR]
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--ofd", required=True)
    ap.add_argument("--workdir")
    args = ap.parse_args()
    work = args.workdir or tempfile.mkdtemp()
    with open(args.ofd, encoding="utf-8") as f:
        base = f.read()

    def edit(txt, pat, rep):
        txt, n = re.subn(pat, rep, txt, flags=re.M)
        if n != 1:
            sys.exit(f"{args.ofd}: '{pat}' が {n} 行あります")
        return txt

    def run(name, angle, ellipse=False):
        d = os.path.join(work, name)
        os.makedirs(d, exist_ok=True)
        t = edit(base, r"^modes = .*$", "modes = 1 excite")
        t = edit(t, r"^polarization = .*$", f"polarization = full {angle}")
        t = edit(t, r"^zmesh = .*$", "zmesh = 0 5 0.5e-6")
        if ellipse:
            t = edit(t, r"^(geometry = 3 13 \S+ \S+) \S+ \S+", r"\1 -0.6e-6 0.6e-6")
        with open(os.path.join(d, "in.ofd"), "w", encoding="utf-8") as f:
            f.write(t)
        r = subprocess.run([os.path.abspath(args.bin), "-n", "2", "-no-fdtd-out", "in.ofd"],
                           cwd=d, capture_output=True)
        if r.returncode != 0:
            sys.exit(f"solver failed (exit {r.returncode}): {name}")
        with open(os.path.join(d, "obpm.log"), encoding="utf-8", errors="replace") as f:
            log = f.read()
        with h5py.File(os.path.join(d, "time_series_data.h5"), "r") as f:
            e = [f[f"/field/{k}_r"][()] + 1j * f[f"/field/{k}_i"][()] for k in ("Efinal", "Efinal_y")]
            nm = f["/modes/neff"].size
        return e[0], e[1], nm, "*** warning" in log

    bad = 0

    def check(name, ok, text):
        nonlocal bad
        bad += not ok
        print(f"[{' OK ' if ok else 'FAIL'}] {name}: {text}")

    out = {}
    for a in (30, 60, 90):
        ex, ey, nm, warned = out[a] = run(f"a{a}", a)
        # 電界の向き : 中心 4 点の平均 (HE11 の交差成分 sin(2 phi) は中心で 0)
        c = [e[e.shape[0] // 2 - 1:e.shape[0] // 2 + 1, e.shape[1] // 2 - 1:e.shape[1] // 2 + 1].mean()
             for e in (ex, ey)]
        k = np.vdot(c, c).real
        ang = math.degrees(math.atan2(abs(c[1]), abs(c[0])))
        # 許容値 : モードの収束判定 1e-9 と float の保存の丸めだけが差になる
        check(f"full {a}", abs(ang - a) < 0.01 and k > 0 and not warned and nm == 1,
              f"中心の向き {ang:.4f} 度, モード {nm} 本, 警告 {'あり' if warned else 'なし'}")
    (x30, y30), (x60, y60) = out[30][:2], out[60][:2]
    d = max(abs(abs(x30) - abs(y60.T)).max(), abs(abs(y30) - abs(x60.T)).max()) / abs(x30).max()
    check("30 / 60 度の鏡映", d < 1e-4, f"最大差 {d:.1e}")
    ex, ey, _, warned = run("ellipse", 90, ellipse=True)
    r = (abs(ey) ** 2).sum() / (abs(ex) ** 2 + abs(ey) ** 2).sum()
    check("楕円コア 90", r > 0.95 and not warned, f"Ey の電力比 {r:.4f}, 警告 {'あり' if warned else 'なし'}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
