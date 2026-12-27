#!/usr/bin/env python3
"""
分散性材料 (material の type = 2) の検証。

  1. 吸収 : data/sample/dispersive_drude.ofd の波長掃引の透過率を exp(-2 k0 ni L) と比較する
     (n = nr - i ni = sqrt(eps(omega)), eps = einf + ae/(i omega) + be/(ce + i omega))
  2. 屈折 : スラブのコアを、波長 1.55um で eps = 2.25 になる分散性材料で与え、
     基本モードの neff を平板の分散方程式の厳密解 (コア n = 1.5) と比較する。einf (= 2.15) だけを
     使っていると neff は 1.4593 になる

使い方:
  tests/check_dispersive.py --bin <obpm> --ofd <dispersive_drude.ofd> [--workdir DIR]
"""
import argparse
import cmath
import csv
import math
import os
import re
import subprocess
import sys
import tempfile

# Windows のコンソール/パイプは cp1252 等になるため UTF-8 に強制する
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

C0 = 2.99792458e8
OM0 = 2 * math.pi * 1.93414489e14

SLAB = """OpenBPM 2 2
title = slab with a dispersive core
xmesh = -10e-6 240 10e-6
ymesh = -20e-6 40 20e-6
zmesh = 0 2 1e-6
material = 2 2.15 0 {be:.12e} {ce:.12e}
material = 1 2.1025 0 1 0
geometry = 3 1 -10e-6 10e-6 -20e-6 20e-6 0 1e-6
geometry = 2 1 -1.5e-6 1.5e-6 -20e-6 20e-6 0 1e-6
feed = Z 0 0 0 1 0 0
frequency2 = 1.93414489e14 1.93414489e14 0
refindex = 1.489
modes = 1
end
"""


def run(binary, ofd, work):
    os.makedirs(work, exist_ok=True)
    r = subprocess.run([os.path.abspath(binary), "-n", "2", "-no-fdtd-out", os.path.abspath(ofd)],
                       cwd=work, capture_output=True)
    if r.returncode != 0:
        sys.exit(f"solver failed (exit {r.returncode}): {ofd}")


def slab_te0(k0, n1, n2, w):
    lo, hi = n2 + 1e-12, n1 - 1e-12
    for _ in range(200):
        n = (lo + hi) / 2
        p, q = math.sqrt(n1**2 - n**2), math.sqrt(n**2 - n2**2)
        if k0 * w / 2 * p > math.atan2(q, p):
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
    bad = 0

    d = os.path.join(work, "drude")
    run(args.bin, args.ofd, d)
    with open(args.ofd, encoding="utf-8") as f:
        txt = f.read()
    einf, ae, be, ce = map(float, re.search(r"^material = 2 (.*)$", txt, re.M)[1].split())
    length = float(re.search(r"^zmesh = 0 \S+ (\S+)", txt, re.M)[1])
    with open(os.path.join(d, "spectrum.csv"), encoding="utf-8") as f:
        rows = [r for r in csv.reader(f) if r and not r[0].startswith(("#", "lambda"))]
    if len(rows) != 5:
        sys.exit(f"spectrum.csv : {len(rows)} 行 (期待値 5)")
    for r in rows:
        lam, t = float(r[0]), float(r[-1])
        om = 2 * math.pi * C0 / lam
        n = cmath.sqrt(einf + ae / (1j * om) + be / (ce + 1j * om))
        ref = math.exp(2 * om / C0 * n.imag * length)
        # 許容値 : 端部吸収体に掛かるビームの裾の損失 (w0 = 6um, 半幅 20um で 1e-3 未満)
        ok = abs(t / ref - 1) < 3e-3
        bad += not ok
        print(f"[{' OK ' if ok else 'FAIL'}] lambda = {lam*1e6:.3f}um : T = {t:.5f} (解析解 {ref:.5f})")

    # be*ce/(ce^2 + om^2) = 0.1, 損失 be*om/(ce^2 + om^2) は ce >> om で小さい
    ce = 1e3 * OM0
    be = 0.1 * (ce**2 + OM0**2) / ce
    ofd = os.path.join(work, "slab.ofd")
    with open(ofd, "w", encoding="utf-8") as f:
        f.write(SLAB.format(be=be, ce=ce))
    run(args.bin, ofd, os.path.join(work, "slab"))
    with open(os.path.join(work, "slab", "obpm.log"), encoding="utf-8", errors="replace") as f:
        neff = float(re.search(r"mode 1 : neff = (\S+)", f.read())[1])
    k0 = OM0 / C0
    ref = math.sqrt(slab_te0(k0, 1.5, 1.45, 3e-6)**2 - (math.pi / 40e-6 / k0)**2)
    ok = abs(neff - ref) < 1e-4      # dx = 83nm の離散化誤差 (実測 1.7e-5)
    bad += not ok
    print(f"[{' OK ' if ok else 'FAIL'}] slab : neff = {neff:.6f} (解析解 {ref:.6f})")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
