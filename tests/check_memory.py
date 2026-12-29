#!/usr/bin/env python3
"""BPM の使用メモリの検査。

BPM は断面を 1 枚ずつ進めるので、必要なメモリは断面の大きさと記録量で決まり、
z の段数 x 断面 x 波長数には比例しない。以前は FDTD 用の 3 次元配列 (電磁界・材料 ID・
near3d) まで確保していて、200 x 200 x 1600 で 6 GB、波長掃引ではその波長数倍を使っていた。

使い方: check_memory.py <obpm>
  メモリの測定は Linux / macOS だけ (Windows は正常終了だけを確認する)
"""
import os
import subprocess
import sys
import tempfile

LIMIT_MB = 200   # 修正後は約 15 MB。3 次元配列を 1 組でも確保すると超える (下の例で 720 MB 以上)

NX, NZ = 40, 5000
OFD = f"""OpenBPM 2 2
title = memory
xmesh = -15e-6 {NX} 15e-6
ymesh = -15e-6 {NX} 15e-6
zmesh = 0 {NZ} 1000e-6
material = 1 2.085136 0 1 0
geometry = 2 1 -15e-6 15e-6 -15e-6 15e-6 0 1000e-6
feed = Z 0 0 0 1 0 0
beam = 5e-6
refindex = 1.444
frequency2 = 1.93414489e14 1.93414489e14 0
{{extra}}
end
"""


def run(exe, name, extra):
    with tempfile.TemporaryDirectory() as d:
        with open(os.path.join(d, "m.ofd"), "w") as f:
            f.write(OFD.format(extra=extra))
        r = subprocess.run([exe, "-n", "2", "-no-fdtd-out", "m.ofd"], cwd=d,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        text = r.stdout.decode("utf-8", "replace")
    if r.returncode != 0 or "normal end" not in text:
        print(f"NG  {name}: rc = {r.returncode}\n{text[-500:]}")
        return False
    try:
        import resource
    except ImportError:   # Windows
        print(f"OK  {name}: 正常終了 (メモリは測定しない)")
        return True
    # 子プロセスの最大常駐量 (これまでの最大)。Linux は KB、macOS は byte
    peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    mb = peak / (1024 * 1024 if sys.platform == "darwin" else 1024)
    ok = mb < LIMIT_MB
    print(f"{'OK ' if ok else 'NG '} {name}: 最大 {mb:.0f} MB (上限 {LIMIT_MB} MB)")
    return ok


def main():
    exe = os.path.abspath(sys.argv[1])
    ok = run(exe, f"{NX} x {NX} x {NZ}", "")
    ok = run(exe, "同じ格子の拡張パス (半ベクトル)", "polarization = x") and ok
    return 0 if ok else 1


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    sys.exit(main())
