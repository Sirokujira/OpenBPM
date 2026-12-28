#!/usr/bin/env python3
"""スレッド並列の検査。

1. スレッド数を変えても結果が変わらないこと (モード励振 + 伝搬)
2. Linux + GCC (libgomp) : 待ち合わせで CPU を使い続ける時間を抑えて動くこと。
   抑えないと、他のプログラムとコアを取り合ったときに 10 倍以上遅くなる
   (200 x 200 x 400 を 2 本同時に計算すると、単独 0.8 秒が 8 秒を超えた)。
   所要時間は環境で変わるので、設定が効いていることを libgomp の表示で確かめる。
   利用者が環境変数で指定した値は変えないこと。
3. Linux : -n で指定した数のスレッドで動くこと (以前の近軸は -n に依らずコア数 - 1 だった)

使い方: check_threads.py <obpm>
"""
import os
import re
import subprocess
import sys
import tempfile
import time

import h5py
import numpy as np

OFD = """OpenBPM 2 2
title = threads
xmesh = -12e-6 40 12e-6
ymesh = -12e-6 36 12e-6
zmesh = 0 40 40e-6
material = 1 2.085136 0 1 0
material = 1 2.13 0 1 0
geometry = 2 1 -12e-6 12e-6 -12e-6 12e-6 0 40e-6
geometry = 3 13 -4.1e-6 4.1e-6 -4.1e-6 4.1e-6 0 40e-6
feed = Z 1e-6 0 0 1 0 0
beam = 4e-6
refindex = 1.45
modes = 1
{extra}
frequency2 = 1.93414489e14 1.93414489e14 0
end
"""


def run(exe, d, n, extra, env=None):
    path = os.path.join(d, "in put.ofd")   # 空白を含む引数がそのまま渡ること
    with open(path, "w") as f:
        f.write(OFD.format(extra=extra))
    e = {k: v for k, v in os.environ.items() if k not in ("GOMP_SPINCOUNT", "OMP_WAIT_POLICY")}
    e.update(env or {})
    r = subprocess.run([exe, "-n", str(n), "-no-fdtd-out", path], cwd=d, env=e,
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    out = r.stdout.decode("utf-8", "replace")
    if r.returncode != 0 or "normal end" not in out:
        sys.exit(f"NG  -n {n} {extra}: rc = {r.returncode}\n{out[-400:]}")
    if f"thread={n}," not in out:
        sys.exit(f"NG  -n {n}: スレッド数の表示が違う")
    with h5py.File(os.path.join(d, "time_series_data.h5"), "r") as h:
        data = {k: h[k][()] for k in ("field/Efinal_r", "field/Efinal_i", "trace/power", "modes/neff")}
    return data, r.stderr.decode("utf-8", "replace")


def max_threads(exe, d, n):
    """実行中のスレッド数の最大値"""
    p = subprocess.Popen([exe, "-n", str(n), "-no-fdtd-out", "in put.ofd"], cwd=d, stdout=subprocess.DEVNULL)
    most = 0
    while p.poll() is None:
        try:
            most = max(most, len(os.listdir(f"/proc/{p.pid}/task")))
        except OSError:
            break
        time.sleep(0.001)
    p.wait()
    return most


def main():
    exe = os.path.abspath(sys.argv[1])
    ok = True
    with tempfile.TemporaryDirectory() as d:
        # 単精度の伝搬の電力補正だけがスレッド数で最終桁まで動く (float の丸め)
        for name, extra, tol in (("近軸", "", 2e-6), ("広角", "wideangle = 1", 1e-12)):
            a, _ = run(exe, d, 1, extra)
            b, _ = run(exe, d, 3, extra)
            err = max(np.abs(a[k] - b[k]).max() / np.abs(a[k]).max() for k in a)
            ok &= bool(err <= tol)
            print(f"{'OK ' if err <= tol else 'NG '} {name}: -n 1 と -n 3 の差 {err:.1e} (許容 {tol:.0e})")

            for n in (1, 3) if sys.platform.startswith("linux") else ():
                # 1 ms おきの標本なので、CPU が混んでいると短い実行では取りこぼす。足りなければ測り直す
                got = 0
                for _ in range(5):
                    got = max(got, max_threads(exe, d, n))
                    if got >= n:
                        break
                ok &= got == n
                print(f"{'OK ' if got == n else 'NG '} {name}: -n {n} のスレッド数 {got}")

        for env, want in (({}, "2000"), ({"GOMP_SPINCOUNT": "500"}, "500")):
            _, err = run(exe, d, 2, "", dict(env, OMP_DISPLAY_ENV="VERBOSE"))
            got = re.findall(r"GOMP_SPINCOUNT = '(\d+)'", err)
            if not got or not sys.platform.startswith("linux"):
                print("--  待ち方の設定: libgomp ではないので確認しない")
                break
            good = got[-1] == want
            ok &= good
            print(f"{'OK ' if good else 'NG '} 待ち方の設定 {env or '指定なし'}: GOMP_SPINCOUNT = {got[-1]} (期待 {want})")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    sys.exit(main())
