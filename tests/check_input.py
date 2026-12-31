#!/usr/bin/env python3
"""
入力の書き間違いを黙って読み違えないことの検証。

小さな入力の 1 行だけを書き換えて obpm を実行し、次のどれになるかを確認する:
  error : 終了コード 1 と "*** invalid" などのメッセージ
  warn  : 正常終了し、警告が画面と obpm.log の両方に出る
  ok    : 正常終了し、基準の入力と出力電力が一致する (余計な警告を出さない)

使い方:
  tests/check_input.py --bin <obpm> [--workdir DIR]
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile

import h5py
import numpy as np

# Windows のコンソール/パイプは cp1252 等になるため UTF-8 に強制する
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

BASE = """OpenBPM 2 2
title = input check
xmesh = -5e-6 20 5e-6
ymesh = -5e-6 20 5e-6
zmesh = 0 4 4e-6
material = 1 2.25 0 1 0
geometry = 2 1 -5e-6 5e-6 -5e-6 5e-6 0 4e-6
feed = Z 0 0 0 1 0 0
beam = 2e-6
frequency2 = 1.93414489e14 1.93414489e14 0
solver = 100 10 1e-3
end
"""

# (期待, 置き換える行のキーワード (None なら追加), 新しい行)
CASES = [
    ("ok", "title", "title ="),
    ("ok", "title", "title = " + "a" * 3000),
    ("ok", "beam", "beam = 2e-6 # waist [m]"),
    ("ok", None, "  # comment"),
    ("ok", None, "# " + "b" * 3000 + " c d"),           # MSVC の BUFSIZ (512) より長い行
    ("ok", None, "# " + "b" * 40000 + " c d"),
    ("error", "title", "title = " + "a" * 40000),
    ("ok", None, "plotiter = 1"),                       # 後処理用のキーワード
    ("ok", "xmesh", "xmesh = 0 1 1\nxmesh = -5e-6 20 5e-6"),
    ("ok", "frequency2", "frequency1 = 0 3e9 3\nfrequency2 = 1.93414489e14 1.93414489e14 0"),
    ("ok", None, "smooth = 4"), ("error", None, "smooth = -1"), ("error", None, "smooth = 65"), ("error", None, "smooth = 2.5"),
    ("ok", None, "polarization = full\nyee = 0"), ("warn", None, "yee = 1"), ("error", None, "yee = 2"), ("error", None, "yee = on"),
    ("warn", None, "wideangel = 2"),
    ("warn", None, "wideangle=2"),
    ("warn", "frequency2", ""),
    ("warn", "frequency2", "frequency2 = 1.55e-6 1.55e-6 0"),   # 波長を書いた
    ("warn", "material", "material = 1 2.25 0 2 0"),
    ("warn", "geometry", "geometry = 1 1 -5e-6 5e-6 -5e-6 5e-6 0 4e-6"),
    ("warn", "feed", "feed = Z 0 0 0 1 0 0\nfeed = Z 1e-6 0 0 1 0 0"),
    ("warn", "feed", "feed = Z 0 0 2e-6 1 0 0"),
    ("warn", "feed", "feed = X 9e-6 -9e-6 0 1 0 0"),            # 領域の外
    ("error", "beam", "beam = 2um"),
    ("error", "beam", "beam = 2e-6 1e-6"),
    ("error", "xmesh", "xmesh = -5e-6 2e1x 5e-6"),
    ("error", "xmesh", "xmesh = -5e-6 1e1 5e-6"),               # 整数の欄 (atoi では 1 になる)
    ("error", "frequency2", "frequency2 = 1.93414489e14"),
    ("error", "frequency2", "frequency2 = 0 0 0"),
    ("error", "material", "material = 3 2.25 0 1 0"),
    ("error", "geometry", "geometry = 2 9 -5e-6 5e-6 -5e-6 5e-6 0 4e-6"),
    ("error", "geometry", "geometry = -1 1 -5e-6 5e-6 -5e-6 5e-6 0 4e-6"),
    ("error", "geometry", "geometry = 258 1 -5e-6 5e-6 -5e-6 5e-6 0 4e-6"),
    ("error", "feed", "feed = Z 0 0 0 0 0 0"),
    ("error", "(?:feed|frequency2)", "planewave = 0 0 1"),      # 周波数の無い平面波
    ("error", "solver", "solver = 100 0 1e-3"),
    ("error", None, "frames = 5 complx"),
    ("error", None, "modes = 1 exite"),
    ("error", None, "modes = -1"),
    ("error", None, "symmetry = x ant"),
    ("error", None, "symmetry = z"),
    ("error", None, "twist = abc"),
    ("error", None, "beamtilt = nan"),
    ("error", None, "polarization = full nan"),
    ("error", None, "polarization = full 1e250"),
    ("ok", None, "polarization = full -90"),
    ("error", None, "launch = mode abc"),
    ("error", None, "launch = mode 0:x"),
    ("error", None, "launch = mode 0:1 0:-1"),                 # 打ち消し合って励振が 0 になる
    ("error", None, "wlsweep = 2"),
    ("error", None, "wlsweep = -1"),
    ("ok", None, "wlsweep = 1"),
    ("ok", None, "polarization = scalar"),
    ("ok", None, "launch = gauss"),
    ("ok", "beam", "beam = 2e-6 0 0"),
    ("warn", "beam", "beam = 2e-6 0 0 5e-6"),                   # 余分な値
    ("warn", None, "taper = 1 0.7"),
    ("warn", None, "wideangle = 0 2"),
    ("warn", None, "polarization = x 45"),
    ("warn", None, "launch = gauss 3"),
    ("warn", None, "powersweep = 1 100 1"),                     # Pmax を計算しない
    ("warn", None, "modes = 1 excite"),                         # 導波モードが無い
    ("warn", None, "material = 1 1 2e6 1 0\ngeometry = 3 1 4e-6 5e-6 -5e-6 5e-6 0 4e-6"),        # 近軸で金属
    ("warn", None, "wideangle = 1\nmaterial = 1 12.1 0 1 0\ngeometry = 3 1 4e-6 5e-6 -5e-6 5e-6 0 4e-6"),   # 高屈折率差
    ("warn", None, "load = Z 0 0 2e-6 R 50"),
    ("warn", None, "load = Z 0 0 2e-6 C 1e-12"),
    ("error", None, "tpa = 9 1"),
    ("warn", None, "symmetry = x\ntwist = 1e3"),              # 鏡像面について対称でない
    ("warn", None, "symmetry = x\nbend = 5e-3"),
    ("ok", None, "symmetry = x\nbend = 5e-3 90"),
    ("warn", None, "symmetry = x\nbeamtilt = 5"),
    ("ok", None, "symmetry = x\nbeamtilt = 0 5"),
    ("warn", None, "beamtilt = 60"),                          # 格子が粗く波面の傾きを表せない
    ("warn", None, "material = 2 1 1.2e16 1e-14 0\ngeometry = 3 1 -5e-6 5e-6 -5e-6 5e-6 0 4e-6"),   # 中心が金属
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--workdir")
    args = ap.parse_args()
    work = args.workdir or tempfile.mkdtemp()
    os.makedirs(work, exist_ok=True)

    def run(text, bom=False):
        with open(os.path.join(work, "in.ofd"), "w", encoding="utf-8-sig" if bom else "utf-8") as f:
            f.write(text)
        log = os.path.join(work, "obpm.log")
        if os.path.exists(log):
            os.remove(log)
        r = subprocess.run([os.path.abspath(args.bin), "-n", "1", "-no-fdtd-out", "in.ofd"],
                           cwd=work, capture_output=True)
        out = (r.stdout + r.stderr).decode("utf-8", "replace")
        lt = ""
        if os.path.exists(log):
            with open(log, encoding="utf-8", errors="replace") as f:
                lt = f.read()
        p = re.search(r"output power = (\S+)", lt)
        if "*** warning" in out and "*** warning" not in lt:
            out += "(ログに警告がない)"
            lt = ""
        kind = ("error" if r.returncode == 1 and "***" in out else
                "crash" if r.returncode or not p else "warn" if "*** warning" in lt else
                "ok" if "***" not in out else "?")
        return kind, p and p[1], next((l for l in out.splitlines() if "***" in l), "")

    ref = run(BASE)
    bad = ref[0] != "ok"
    print(f"[{'FAIL' if bad else ' OK '}] 基準 : {ref}")
    for want, key, line in CASES + [("ok", "BOM", "")]:
        if key is None:
            text = BASE.replace("end\n", line + "\nend\n")
        else:
            text = BASE if key == "BOM" else re.sub(rf"^{key} = .*$", lambda m: line, BASE, flags=re.M)
        kind, power, msg = run(text, key == "BOM")
        ok = (kind == want) and (want != "ok" or power == ref[1])
        bad += not ok
        print(f"[{' OK ' if ok else 'FAIL'}] {want:5s} {line.splitlines()[0][:50] if line else str(key):50s} {msg[:110]}")

    # 屈折率分布の直接入力 : Ny 行 x Nx 列でなければ止める (転置・1 行に全部・4 次元)
    base = re.sub(r"^ymesh = .*$", "ymesh = -5e-6 10 5e-6", BASE, flags=re.M)
    rows = [["1.5"] * 20 for _ in range(10)]

    def csv(lines):
        with open(os.path.join(work, "rip.csv"), "w", encoding="utf-8") as f:
            f.write("".join(",".join(r) + "\n" for r in lines))

    with h5py.File(os.path.join(work, "rip4.h5"), "w") as f:
        f["/rip/n"] = np.full((1, 1, 10, 20), 1.5, dtype=np.float32)
    for want, name, lines in (("ok", "10 行 x 20 列", [["# n"], []] + rows), ("error", "転置", [["1.5"] * 10] * 20),
                              ("error", "1 行に全部", [["1.5"] * 200]), ("error", "4 次元の .h5", None)):
        if lines:
            csv(lines)
        kind, _, msg = run(base.replace("end\n", f"ripfile = {'rip.csv' if lines else 'rip4.h5'}\nend\n"))
        bad += kind != want
        print(f"[{' OK ' if kind == want else 'FAIL'}] {want:5s} ripfile : {name}  {msg[:110]}")

    # 屈折率差の警告は、材料でなく ripfile の値で判定する
    for want, core in (("warn", "3.48"), ("ok", "1.5")):
        csv([["1.5"] * 9 + [core] * 2 + ["1.5"] * 9 for _ in range(10)])
        _, _, msg = run(base.replace("end\n", "wideangle = 1\nripfile = rip.csv\nend\n"))
        ok = ("does not conserve power" in msg) == (want == "warn")
        bad += not ok
        print(f"[{' OK ' if ok else 'FAIL'}] {want:5s} ripfile : 広角、屈折率 1.5 / {core}  {msg[:110]}")

    # ビームの中心 : 省略時は feed に書いた座標そのもの (格子点に丸めない)
    for feed in ("Z 1.3e-7 -2.1e-7", "X 1.3e-7 -2.1e-7", "Y 1.3e-7 -2.1e-7"):
        kind, _, msg = run(re.sub(r"^feed = .*$", f"feed = {feed} 0 1 0 0", BASE, flags=re.M))
        with h5py.File(os.path.join(work, "time_series_data.h5"), "r") as f:
            c = (float(f["/metadata/beam_x0"][()]), float(f["/metadata/beam_y0"][()]))
            g = float(f["/trace/centroid_x"][0]), float(f["/trace/centroid_y"][0])
        err = max(abs(c[0] - 1.3e-7), abs(c[1] + 2.1e-7), abs(g[0] - 1.3e-7), abs(g[1] + 2.1e-7))
        ok = kind == "ok" and err < 2e-9      # 重心は端の切り捨て分だけずれる
        bad += not ok
        print(f"[{' OK ' if ok else 'FAIL'}] feed = {feed} : 中心 ({c[0]:.3e}, {c[1]:.3e})、重心 ({g[0]:.3e}, {g[1]:.3e})")

    # 1 セルしかない軸でのテーパ / ツイスト (屈折率と TPA 係数の補間が配列の外を読まない)
    for axis in "xy":
        text = re.sub(rf"^{axis}mesh = .*$", f"{axis}mesh = -5e-6 1 5e-6", BASE, flags=re.M)
        for line in ("taper = 0.8", "taper = 0.8\ntpa = 2 100", "twist = 10\nwideangle = 1\ntpa = 2 100"):
            kind, power, msg = run(text.replace("end\n", line + "\nend\n"))
            ok = kind == "ok" and power and np.isfinite(float(power))
            bad += not ok
            print(f"[{' OK ' if ok else 'FAIL'}] {axis} が 1 セル : {line.splitlines()}  {power} {msg[:80]}")

    # コマンドライン : 値の誤り・抜けと長すぎる名前は、計算せずにエラーで終わる (異常終了しない)
    with open(os.path.join(work, "in.ofd"), "w", encoding="utf-8") as f:
        f.write(BASE)
    # 1200 文字の階層。パスの上限が短い OS (macOS は 1024 文字) では作れる深さまでにする。Windows では調べない
    limit = os.pathconf(work, "PC_PATH_MAX") if hasattr(os, "pathconf") else 0
    levels = min(11, (limit - len(os.path.abspath(work)) - 101 - len("/time_series_data.h5") - 1) // 101)
    deep = os.path.join("p" * 100, *["d" * 100] * levels)
    cli = [(1, ["-n"]), (1, ["in.ofd", "-n"]), (1, ["-n", "abc", "in.ofd"]), (1, ["-n", "2x", "in.ofd"]),
           (1, ["in.ofd", "-out"]), (1, ["x" * 9000]), (1, ["-out", "x" * 9000, "in.ofd"]),
           (1, ["none.ofd"]), (0, ["-n", "0", "in.ofd"]), (0, ["-n", "2", "in.ofd"])]
    if os.name != "nt":
        os.makedirs(os.path.join(work, deep), exist_ok=True)
        shutil.copy(os.path.join(work, "in.ofd"), os.path.join(work, deep))
        print(f"長いパス : {len(os.path.join(os.path.abspath(work), deep, 'in.ofd'))} 文字 (上限 {limit})")
        cli.append((0, [os.path.join(deep, "in.ofd")]))
    for want, opts in cli:
        r = subprocess.run([os.path.abspath(args.bin), "-no-fdtd-out", *opts], cwd=work, capture_output=True)
        out = r.stdout.decode("utf-8", "replace")
        ok = (r.returncode == want) and (("***" in out) if want else ("normal end" in out))
        bad += not ok
        print(f"[{' OK ' if ok else 'FAIL'}] 終了コード {r.returncode} (期待 {want}) {' '.join(o[:30] for o in opts)}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
