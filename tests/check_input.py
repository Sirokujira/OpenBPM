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
    ("error", None, "launch = mode abc"),
    ("error", None, "launch = mode 0:x"),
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
        out = r.stdout.decode("utf-8", "replace")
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

    # コマンドライン : 値の誤り・抜けと長すぎる名前は、計算せずにエラーで終わる (異常終了しない)
    with open(os.path.join(work, "in.ofd"), "w", encoding="utf-8") as f:
        f.write(BASE)
    deep = os.path.join("p" * 100, *["d" * 100] * 11)      # 1200 文字の階層 (Windows では作れない)
    cli = [(1, ["-n"]), (1, ["in.ofd", "-n"]), (1, ["-n", "abc", "in.ofd"]), (1, ["-n", "2x", "in.ofd"]),
           (1, ["in.ofd", "-out"]), (1, ["x" * 9000]), (1, ["-out", "x" * 9000, "in.ofd"]),
           (1, ["none.ofd"]), (0, ["-n", "0", "in.ofd"]), (0, ["-n", "2", "in.ofd"])]
    if os.name != "nt":
        os.makedirs(os.path.join(work, deep), exist_ok=True)
        shutil.copy(os.path.join(work, "in.ofd"), os.path.join(work, deep))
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
