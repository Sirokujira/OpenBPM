#!/usr/bin/env python3
"""
後処理 (obpm_post) の検証。

  1. 電力比 P(end)/P(in) が入射電力 (/metadata/power_in) を基準とし、自由空間で 1、
     吸収媒質で exp(-2*k0*n''*z) になること (第 1 ステップ後の値や中央の 1 行の和は基準にならない)
  2. 伝搬マップ (Ixz, Iyz)・最終断面・/trace のページが揃うこと
  3. 断面図の縦横の縮尺が等しく (計算領域は 2:1 の長方形)、中心対称の入力なら図も中心対称なこと
  4. obpm.out が無くても (-no-fdtd-out) BPM のページが同じ内容で描けること
  5. obpm.out が途中で切れている、別のファイルである、BPM の結果も無い、近傍界の成分名が
     誤っている場合は、終了コード 1 で終わること
  6. 題名に引用符があっても HTML 出力の文字列が壊れないこと
  7. z 方向のセル数が多くても ev.ev2 が巨大にならないこと (描画だけ間引き、CSV は全点)
  8. 発散した計算の結果 (inf / NaN を含む) でも、落ちずに終わること

使い方:
  tests/check_post.py --bin <obpm> --post <obpm_post> [--workdir DIR]
"""
import argparse
import cmath
import json
import math
import os
import re
import shutil
import subprocess
import sys

# Windows のコンソール/パイプは cp1252 等になるため UTF-8 に強制する
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

import h5py

# 一様媒質 (自由空間) の回折。吸収体に届くまでの短い距離なので電力は保存する
TITLE = 'say "hi" \\ </script>'
OFD = f"""OpenBPM 2 2
title = {TITLE}
xmesh = -40e-6 80 40e-6
ymesh = -20e-6 40 20e-6
zmesh = 10e-6 20 50e-6
feed = Z 0 0 0 1 0 0
beam = 3e-6
refindex = 1.0
frequency1 = 1.8e14 2.0e14 2
frequency2 = 1.93414489e14 1.93414489e14 0
plotzin = 1
end
"""
XY = 80e-6 / 40e-6      # 計算領域の横 / 縦

bad = 0


def check(ok, name, info=""):
    global bad
    bad += not ok
    print(f"[{' OK ' if ok else 'FAIL'}] {name}  {info}")


def run(cmd, cwd):
    r = subprocess.run(cmd, cwd=cwd, capture_output=True, timeout=120)
    return r.returncode, (r.stdout + r.stderr).decode("utf-8", "replace")


def pages(path):
    """ev2 ファイルを {題名: ページの行} に分ける。題名は先頭の文字列"""
    out = {}
    with open(path, encoding="utf-8", errors="replace") as f:
        text = f.read()
    for page in re.split(r"(?m)^-1 .*\n", text)[1:]:
        lines = page.splitlines()
        title = next((lines[i + 1] for i, s in enumerate(lines) if s.startswith("-3 ")), "")
        out[title] = lines
    return out


def frame(lines):
    """等高線の枠 (最後に描く長方形 = 4 本の線) の幅と高さ"""
    seg = [[float(v) for v in s.split()[1:]] for s in lines if s.startswith("2 ")][-4:]
    x = [v for s in seg for v in s[0::2]]
    y = [v for s in seg for v in s[1::2]]
    return max(x) - min(x), max(y) - min(y)


def centroid(lines):
    """塗られた図形 (背景 = 最も広い色を除く) の重心と枠の中心の差。枠の幅と高さに対する比"""
    area, color = {}, None
    for s in lines:
        v = s.split()
        if v and v[0] == "-2":
            color = s
        elif v and v[0] in ("3", "4"):
            p = [float(t) for t in v[1:]]
            x, y = p[0::2], p[1::2]
            a = abs(sum(x[i - 1] * y[i] - x[i] * y[i - 1] for i in range(len(x)))) / 2
            t = area.setdefault(color, [0, 0, 0])
            t[0] += a
            t[1] += a * sum(x) / len(x)
            t[2] += a * sum(y) / len(y)
    back = max(area.values(), key=lambda t: t[0])
    a, sx, sy = (sum(t[i] for t in area.values() if t is not back) for i in range(3))
    seg = [[float(v) for v in s.split()[1:]] for s in lines if s.startswith("2 ")][-4:]
    x, y = [v for s in seg for v in s[0::2]], [v for s in seg for v in s[1::2]]
    return ((sx / a - (min(x) + max(x)) / 2) / (max(x) - min(x)),
            (sy / a - (min(y) + max(y)) / 2) / (max(y) - min(y)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--post", required=True)
    ap.add_argument("--workdir", default="/tmp/post_test")
    args = ap.parse_args()
    exe, post = os.path.abspath(args.bin), os.path.abspath(args.post)

    def setup(name, ofd=OFD, src=None, files=()):
        d = os.path.join(args.workdir, name)
        shutil.rmtree(d, ignore_errors=True)
        os.makedirs(d)
        with open(os.path.join(d, "in.ofd"), "w", encoding="utf-8") as f:
            f.write(ofd)
        for fn in files:
            shutil.copy(os.path.join(src, fn), d)
        return d

    # --- 通常の実行
    full = setup("full")
    rc, log = run([exe, "-n", "2", "in.ofd"], full)
    check(rc == 0, "obpm", "" if rc == 0 else log[-300:])
    rc, log = run([post, "-n", "2", "in.ofd"], full)
    check(rc == 0, "obpm_post", "" if rc == 0 else log[-300:])
    with h5py.File(os.path.join(full, "time_series_data.h5"), "r") as f:
        power = f["/trace/power"][:]
        ixz = f["/field/Ixz"][:]
        pin = float(f["/metadata/power_in"][()])

    def shown(text):
        m = re.search(r"P\(end\)/P\(in\) = ([\d.]+)", text)
        return float(m.group(1)) if m else float("nan")

    ratio = shown(log)
    line = ixz[-1].sum() / ixz[0].sum()
    # 表示は小数 4 桁なので、丸めの幅で比較する
    check(abs(ratio - power[-1] / pin) <= 0.5001e-4 and abs(ratio - 1) < 1e-3 and line < 0.9,
          "電力比", f"表示 {ratio}、/trace/power {power[-1] / pin:.6f} (中央の 1 行の和では {line:.3f})")

    pg = pages(os.path.join(full, "ev.ev2"))
    want = ["BPM propagation map |E(x,z)|^2 [dB]", "BPM propagation map |E(y,z)|^2 [dB]",
            "BPM final field |E(x,y)|^2 [dB]"]
    missing = [t for t in want if t not in pg]
    ntrace = sum(1 for p in pg.values() if any(s.startswith("BPM trace") for s in p))
    check(not missing and ntrace == 4, "ページ", f"{len(pg)} 枚、不足 {missing}、/trace {ntrace} 枚")
    if not missing:
        w, h = frame(pg[want[2]])
        check(abs(w / h - XY) < 1e-3 * XY, "断面図の縦横比", f"{w / h:.4f} (計算領域 {XY})")
        # 粗い格子 (80 x 40 セル) なので、半セルのずれは横 1/160、縦 1/80 になる
        cx, cy = centroid(pg[want[2]])
        check(abs(cx) < 1e-3 and abs(cy) < 1e-3, "断面図の中心", f"重心と枠の中心の差 {cx:.1e}, {cy:.1e} (枠に対する比)")
        z = [s for s in pg[want[1]] if s.startswith("z[m]")]
        check(z == ["z[m] : 1.000e-05 - 5.000e-05"], "伝搬マップの z の範囲", str(z))

    # --- 吸収媒質 : 粗い 5 ステップでも、入射電力に対する比は解析解と一致する
    sigma, w = 300.0, 2 * math.pi * 1.93414489e14
    n = cmath.sqrt(2.25 - 1j * sigma / (w * 8.8541878128e-12))
    theory = math.exp(2 * w / 2.99792458e8 * n.imag * 10e-6)
    d = setup("lossy", OFD.replace("zmesh = 10e-6 20 50e-6", "zmesh = 10e-6 5 20e-6").replace("refindex = 1.0",
              f"refindex = 1.5\nmaterial = 1 2.25 {sigma} 1 0\ngeometry = 2 1 -1e-3 1e-3 -1e-3 1e-3 0 1e-3"))
    run([exe, "-n", "2", "-no-fdtd-out", "in.ofd"], d)
    rc, log = run([post, "in.ofd"], d)
    check(rc == 0 and abs(shown(log) - theory) < 2e-4, "吸収媒質の電力比", f"表示 {shown(log)}、理論 {theory:.5f}")

    # --- obpm.out なし
    h5 = ["time_series_data.h5"]
    only = setup("no_fdtd_out", src=full, files=h5)
    rc, log = run([post, "-n", "2", "in.ofd"], only)
    p2 = pages(os.path.join(only, "ev.ev2")) if rc == 0 else {}
    bpm = {t: p for t, p in pg.items() if any(s.startswith("BPM ") for s in p)}
    check(rc == 0 and p2 == bpm and len(bpm) == 7, "obpm.out なし", f"終了コード {rc}、BPM のページ {len(p2)} 枚")

    # --- 異常系
    out = os.path.join(full, "obpm.out")
    size = os.path.getsize(out)
    with open(out, "rb") as f:
        data = f.read()
    for name, body in (("途中で切れた", data[:size // 2]), ("末尾が欠けた", data[:-1]),
                       ("ヘッダーだけの", data[:300]), ("空の", b""), ("別の種類の", b"hello\n" * 1000)):
        d = setup("broken", src=full, files=h5)
        with open(os.path.join(d, "obpm.out"), "wb") as f:
            f.write(body)
        rc, log = run([post, "in.ofd"], d)
        check(rc == 1 and "***" in log, f"{name} obpm.out", f"終了コード {rc}")
    rc, log = run([post, "in.ofd"], setup("nothing"))
    check(rc == 1 and "***" in log, "結果のファイルが無い", f"終了コード {rc}")
    rc, log = run([post, "-out", "other.out", "in.ofd"], setup("other", src=full, files=h5))
    check(rc == 1 and "***" in log, "-out のファイルが無い", f"終了コード {rc}")
    for line, ok in (("plotnear1d = Q X 0 0", False), ("plotnear1d = Ew X 0 0", False),
                     ("plotnear2d = Q X 0", False), ("plotnear1d = ex X 0 0", True),
                     ("plotnear2d = Hz X 0", True)):
        d = setup("near", OFD.replace("\nend", f"\n{line}\nend"), full, h5 + ["obpm.out"])
        rc, log = run([post, "in.ofd"], d)
        check(rc == (0 if ok else 1), line, f"終了コード {rc}")

    # --- HTML : 題名は JavaScript の文字列として元に戻ること
    rc, log = run([post, "-html", "in.ofd"], full)
    with open(os.path.join(full, "ev2d.htm"), encoding="utf-8", errors="replace") as f:
        html = f.read()
    s = re.search(r'"(say (?:[^"\\]|\\.)*)"', html)
    got = json.loads('"' + s.group(1).replace("\\x", "\\u00") + '"') if s else None
    check(rc == 0 and got == TITLE and html.count("</script>") == 1, "HTML の題名", repr(got))

    # --- 長い伝搬 : 間引かないと 3000 x 20 セルで 30 MB を超える
    d = setup("long", OFD.replace("xmesh = -40e-6 80", "xmesh = -40e-6 20").replace("ymesh = -20e-6 40", "ymesh = -20e-6 10")
              .replace("zmesh = 10e-6 20", "zmesh = 10e-6 3000"))
    run([exe, "-n", "2", "-no-fdtd-out", "in.ofd"], d)
    rc, log = run([post, "in.ofd"], d)
    mb = os.path.getsize(os.path.join(d, "ev.ev2")) / 1e6 if rc == 0 else float("nan")
    with open(os.path.join(d, "bpm_ixz.csv"), encoding="utf-8") as f:
        nrow = sum(1 for _ in f)
    check(rc == 0 and mb < 10 and nrow == 3000, "長い伝搬", f"ev.ev2 {mb:.1f} MB、CSV {nrow} 行")

    # --- 発散した計算の結果 : 修正前はメモリを使い切って落ちた
    d = setup("diverged", src=full, files=h5)
    with h5py.File(os.path.join(d, "time_series_data.h5"), "r+") as f:
        for k in ("/field/Ixz", "/field/Iyz", "/trace/power"):
            v = f[k][:]
            v[-3:-1] = float("inf")
            v[-1:] = float("nan")
            f[k][...] = v
    rc, log = run([post, "in.ofd"], d)
    mb = os.path.getsize(os.path.join(d, "ev.ev2")) / 1e6 if rc == 0 else float("nan")
    check(rc == 0 and mb < 10 and "inf or nan" in log, "発散した計算の結果", f"終了コード {rc}、ev.ev2 {mb:.1f} MB")

    print(f"{'FAILED' if bad else 'PASSED'} : {bad} failure(s)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
