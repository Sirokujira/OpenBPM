#!/usr/bin/env python3
"""斜め (x, y 両方) に傾いたビームの重心の傾きを厳密値 tan(20deg)/sqrt(2) と比べる。

使い方: python3 tools/check_diagonal_tilt.py time_series_data.h5
対象  : data/sample/tilt_diagonal.ofd (wideangle = 2)

許容 1.2% : このメッシュ (dx = 0.125um, dz = 0.25um) の差は離散分散と Pade の
打ち切りで -0.7%。ADI 分離 (wideangle = 1) に退行すると -3.6%、近軸なら -6.6% と
なるので検出できる。
"""
import math
import sys

import h5py
import numpy as np

ref = math.tan(math.radians(20)) / math.sqrt(2)
with h5py.File(sys.argv[1] if len(sys.argv) > 1 else "time_series_data.h5", "r") as f:
    z = f["/trace/z"][:]
    for c in ("x", "y"):
        s = np.polyfit(z, f["/trace/centroid_" + c][:], 1)[0]
        err = s / ref - 1
        ok = abs(err) < 0.012
        print("%s: diagonal tilt d<%s>/dz = %.5f vs tan(20deg)/sqrt(2) = %.5f (%+.2f%%, tol 1.2%%)"
              % ("OK" if ok else "FAIL", c, s, ref, 100 * err))
        if not ok:
            sys.exit(1)
