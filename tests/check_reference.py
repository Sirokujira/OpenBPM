#!/usr/bin/env python3
"""
伝搬の計算を、式の定義から独立に書いた密行列の基準解と比べる。

小さい 3 次元の断面 (約 15 x 15 セル) で無作為に作った入力を obpm で実行し、最後の断面の複素電界 (位相を含む)、
電力の比、屈折率の分布を比べる。基準解は bpm/ のコードを使わず、差分の行列を組み立てて numpy の連立方程式で解く。
解く式は obpm と同じ離散式なので、刻みの誤差は入らず、一致は単精度の丸めまで求められる。
離散式そのものの正しさ (解析解との一致) は他のテストで確かめている。

対象 : polarization (scalar / x / y / full) x wideangle (0 / 1 / 2)、evdamp、yee、symmetry、bend、taper、twist、tpa、
       beamtilt、pml、z 方向の構造の変化、損失、屈折率差 (最大 2.5 / 1.0)

使い方:
  tests/check_reference.py --bin <obpm> [--workdir DIR] [--cases N] [--seed S]
"""
import argparse
import math
import os
import random
import shutil
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor

os.environ["OPENBLAS_NUM_THREADS"] = "1"   # 件ごとに並列に解くので、行列計算は 1 スレッドにする
os.environ["OMP_NUM_THREADS"] = "1"
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

import h5py
import numpy as np

C0, EPS0 = 2.99792458e8, 8.8541878128e-12
PML_W, PML_R = 0.5e-6, 1e-8
BETA = 1500       # [cm/GW] 最初の物体だけに付ける
PIN = 40.0        # [W]
TOL = 1e-5        # 伝搬の配列は単精度 (種を変えた 520 件の最大は 2.0e-6)
FLIP = {0: 0, 1: 2, 2: 1}     # Ey のパリティは Ex の逆 (0 = なし, 1 = 対称, 2 = 反対称)
SIGN = {0: 0, 1: 1, 2: -1}
ENGINES = [("scalar", 0, 0), ("scalar", 1, 0), ("scalar", 2, 0), ("x", 0, 0), ("y", 1, 0), ("x", 2, 0), ("y", 0, 0),
           ("full", 0, 0), ("full", 1, 0), ("full", 2, 0), ("full", 0, 1), ("full", 1, 1), ("full", 2, 1)]


def make_case(seed, index):
    r = random.Random(1000 * seed + index)
    c = dict(index=index, Nx=r.choice([13, 15]), Ny=r.choice([12, 14]), Hx=2e-6, Hy=r.choice([1.6e-6, 2e-6]),
             Z=r.choice([6, 12]), dz=r.choice([0.05e-6, 0.1e-6]), f=r.choice([1.93414489e14, 2.5e14]))
    c["pol"], c["wa"], c["yee"] = ENGINES[index % len(ENGINES)]
    # どの計算経路 (ENGINES) でも各機能を必ず通るように、経路ごとに順に割り当てる
    turn = index // len(ENGINES)
    c["sx"], c["sy"] = r.choice([(1, 0), (2, 0), (0, 1), (0, 2), (1, 1), (2, 2)]) if turn % 2 else (0, 0)
    sym = c["sx"] or c["sy"]
    c["angle"] = r.choice([0.0, 90.0] if sym else [0.0, 90.0, 30.0]) if c["pol"] == "full" else 0.0
    c["evdamp"] = 0.1 if turn % 3 == 2 and c["wa"] != 1 else 0
    c["taper"] = r.choice([1.3, 0.8]) if turn % 4 >= 2 else 1
    c["twist"] = 0.3 / (c["Z"] * c["dz"]) if turn % 4 == 2 else 0      # [rad/m]
    c["bend"] = (40e-6, r.choice([0, 90, 35, 200]), r.choice([0.22, 0.22, 0])) if turn % 4 == 0 else None
    c["tpa"] = int(turn % 4 in (0, 3))
    c["nb"] = r.choice([1.0, 1.45])
    nmax = r.choice([1.6, 2.0, 2.5])
    c["obj"] = []
    for _ in range(r.randint(1, 3)):
        x = sorted(r.uniform(-1.6e-6, 1.6e-6) for _ in range(2))
        y = sorted(r.uniform(-1.3e-6, 1.3e-6) for _ in range(2))
        z = (0, c["Z"]) if (c["twist"] or c["taper"] != 1) else sorted(r.sample(range(c["Z"] + 1), 2))
        c["obj"].append((x[0], x[1] + 0.3e-6, y[0], y[1] + 0.3e-6, z[0] * c["dz"], z[1] * c["dz"],
                         r.uniform(1.3, nmax), r.choice([0, 3000.0, 30000.0]), r.choice([1, 13])))   # 直方体 / 楕円柱
    c["w0"], c["x0"], c["y0"] = r.uniform(0.5e-6, 0.9e-6), r.uniform(-0.4e-6, 0.4e-6), r.uniform(-0.4e-6, 0.4e-6)
    c["tilt"] = r.choice([(0.0, 0.0), (r.uniform(-15, 15), r.uniform(-15, 15))])
    c["n0"] = r.uniform(1.3, 1.8)
    return c


def label(c):
    s = f"{c['index']:3d} {c['pol']} wideangle={c['wa']}"
    for k in ("yee", "evdamp", "tpa"):
        s += f" {k}" if c[k] else ""
    if c["sx"] or c["sy"]:
        s += f" symmetry=({c['sx']},{c['sy']})"
    return s + (" bend" if c["bend"] else "") + (" twist" if c["twist"] else "") + (" taper" if c["taper"] != 1 else "")


def write_ofd(c, path):
    t = ["OpenBPM 2 2", "title = reference",
         f"xmesh = {0 if c['sx'] else -c['Hx']} {c['Nx']} {c['Hx']}", f"ymesh = {0 if c['sy'] else -c['Hy']} {c['Ny']} {c['Hy']}",
         f"zmesh = 0 {c['Z']} {c['Z'] * c['dz']!r}", f"material = 1 {c['nb'] ** 2!r} 0 1 0"]
    t += [f"material = 1 {o[6] ** 2!r} {o[7]} 1 0" for o in c["obj"]]
    t += ["geometry = 2 1 -1 1 -1 1 -1 1"]
    t += [f"geometry = {i + 3} {o[8]} " + " ".join(repr(v) for v in o[:6]) for i, o in enumerate(c["obj"])]
    t += ["feed = Z 0 0 0 1 0 0", f"frequency2 = {c['f']} {c['f']} 0", "solver = 100 10 1e-3", "abc = 0", f"refindex = {c['n0']!r}",
          f"polarization = {c['pol']}" + (f" {c['angle']}" if c["pol"] == "full" else ""), f"wideangle = {c['wa']}",
          f"beam = {c['w0']!r} {c['x0']!r} {c['y0']!r}", f"beamtilt = {c['tilt'][0]!r} {c['tilt'][1]!r}", f"pml = {PML_W} {PML_R}"]
    if c["sx"] or c["sy"]:
        t.append("symmetry = " + ("x" if c["sx"] else "") + ("y" if c["sy"] else "") + (" anti" if max(c["sx"], c["sy"]) == 2 else " sym"))
    if c["bend"]:
        t.append("bend = %r %r %r" % c["bend"])
    if c["tpa"]:
        t += [f"tpa = 3 {BETA}", f"powersweep = {PIN} {PIN} 1"]
    if c["taper"] != 1:
        t.append(f"taper = {c['taper']}")
    if c["twist"]:
        t.append(f"twist = {math.degrees(c['twist'])!r}")
    if c["evdamp"]:
        t.append(f"evdamp = {c['evdamp']}")
    if c["yee"]:
        t.append("yee = 1")
    with open(path, "w") as f:
        f.write("\n".join(t + ["end", ""]))


def run_obpm(c, binary, workdir):
    d = os.path.join(workdir, f"case{c['index']}")
    os.makedirs(d, exist_ok=True)
    write_ofd(c, os.path.join(d, "in.ofd"))
    p = subprocess.run([binary, "-n", "1", "-no-fdtd-out", "in.ofd"], cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if p.returncode:
        raise RuntimeError(p.stdout.decode(errors="replace")[-300:])
    with h5py.File(os.path.join(d, "time_series_data.h5"), "r") as f:
        def get(k):
            return f["field/" + k][()].astype(float).ravel()
        e = get("Efinal_r") + 1j * get("Efinal_i")
        if c["pol"] == "full":
            e = np.r_[e, get("Efinal_y_r") + 1j * get("Efinal_y_i")]
        return e, get("n_out_r") - 1j * get("n_out_i"), float(f["trace/power"][-1] / f["metadata/power_in"][()])


class Reference:
    """離散式の行列。Ex, Ey を続けたベクトル (1 成分のときは E だけ) に掛ける"""

    def __init__(self, c):
        self.c, self.full = c, c["pol"] == "full"
        self.k0 = 2 * math.pi * c["f"] / C0
        self.sx, self.sy = c["sx"], c["sy"]
        if self.full and c["angle"] == 90:   # symmetry の指定は主成分のパリティ
            self.sx, self.sy = FLIP[self.sx], FLIP[self.sy]
        self.xc, self.dx, self.gxm, self.gxp = self.axis(c["Nx"], c["Hx"], self.sx)
        self.yc, self.dy, self.gym, self.gyp = self.axis(c["Ny"], c["Hy"], self.sy)
        self.X, self.Y = np.meshgrid(self.xc, self.yc)
        self.N = c["Nx"] * c["Ny"]
        self.ix, self.iy = np.arange(self.N) % c["Nx"], np.arange(self.N) // c["Nx"]

    def axis(self, n, half, sym):
        """セル中心、セル幅、PML の伸長係数 (s = 1 - iσ、σ は 3 次)"""
        node = np.linspace(0.0 if sym else -half, half, n + 1)
        cent = (node[1:] + node[:-1]) / 2
        smax = -4 * math.log(PML_R) / (2 * self.k0 * self.c["n0"] * PML_W)

        def s(x):
            d = np.clip(x - (half - PML_W), 0, PML_W) + (0 if sym else np.clip(-half + PML_W - x, 0, PML_W))
            return 1 - 1j * smax * (d / PML_W) ** 3
        return cent, node[1] - node[0], 1 / (s(cent) * s(node[:-1])), 1 / (s(cent) * s(node[1:]))

    def shape(self):
        return self.c["Ny"], self.c["Nx"]

    # ---- 構造 ----
    def section(self, z):
        n, beta = np.full(self.shape(), self.c["nb"], complex), np.zeros(self.shape())
        for i, o in enumerate(self.c["obj"]):
            u, v = (self.X - (o[0] + o[1]) / 2) / ((o[1] - o[0]) / 2), (self.Y - (o[2] + o[3]) / 2) / ((o[3] - o[2]) / 2)
            inside = (o[4] <= z <= o[5]) & ((np.maximum(abs(u), abs(v)) <= 1) if o[8] == 1 else (u * u + v * v < 1))
            n[inside] = np.sqrt(o[6] ** 2 - 1j * o[7] / (2 * math.pi * self.c["f"] * EPS0))
            beta[inside] = BETA * 1e-11 if i == 0 else 0
        return n, beta

    def slice(self, step):
        """step 番目の屈折率と TPA の係数。taper / twist は入口の断面を拡大・回転して双線形補間する"""
        c = self.c
        if not c["twist"] and c["taper"] == 1:
            return self.section((step + 0.5) * c["dz"])
        scale, a = 1 / (1 - (1 - c["taper"]) / c["Z"] * step), -c["twist"] * c["dz"] * step
        fx = np.clip((scale * (math.cos(a) * self.X - math.sin(a) * self.Y) - self.xc[0]) / self.dx, 0, c["Nx"] - 1 - 1e-9)
        fy = np.clip((scale * (math.sin(a) * self.X + math.cos(a) * self.Y) - self.yc[0]) / self.dy, 0, c["Ny"] - 1 - 1e-9)
        i, j = fx.astype(int), fy.astype(int)
        tx, ty = fx - i, fy - j
        return [q[j, i] * (1 - tx) * (1 - ty) + q[j, i + 1] * tx * (1 - ty) + q[j + 1, i] * (1 - tx) * ty + q[j + 1, i + 1] * tx * ty
                for q in self.section(c["dz"] / 2)]

    def bent(self, n):
        if not self.c["bend"]:
            return n
        roc, deg, rho = self.c["bend"]
        xb = self.X * math.cos(math.radians(deg)) + self.Y * math.sin(math.radians(deg))
        return n.real * (1 - n.real ** 2 * xb * rho / (2 * roc)) * np.exp(xb / roc) + 1j * n.imag

    # ---- 差分の行列 ----
    def second(self, n2, axis, stern, sym):
        """2 階微分。stern : 偏波の方向 (n^2 E が連続)。領域の外は 0、近軸スカラーだけは傾き 0"""
        ny, nx = self.shape()
        num, stride, h, gm, gp = (nx, 1, self.dx, self.gxm, self.gxp) if axis == 0 else (ny, nx, self.dy, self.gym, self.gyp)
        eps, M = n2.real.ravel(), np.zeros((self.N, self.N), complex)
        for i in range(self.N):
            q = self.ix[i] if axis == 0 else self.iy[i]
            for step, g in ((-1, gm[q]), (1, gp[q])):
                k = i + step * stride
                if 0 <= q + step < num:
                    M[i, k] += g * (2 * eps[k] / (eps[i] + eps[k]) if stern else 1)
                    M[i, i] -= g * (2 * eps[i] / (eps[i] + eps[k]) if stern else 1)
                elif step == -1 and sym:
                    M[i, i] += g * (SIGN[sym] - 1)
                elif not self.neumann:
                    M[i, i] -= g
        return M / h ** 2

    def cross(self, n2):
        """Pxy (Ey -> Ex), Pyx (Ex -> Ey) : 4 隅の点による ∂x[(1/n^2) ∂y(n^2 Ey)] - ∂x∂y Ey"""
        ny, nx = self.shape()
        A, B, e = np.zeros((self.N, self.N)), np.zeros((self.N, self.N)), n2.real
        px, py = SIGN[self.sx], SIGN[self.sy]
        for i in range(self.N):
            for a in (-1, 1):
                for b in (-1, 1):
                    jx, jy, s = self.ix[i] + a, self.iy[i] + b, 1
                    if jx < 0:
                        jx, s = 0, s * px
                    if jy < 0:
                        jy, s = 0, s * py
                    if jx >= nx or jy >= ny:
                        continue
                    flips = (self.ix[i] + a < 0) + (self.iy[i] + b < 0)   # Ey は鏡像ごとに符号が逆
                    A[i, jy * nx + jx] += a * b * s * (-1) ** flips * (e[jy, jx] / e[self.iy[i], jx] - 1)
                    B[i, jy * nx + jx] += a * b * s * (e[jy, jx] / e[jy, self.ix[i]] - 1)
        return A / (4 * self.dx * self.dy), B / (4 * self.dx * self.dy)

    def yee(self, n2):
        """Yee 格子 : D = (1/n^2)[∂x(ex Ex) + ∂y(ey Ey)] をセル中心で作り、面で差分する。ex, ey は両側のセルの調和平均"""
        ny, nx = self.shape()
        v, one, N = n2.ravel(), np.ones(self.N), self.N
        px, py = SIGN[self.sx], -SIGN[self.sy]      # Ex の x 方向、Ey の y 方向のパリティ

        def face(st, q):
            e, k = v.copy(), np.where(q > 0)[0]
            e[k] = 2 * v[k - st] * v[k] / (v[k - st] + v[k])
            return e

        def to_cell(e, st, q, num):
            M, k = np.diag(-e).astype(complex), np.where(q < num - 1)[0]
            M[k, k + st] = e[k + st]
            return M

        def to_face(D, st, q, parity, g1, g2):
            M, k = np.diag(g2).astype(complex), np.where(q > 0)[0]
            M[k, k - st] = -g1[k]
            k = np.where(q == 0)[0]
            M[k, k] -= parity * g2[k]
            return M @ D

        def pinned(M, q, parity, value):     # 鏡像面で偶でない成分は、始端の面で 0
            if parity != 1:
                k = np.where(q == 0)[0]
                M[k] = 0
                M[:, k] = 0
                M[k, k] = value
            return M
        ex, ey = face(1, self.ix), face(nx, self.iy)
        div_x, div_y = np.diag(1 / v) @ to_cell(ex, 1, self.ix, nx), np.diag(1 / v) @ to_cell(ey, nx, self.iy, ny)
        gx1, gx2 = np.r_[self.gxm[0], self.gxp[:-1]][self.ix], self.gxm[self.ix]
        gy1, gy2 = np.r_[self.gym[0], self.gyp[:-1]][self.iy], self.gym[self.iy]
        Pxx = pinned(to_face(div_x, 1, self.ix, -max(px, 0), gx1, gx2) / self.dx ** 2, self.ix, px, -4 / self.dx ** 2)
        Pyy = pinned(to_face(div_y, nx, self.iy, -max(py, 0), gy1, gy2) / self.dy ** 2, self.iy, py, -4 / self.dy ** 2)
        Pxy = to_face(div_y - to_cell(one, nx, self.iy, ny), 1, self.ix, -px, one, one) / (self.dx * self.dy)
        Pyx = to_face(div_x - to_cell(one, 1, self.ix, nx), nx, self.iy, -py, one, one) / (self.dx * self.dy)
        if px != 1:
            Pxy[self.ix == 0] = 0
        if py != 1:
            Pyx[self.iy == 0] = 0
        return Pxx, Pyy, Pxy, Pyx, ex, ey

    # ---- 1 ステップの行列 ----
    def step_matrix(self, n2):
        c, N, k0, n0 = self.c, self.N, self.k0, self.c["n0"]
        eye, V = np.eye(N), np.diag(k0 ** 2 * (n2.ravel() - n0 ** 2))
        if self.neumann:     # 近軸スカラー : Douglas-Gunn の後に屈折率の位相を掛ける
            a, Lx, Ly = 1j * c["dz"] / (4 * k0 * n0), -self.second(n2, 0, 0, self.sx), -self.second(n2, 1, 0, self.sy)
            T = np.linalg.solve((eye - a * Lx) @ (eye - a * Ly), (eye + a * Lx) @ (eye + a * Ly))
            return np.exp(-1j * k0 * c["dz"] * (n2.ravel() - n0 ** 2) / (2 * n0))[:, None] * T
        if self.full:        # (x 方向, y 方向, 屈折率の項)
            blocks = [[self.second(n2, 0, 1, self.sx), self.second(n2, 1, 0, self.sy), V],
                      [self.second(n2, 0, 0, FLIP[self.sx]), self.second(n2, 1, 1, FLIP[self.sy]), V]]
        else:
            blocks = [[self.second(n2, 0, c["pol"] == "x", self.sx), self.second(n2, 1, c["pol"] == "y", self.sy), V]]
        m = N * len(blocks)
        cross = np.zeros((m, m), complex)
        if c["yee"]:
            blocks[0][0], blocks[1][1], cross[:N, N:], cross[N:, :N], ex, ey = self.yee(n2)
            blocks[0][2], blocks[1][2] = (np.diag(k0 ** 2 * (e - n0 ** 2)) for e in (ex, ey))
        elif self.full:
            cross[:N, N:], cross[N:, :N] = self.cross(n2)

        def diag(f):
            M = np.zeros((m, m), complex)
            for t, b in enumerate(blocks):
                M[t * N:(t + 1) * N, t * N:(t + 1) * N] = f(*b)
            return M

        def split(d):        # x と y に分けた積 (屈折率の項は半分ずつ)
            return diag(lambda x, y, v: (eye + d * (x + v / 2)) @ (eye + d * (y + v / 2)))
        q, b, k4 = k0 * n0 * c["dz"], c["evdamp"] / 2, 4 * k0 ** 2 * n0 ** 2
        w = 1 if c["wa"] else 0
        dp, dm = (w + 1j * (q + b)) / k4, (w + 1j * (-q + b)) / k4
        P = diag(lambda x, y, v: x + y + v) + cross
        if c["wa"] == 2:
            return np.linalg.solve(np.eye(m) + dp * P, np.eye(m) + dm * P)
        if c["evdamp"]:
            return np.eye(m) + np.linalg.solve(split(dp) + dp * cross, (dm - dp) * P)
        return np.linalg.solve(split(dp) + dp * cross, split(dm) + dm * cross)

    # ---- 界 ----
    def gauss(self, x, y):
        c, a = self.c, self.k0 * self.c["n0"]
        x, y = (x - c["x0"]).ravel(), (y - c["y0"]).ravel()
        kx, ky = (a * math.sin(math.radians(t)) for t in c["tilt"])
        return np.exp(-(x ** 2 + y ** 2) / c["w0"] ** 2 - 1j * (kx * x + ky * y))

    def next_face(self, u):
        """面の値 -> 隣 (終端側) の面の値。終端の面は 0"""
        u = u.reshape((2,) + self.shape())
        return np.r_[np.pad(u[0], ((0, 0), (0, 1)))[:, 1:].ravel(), np.pad(u[1], ((0, 1), (0, 0)))[1:].ravel()]

    def intensity(self, E):
        i = abs(E) ** 2
        if self.c["yee"]:
            i = (i + self.next_face(i)) / 2
        return i.reshape(-1, self.N).sum(0)

    def run(self):
        c, N = self.c, self.N
        self.neumann = c["pol"] == "scalar" and c["wa"] == 0 and not c["evdamp"]
        ca, sa = math.cos(math.radians(c["angle"])), math.sin(math.radians(c["angle"]))
        E = self.gauss(self.X, self.Y)
        if c["yee"]:
            E = np.r_[ca * self.gauss(self.X - self.dx / 2, self.Y) * ((self.ix > 0) | (self.sx == 1)),
                      sa * self.gauss(self.X, self.Y - self.dy / 2) * ((self.iy > 0) | (self.sy == 2))]
        elif self.full:
            E = np.r_[ca * E, sa * E]
        if c["tpa"]:
            E = E * math.sqrt(PIN / (self.intensity(E).sum() * self.dx * self.dy))
        p0, last = self.intensity(E).sum(), None
        for step in range(c["Z"]):
            n, beta = self.slice(step)
            if n.tobytes() != last:
                last, T = n.tobytes(), self.step_matrix(self.bent(n) ** 2)
            E = T @ E
            if c["tpa"]:     # dI/dz = -βI^2 の厳密解
                q = 0.5 * np.log1p(beta.ravel() * self.intensity(E) * c["dz"])
                if c["yee"]:
                    q = np.r_[(q + np.where(self.ix > 0, np.roll(q, 1), q)) / 2, (q + np.where(self.iy > 0, np.roll(q, c["Nx"]), q)) / 2]
                else:
                    q = np.tile(q, len(E) // N)
                E = E * np.exp(-q)
        power = self.intensity(E).sum() / p0
        return ((E + self.next_face(E)) / 2 if c["yee"] else E), n.ravel(), power


def check(a):
    c, binary, workdir = a
    try:
        e, n, p = run_obpm(c, binary, workdir)
        er, nr, pr = Reference(c).run()
        return label(c), [np.linalg.norm(e - er) / np.linalg.norm(er), abs(p / pr - 1), abs(n - nr).max()], ""
    except Exception as x:   # 1 件の失敗で残りを止めない
        return label(c), None, repr(x)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--workdir", default="reference_test")
    ap.add_argument("--cases", type=int, default=8 * len(ENGINES))
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    shutil.rmtree(a.workdir, ignore_errors=True)
    os.makedirs(a.workdir)
    jobs = [(make_case(a.seed, i), os.path.abspath(a.bin), os.path.abspath(a.workdir)) for i in range(a.cases)]
    ng, worst = 0, np.zeros(3)
    with ProcessPoolExecutor(min(4, os.cpu_count() or 1)) as ex:
        for name, err, msg in ex.map(check, jobs):
            ok = err is not None and all(v < TOL for v in err)    # NaN も不合格
            ng += not ok
            if err is not None:
                worst = np.fmax(worst, err)
            print(f"{'OK' if ok else 'NG'}  {name} : " + ("field %.1e power %.1e index %.1e" % tuple(err) if err is not None else msg))
    print("max : field %.1e power %.1e index %.1e" % tuple(worst))
    print("%d case(s), %d failed" % (len(jobs), ng))
    return 1 if ng else 0


if __name__ == "__main__":
    sys.exit(main())
