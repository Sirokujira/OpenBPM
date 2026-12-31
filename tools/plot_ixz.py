#!/usr/bin/env python3
"""OpenBPM の出力 (time_series_data.h5) を可視化する後処理スクリプト。

生成物 (入力 HDF5 と同じディレクトリに出力):
  - <prefix>_ixz.png    : 伝搬マップ |E(x, y=Ny/2, z)|^2 (/field/Ixz)
  - <prefix>_iyz.png    : 伝搬マップ |E(x=Nx/2, y, z)|^2 (/field/Iyz)
  - <prefix>_final.png  : 最終電界 |E(x,y)|^2 と屈折率分布 (/field/Efinal_*, n_out_r)
  - <prefix>_trace.png  : z ごとのスカラー推移 (/trace : パワー・ピーク強度・重心・幅)
  - <prefix>_modal_power.png: 各導波モードが運ぶ電力の z 推移 (/trace/modal_power)
  - <prefix>_overlap.png: 各導波モードへのパワー占有率の z 推移 (/trace/overlap。
                          `modes = <nModes>` 指定時のみ)
  - <prefix>_modes.png  : 導波モード形状と neff (/modes がある場合のみ。
                          ソルバ入力で `modes = <nModes>` を指定して解析する)
  - <prefix>_prop.gif   : |E(x,y)|^2 の伝搬アニメーション (/field/frames がある場合のみ。
                          ソルバ入力で `frames = <interval>` を指定して記録する)
  - <prefix>_phase.gif  : 位相 arg(E) の伝搬アニメーション (/field/frames_r/_i がある
                          場合のみ。`frames = <interval> complex` で記録する)

使い方:
  python3 tools/plot_ixz.py time_series_data.h5 [--prefix out] [--db] [--fps 15]

依存: h5py, numpy, matplotlib (GIF 出力は matplotlib.animation の PillowWriter)
"""
import argparse
import os
import sys

import h5py
import numpy as np

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:
    print("error: matplotlib が必要です (pip install matplotlib)", file=sys.stderr)
    sys.exit(1)


def read_scalar(f, name, default=None):
    if name in f:
        return float(np.asarray(f[name]).reshape(-1)[0])
    return default


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("h5file", help="time_series_data.h5")
    ap.add_argument("--prefix", default=None, help="出力ファイル名の接頭辞 (既定: 入力名)")
    ap.add_argument("--db", action="store_true", help="強度を dB スケールで表示")
    ap.add_argument("--fps", type=int, default=15, help="GIF のフレームレート")
    args = ap.parse_args()

    prefix = args.prefix or os.path.splitext(args.h5file)[0]

    with h5py.File(args.h5file, "r") as f:
        ixz = f["/field/Ixz"][:] if "/field/Ixz" in f else None
        iyz = f["/field/Iyz"][:] if "/field/Iyz" in f else None
        er = f["/field/Efinal_r"][:]
        ei = f["/field/Efinal_i"][:]
        # 完全ベクトル (polarization = full) のときだけ存在する Ey 成分
        ey2 = None
        if "/field/Efinal_y_r" in f and "/field/Efinal_y_i" in f:
            ey2 = f["/field/Efinal_y_r"][:] ** 2 + f["/field/Efinal_y_i"][:] ** 2
        n_out = f["/field/n_out_r"][:] if "/field/n_out_r" in f else None
        frames = f["/field/frames"][:] if "/field/frames" in f else None
        # 各フレームの z 位置 (ソルバーが座標として書き出す)。
        # 無い場合は frame_interval と grid_dz から従来どおり計算する。
        frames_z = f["/field/frames_z"][:] if "/field/frames_z" in f else None
        frames_c = None
        if "/field/frames_r" in f and "/field/frames_i" in f:
            frames_c = f["/field/frames_r"][:] + 1j * f["/field/frames_i"][:]
        dx = read_scalar(f, "/metadata/grid_dx")
        dz = read_scalar(f, "/metadata/grid_dz")
        dy = read_scalar(f, "/metadata/grid_dy")
        # 節点座標。対称境界の半領域など、原点が中央に無いメッシュでも正しい位置に描く
        xn = f["/metadata/Xn"][:] if "/metadata/Xn" in f else None
        yn = f["/metadata/Yn"][:] if "/metadata/Yn" in f else None
        zn = f["/metadata/Zn"][:] if "/metadata/Zn" in f else None
        frame_interval = read_scalar(f, "/metadata/frame_interval", 0)
        # 入射電力。/trace/power の先頭は第 1 ステップ後の値なので、無い古いファイルでだけ代用する
        power_in = read_scalar(f, "/metadata/power_in", 0)
        trace = {}
        if "/trace" in f:
            for k in ("z", "power", "peak", "centroid_x", "centroid_y", "width_x", "width_y"):
                if f"/trace/{k}" in f:
                    trace[k] = f[f"/trace/{k}"][:]
        # モード結合率 (nModes x ntr)。`modes = <n>` 指定時のみ存在する
        overlap = f["/trace/overlap"][:] if "/trace/overlap" in f else None
        modal_power = f["/trace/modal_power"][:] if "/trace/modal_power" in f else None   # 各モードが運ぶ電力 (同じ形)
        mode_fields = []
        mode_fields_y = []   # 完全ベクトルのモードの Ey 成分
        mode_neff = []
        if "/modes" in f:
            mode_neff = list(np.asarray(f["/modes/neff"]))
            for m in range(len(mode_neff)):
                mode_fields.append(f[f"/modes/mode{m + 1}"][:])
                if f"/modes/mode{m + 1}_y" in f:
                    mode_fields_y.append(f[f"/modes/mode{m + 1}_y"][:])

    Ifinal = er ** 2 + ei ** 2
    Iex = Ifinal
    if ey2 is not None:
        Ifinal = Iex + ey2   # 全強度 |Ex|^2 + |Ey|^2 (/field/Ixz・/trace と同じ定義)
    Ny, Nx = Ifinal.shape

    def extent(node, n, d):
        """軸の両端の座標 [um]。座標の無い古いファイルでは原点中心とみなす"""
        if node is not None and len(node) == n + 1:
            return [node[0] * 1e6, node[-1] * 1e6]
        return [-n / 2 * d * 1e6, n / 2 * d * 1e6]

    def scale(I, ref=None):
        """dB 表示 (ref が 0 dB。省略時はその図の最大値)"""
        if args.db:
            ref = I.max() if ref is None else ref
            ref = ref if ref > 0 else 1.0
            return 10 * np.log10(np.maximum(I / ref, 1e-8))
        return I

    def extent_xy():
        if dx and dy:
            return extent(xn, Nx, dx) + extent(yn, Ny, dy)
        return None

    unit = "um" if dx else "cell"

    # --- 伝搬マップ ---
    # ixz : 中央の行 (y 固定)、iyz : 中央の列 (x 固定)
    for imap, node, n, d, ax_name, cut in ((ixz, xn, Nx, dx, "x", "row"),
                                           (iyz, yn, Ny, dy, "y", "column")):
        if imap is None:
            continue
        Nz = imap.shape[0]
        # z は 0 から始まるとは限らない (zmesh の始点)
        z0 = zn[0] if zn is not None else 0.0
        fig, ax = plt.subplots(figsize=(8, 5))
        ext = ([z0 * 1e6, (z0 + Nz * dz) * 1e6] + extent(node, n, d)
               if (d and dz) else None)
        im = ax.imshow(scale(imap).T, origin="lower", aspect="auto", extent=ext,
                       cmap="inferno")
        ax.set_xlabel(f"z [{unit}]")
        ax.set_ylabel(f"{ax_name} [{unit}]")
        ax.set_title(f"|E({ax_name}, z)|^2 (center {cut})" + (" [dB]" if args.db else ""))
        fig.colorbar(im, ax=ax)
        fig.tight_layout()
        fig.savefig(f"{prefix}_i{ax_name}z.png", dpi=150)
        plt.close(fig)
        print(f"wrote {prefix}_i{ax_name}z.png")

    # --- 最終電界と屈折率分布 ---
    ncols = 2 if n_out is not None else 1
    fig, axes = plt.subplots(1, ncols, figsize=(6 * ncols, 5))
    axes = np.atleast_1d(axes)
    im = axes[0].imshow(scale(Ifinal), origin="lower", extent=extent_xy(),
                        cmap="inferno")
    axes[0].set_title("|E_final(x, y)|^2" + (" [dB]" if args.db else ""))
    axes[0].set_xlabel(f"x [{unit}]")
    axes[0].set_ylabel(f"y [{unit}]")
    fig.colorbar(im, ax=axes[0])
    if n_out is not None:
        im = axes[1].imshow(n_out, origin="lower", extent=extent_xy(), cmap="viridis")
        axes[1].set_title("n(x, y)")
        axes[1].set_xlabel(f"x [{unit}]")
        fig.colorbar(im, ax=axes[1])
    fig.tight_layout()
    fig.savefig(f"{prefix}_final.png", dpi=150)
    plt.close(fig)
    print(f"wrote {prefix}_final.png")

    # --- 最終電界の成分別表示 (完全ベクトルのみ) ---
    if ey2 is not None:
        fig, axes = plt.subplots(1, 2, figsize=(12, 5))
        total = Ifinal.sum()
        for ax, I, name in ((axes[0], Iex, "Ex"), (axes[1], ey2, "Ey")):
            im = ax.imshow(scale(I), origin="lower", extent=extent_xy(), cmap="inferno")
            frac = 100 * I.sum() / total if total > 0 else 0.0
            ax.set_title(f"|{name}(x, y)|^2" + (" [dB]" if args.db else "")
                         + f"  ({frac:.3g}% of power)")
            ax.set_xlabel(f"x [{unit}]")
            ax.set_ylabel(f"y [{unit}]")
            fig.colorbar(im, ax=ax)
        fig.tight_layout()
        fig.savefig(f"{prefix}_final_xy.png", dpi=150)
        plt.close(fig)
        print(f"wrote {prefix}_final_xy.png")

    # --- z ごとのスカラー推移 (/trace) ---
    if trace.get("z") is not None and len(trace["z"]) > 1:
        zum = trace["z"] * 1e6
        panels = [
            # ラベルは英語 (matplotlib の既定フォントは日本語グリフを持たない)
            # 4 番目の要素 = 同じ縦軸に重ねる相方、5 番目 = 入口値で正規化するか
            #   power / peak は絶対値の桁が入力振幅に依存し、変化量も 1e-4 程度に
            #   なることがある。生値のまま描くと matplotlib が数値ノイズまで
            #   拡大表示して「激しく振動している」ように見えるため、入口で
            #   正規化して 0 を含む縦軸で描く (伝搬損失として読める形にする)。
            ("power",      "power P(z)/P(in)" if power_in else "power P(z)/P(first)", 1.0, None, True),
            ("peak",       "peak |E|^2 (norm.)",     1.0,  None, True),
            ("centroid_x", "centroid [um]",          1e6,  "centroid_y", False),
            ("width_x",    "beam width 2sigma [um]", 1e6,  "width_y", False),
        ]
        avail = [p for p in panels if p[0] in trace]
        fig, axes = plt.subplots(len(avail), 1, figsize=(8, 2.6 * len(avail)), sharex=True)
        axes = np.atleast_1d(axes)
        for ax, (key, label, sc, pair, norm) in zip(axes, avail):  # sc : scale() 関数を隠さない名前
            def prep(k):
                v = trace[k] * sc
                if norm:
                    v0 = power_in if (k == "power" and power_in) else v[0]
                    return (v / v0) if v0 != 0 else v
                return v
            ax.plot(zum, prep(key), label=key)
            if pair and pair in trace:
                ax.plot(zum, prep(pair), label=pair)
                ax.legend(fontsize=8)
            ax.set_ylabel(label)
            if norm:
                # 0 を含めて「どれだけ減ったか」が一目で分かるようにする
                ax.set_ylim(0, max(1.05, float(np.max(prep(key))) * 1.05))
            ax.grid(alpha=0.3)
        axes[-1].set_xlabel("z [um]")
        axes[0].set_title("BPM propagation traces (/trace)")
        fig.tight_layout()
        fig.savefig(f"{prefix}_trace.png", dpi=150)
        plt.close(fig)
        print(f"wrote {prefix}_trace.png")

    # --- モード結合率の z 推移 (/trace/overlap) ---
    if overlap is not None and trace.get("z") is not None and overlap.shape[0] > 0 and overlap.shape[1] > 1:
        zum = trace["z"] * 1e6
        fig, ax = plt.subplots(figsize=(8, 4))
        for m in range(overlap.shape[0]):
            ne = f"  (neff = {mode_neff[m]:.6f})" if m < len(mode_neff) else ""
            ax.plot(zum, overlap[m], label=f"mode {m + 1}{ne}")
        if overlap.shape[0] > 1:
            ax.plot(zum, overlap.sum(axis=0), "k--", lw=1, label="sum")
        ax.set_xlabel("z [um]")
        ax.set_ylabel("overlap $\\eta_m$")
        ax.set_title("Mode coupling ratio (/trace/overlap)")
        ax.set_ylim(0, max(1.05, 1.05 * float(overlap.sum(axis=0).max())))   # 直交しないモードでは和が 1 を超える
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(f"{prefix}_overlap.png", dpi=150)
        plt.close(fig)
        print(f"wrote {prefix}_overlap.png ({overlap.shape[0]} modes)")

    # --- 各モードが運ぶ電力の z 推移 (/trace/modal_power) ---
    if modal_power is not None and trace.get("z") is not None and modal_power.shape[0] > 0 and modal_power.shape[1] > 1:
        fig, ax = plt.subplots(figsize=(8, 4))
        for m in range(modal_power.shape[0]):
            ne = f"  (neff = {mode_neff[m]:.6f})" if m < len(mode_neff) else ""
            ax.plot(trace["z"] * 1e6, modal_power[m], label=f"mode {m + 1}{ne}")
        ax.set_xlabel("z [um]")
        ax.set_ylabel("power in mode")
        ax.set_title("Power in each mode (/trace/modal_power)")
        ax.set_ylim(bottom=0)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(f"{prefix}_modal_power.png", dpi=150)
        plt.close(fig)
        print(f"wrote {prefix}_modal_power.png ({modal_power.shape[0]} modes)")

    # --- 導波モード形状 (/modes) ---
    if mode_fields and len(mode_fields_y) == len(mode_fields):
        # 完全ベクトル : 1 モード 1 行で Ex, Ey, 横電界の向き (矢印) を並べる
        nm = len(mode_fields)
        fig, axes = plt.subplots(nm, 3, figsize=(15, 4.5 * nm), squeeze=False)
        x0, x1, y0, y1 = extent_xy()
        xs = x0 + (np.arange(Nx) + 0.5) * (x1 - x0) / Nx
        ys = y0 + (np.arange(Ny) + 0.5) * (y1 - y0) / Ny
        st = max(1, max(Nx, Ny) // 24)
        for m, (fx, fy, ne) in enumerate(zip(mode_fields, mode_fields_y, mode_neff)):
            # Ex と Ey は同じ色尺度にする (成分の大きさを比べられるように)
            vmax = max(np.abs(fx).max(), np.abs(fy).max())
            for ax, fld, name in ((axes[m][0], fx, "Ex"), (axes[m][1], fy, "Ey")):
                im = ax.imshow(fld, origin="lower", extent=extent_xy(),
                               cmap="RdBu_r", vmin=-vmax, vmax=vmax)
                ax.set_title(f"mode {m + 1} {name}  (neff = {ne:.6f})")
                fig.colorbar(im, ax=ax)
            ax = axes[m][2]
            im = ax.imshow(fx ** 2 + fy ** 2, origin="lower", extent=extent_xy(), cmap="Greys")
            fig.colorbar(im, ax=ax)
            ax.quiver(xs[st // 2::st], ys[st // 2::st], fx[st // 2::st, st // 2::st],
                      fy[st // 2::st, st // 2::st], color="tab:red", scale=12 * vmax)
            ax.set_title(f"mode {m + 1} |E|^2 and field direction")
            for ax in axes[m]:
                ax.set_xlabel(f"x [{unit}]")
                ax.set_ylabel(f"y [{unit}]")
        fig.tight_layout()
        fig.savefig(f"{prefix}_modes.png", dpi=150)
        plt.close(fig)
        print(f"wrote {prefix}_modes.png ({nm} full-vector modes)")
    elif mode_fields:
        nm = len(mode_fields)
        ncols_m = min(nm, 3)
        nrows_m = (nm + ncols_m - 1) // ncols_m
        fig, axes = plt.subplots(nrows_m, ncols_m,
                                 figsize=(5 * ncols_m, 4.5 * nrows_m))
        axes = np.atleast_1d(axes).ravel()
        for m, (fld, ne) in enumerate(zip(mode_fields, mode_neff)):
            # モードは符号付きの実数場なので発散配色 (0 中心) で描く
            # (べき乗法の符号は任意のため、最大振幅点が正になるよう正規化)
            if fld.flat[np.abs(fld).argmax()] < 0:
                fld = -fld
            vmax = np.abs(fld).max()
            im = axes[m].imshow(fld, origin="lower", extent=extent_xy(),
                                cmap="RdBu_r", vmin=-vmax, vmax=vmax)
            axes[m].set_title(f"mode {m + 1}  (neff = {ne:.6f})")
            axes[m].set_xlabel(f"x [{unit}]")
            axes[m].set_ylabel(f"y [{unit}]")
            fig.colorbar(im, ax=axes[m])
        for m in range(nm, len(axes)):
            axes[m].set_visible(False)
        fig.tight_layout()
        fig.savefig(f"{prefix}_modes.png", dpi=150)
        plt.close(fig)
        print(f"wrote {prefix}_modes.png ({nm} modes)")

    # --- 伝搬アニメーション ---
    if frames is not None:
        from matplotlib.animation import FuncAnimation, PillowWriter
        nfr = frames.shape[0]
        vmax = frames.max()
        fig, ax = plt.subplots(figsize=(6, 5))
        # 0 dB はフレームごとではなく全体の最大値 (減衰が見えるように)
        im = ax.imshow(scale(frames[0], frames.max()), origin="lower", extent=extent_xy(),
                       cmap="inferno",
                       vmin=(-80 if args.db else 0),
                       vmax=(0 if args.db else vmax))
        ax.set_xlabel(f"x [{unit}]")
        ax.set_ylabel(f"y [{unit}]")
        fig.colorbar(im, ax=ax, label="dB (max of all frames)" if args.db else None)

        def frame_z_um(i):
            if frames_z is not None:
                return frames_z[i] * 1e6, unit
            if dz and frame_interval:
                # フレームは各ステップの伝搬「後」に記録される (frames_z と同じ定義)
                return (i * frame_interval + 1) * dz * 1e6, unit
            return i, "frame"

        def update(i):
            im.set_data(scale(frames[i], frames.max()))
            z, zu = frame_z_um(i)
            ax.set_title(f"|E(x, y)|^2  z = {z:.1f} {zu}")
            return [im]

        anim = FuncAnimation(fig, update, frames=nfr, blit=False)
        anim.save(f"{prefix}_prop.gif", writer=PillowWriter(fps=args.fps))
        plt.close(fig)
        print(f"wrote {prefix}_prop.gif ({nfr} frames)")
    else:
        print("note: /field/frames がないため GIF は生成しません"
              " (入力に `frames = <interval>` を指定すると記録されます)")

    # --- 位相の伝搬アニメーション (複素電界がある場合) ---
    if frames_c is not None:
        from matplotlib.animation import FuncAnimation, PillowWriter
        nfr = frames_c.shape[0]
        # 強度の低い領域の位相は無意味なので、振幅で不透明度を落として表示する
        amp = np.abs(frames_c)
        amax = amp.max() if amp.max() > 0 else 1.0
        fig, ax = plt.subplots(figsize=(6, 5))
        im = ax.imshow(np.angle(frames_c[0]), origin="lower", extent=extent_xy(),
                       cmap="twilight", vmin=-np.pi, vmax=np.pi)
        im.set_alpha(np.clip(amp[0] / amax * 4.0, 0, 1))
        ax.set_xlabel(f"x [{unit}]")
        ax.set_ylabel(f"y [{unit}]")
        cb = fig.colorbar(im, ax=ax)
        cb.set_label("arg(E) [rad]")

        def update_ph(i):
            im.set_data(np.angle(frames_c[i]))
            im.set_alpha(np.clip(amp[i] / amax * 4.0, 0, 1))
            if frames_z is not None:
                z, zu = frames_z[i] * 1e6, unit
            elif dz and frame_interval:
                z, zu = (i * frame_interval + 1) * dz * 1e6, unit
            else:
                z, zu = i, "frame"
            ax.set_title(f"arg(E(x, y))  z = {z:.1f} {zu}")
            return [im]

        anim = FuncAnimation(fig, update_ph, frames=nfr, blit=False)
        anim.save(f"{prefix}_phase.gif", writer=PillowWriter(fps=args.fps))
        plt.close(fig)
        print(f"wrote {prefix}_phase.gif ({nfr} frames)")


if __name__ == "__main__":
    main()
