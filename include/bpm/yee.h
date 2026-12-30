#ifndef _BPM_YEE_H_
#define _BPM_YEE_H_

// Yee 格子 (yee = 1) の界とセル中心の値の変換 (ホスト側。CPU 版と CUDA 版の solve_bpm で共用)
//
// Ex[ix, iy] は x = Xn[ix], y = Yc[iy]、Ey[ix, iy] は x = Xc[ix], y = Yn[iy] の値。
// 領域の端の面 (ix = 0, Nx / iy = 0, Ny) では 0 (始端が対称 (sym = 1) の鏡像面のときを除く)。
// 対称境界 (sym = 1 : 対称, 2 : 反対称) の始端の面は鏡像面そのものなので、電力への重みは半分になる。
// セルごとの強度を両側の面の平均にすると、その重みも自動的に入る

// セル (ix, iy) の強度 |E|^2。nx(i), ny(i) : 点 i の |Ex|^2, |Ey|^2
template <typename FX, typename FY>
static inline double yee_intensity(long Nx, long Ny, long ix, long iy, FX nx, FY ny)
{
	const long i = ix + (iy * Nx);
	return 0.5 * (nx(i) + ((ix < Nx - 1) ? nx(i + 1) : 0.0) + ny(i) + ((iy < Ny - 1) ? ny(i + Nx) : 0.0));
}

// 断面の強度の和
template <typename FX, typename FY>
static inline double yee_power(long Nx, long Ny, FX nx, FY ny)
{
	double s = 0;
	for (long iy = 0; iy < Ny; iy++) {
		for (long ix = 0; ix < Nx; ix++) s += yee_intensity(Nx, Ny, ix, iy, nx, ny);
	}
	return s;
}

// 面の値 -> セル中心 (両側の平均)。stride : 半セルずれている方向 (1 = x (Ex), Nx = y (Ey))。上書きする
template <typename T>
static inline void yee_to_cells(long Nx, long Ny, long stride, T *E)
{
	for (long i = 0; i < Nx * Ny; i++) {
		const bool last = (stride == 1) ? (i % Nx == Nx - 1) : (i / Nx == Ny - 1);
		E[i] = last ? T(E[i] * 0.5f) : T((E[i] + E[i + stride]) * 0.5f);
	}
}

// セル中心 -> 面の値 (両側の平均)。sym : その方向の対称境界 (1 = 対称。それ以外は始端の面で 0)。上書きする
template <typename T>
static inline void yee_from_cells(long Nx, long Ny, long stride, int sym, T *E)
{
	for (long i = (Nx * Ny) - 1; i >= 0; i--) {
		const bool first = (stride == 1) ? (i % Nx == 0) : (i / Nx == 0);
		if (!first)        E[i] = T((E[i] + E[i - stride]) * 0.5f);
		else if (sym != 1) E[i] = T(E[i] * 0.0f);
	}
}

// 2 成分を続けた 2N 要素の内積で、鏡像面の上の点に掛ける重みの平方根。symx, symy : Ex のパリティ
static inline double yee_weight(long Nx, long Ny, long i, int symx, int symy)
{
	const long N = Nx * Ny;
	const bool half = (i < N) ? (symx && (i % Nx == 0)) : (symy && ((i - N) / Nx == 0));
	return half ? 0.70710678118654752 : 1.0;
}

#endif
