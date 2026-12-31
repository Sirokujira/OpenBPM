/*
wabpm.cu (CUDA)

一般化 BPM 伝搬エンジン (広角 Pade(1,1) / 半ベクトル / 完全ベクトル対応) の CUDA 版
bpm/wabpm.cpp と同一のアルゴリズム:

  (1 + d+ * P) E^{n+1} = (1 + d- * P) E^n
  P  = Px + Py,  Px = Lx + (1/2) k0^2 (n^2 - n0^2),  Py = Ly + (1/2) ...
  近軸      : d± = ±i dz/(4 k0 n0)
  Pade(1,1) : d± = (1 ± i k0 n0 dz)/(4 k0^2 n0^2)

陽的スイープは要素並列、陰的スイープは行 (列) 毎に 1 スレッドを割り当てた
Thomas 法 (bpm/FDBPMpropagator.cu の substep1b/2b と同じ流儀)。
半ベクトルは Stern の差分 (重みは n^2 の実部)。境界は Dirichlet。
完全ベクトルは交差項の不動点反復、wideangle = 2 は BiCGSTAB で、反復の制御はホスト側で行う
(式と収束条件の説明は bpm/wabpm.cpp にある)。
*/

#include <cstdio>
#include <cstdlib>
#include <cuda_runtime.h>
#include <thrust/complex.h>

#include "bpm/wabpm.h"

typedef thrust::complex<double> cplxd;

static void wabpm_cuda_check(cudaError_t code, const char *file, int line)
{
	if (code != cudaSuccess) {
		fprintf(stderr, "*** CUDA error : %s (%s:%d)\n", cudaGetErrorString(code), file, line);
		exit(1);
	}
}
#define WABPM_CHECK(ans) wabpm_cuda_check((ans), __FILE__, __LINE__)

// カーネルへ値渡しするデバイス用パラメータ
struct wabpm_dev {
	int   Nx, Ny;
	double idx2, idy2, idxdy;   // 1/dx^2, 1/dy^2, 1/(dx*dy)
	double vx, vy;   // 屈折率の項を Px, Py に割り振る割合
	double k0, n02;
	cplxd dp, dm;
	int   polx, poly;
	// 対称境界 : ix=0 / iy=0 の手前 (半セル外) に鏡像面。E[-1] = sgn*E[0]
	int    hasSx, hasSy;
	double sgnx, sgny;
	// PML (複素座標伸長) : 面ごとの伸長係数の逆数 (デバイス配列, NULL = 無効)
	const cplxd *gxm, *gxp, *gym, *gyp;
	int    yee;                 // 1 = Ex, Ey を半セルずらした格子 (完全ベクトル)
};

struct wabpm_gpu {
	struct wabpm_dev D;
	cplxd *d_E;     // 電界 (完全ベクトルでは Ex, Ey の順に 2N 要素)
	cplxd *d_T;     // 作業バッファ (N 要素)
	cplxd *d_V;     // 反復法の作業ベクトル (nvec * M 要素。不要なら NULL)
	cplxd *d_K;     // 交差項の BiCGSTAB の作業ベクトル (8 * M 要素。使うときに確保する)
	cplxd *d_row;   // 行ごとの内積 (M / Nx 要素。不要なら NULL)
	cplxd *h_row;   // 同ホスト側
	cplxd *d_n2;    // 複素比誘電率 (スライス)
	cplxd *d_cw;    // Thomas 法の上対角バッファ (Nx*Ny)
	float *d_mult;  // 端部吸収体
	float *d_beta;  // TPA 係数 (スライス) [m/W]
	cplxd *d_g[4];  // PML 係数 (gxm, gxp, gym, gyp。未使用時は NULL)
	size_t N;
	size_t M;       // 電界の要素数 (N, 完全ベクトルでは 2N)
	int    fv;      // 1 = 完全ベクトル (Ex, Ey を交差項で結合)
	int    delta;   // 1 = 増分形の ADI (減衰付き近軸)
	int    unsplit; // 1 = 分離しない Pade(1,1) (wideangle = 2)
};

// Yee 格子の差分 (CPU 版 bpm/wabpm.cpp の face_eps / stencil_yee / eps_at と同じ式。説明はそちら)
#define YEE 2   // polx / poly に YEE + sym を入れて指定する

__device__ __forceinline__
static cplxd dface_eps(const cplxd *n2, long i, long stride, long idx)
{
	if (idx == 0) return n2[i];
	return 2.0 * n2[i - stride] * n2[i] / (n2[i - stride] + n2[i]);
}

__device__ __forceinline__
static void dstencil_yee(int sym, const cplxd *n2, long i, long stride, long idx, long num,
                         const cplxd *gm, const cplxd *gp, cplxd *a, cplxd *b, cplxd *c)
{
	if ((sym != 1) && (idx == 0)) {
		*a = cplxd(0.0, 0.0);
		*c = cplxd(0.0, 0.0);
		*b = cplxd(-4.0, 0.0);
		return;
	}
	const cplxd np = n2[i], nm = (idx > 0) ? n2[i - stride] : np;   // 面の両側のセル
	const cplxd e = dface_eps(n2, i, stride, idx);
	cplxd wa(0.0, 0.0), wc(0.0, 0.0);
	if (idx > 0)       wa = dface_eps(n2, i - stride, stride, idx - 1) / nm;
	cplxd wbm = -e / nm, wbp = -e / np;
	if (idx < num - 1) wc = dface_eps(n2, i + stride, stride, idx + 1) / np;
	if ((sym != 1) && (idx == 1)) wa = cplxd(0.0, 0.0);
	if (gm != NULL) {
		const cplxd g1 = (idx > 0) ? gp[idx - 1] : gm[0], g2 = gm[idx];
		wa *= g1; wbm *= g1; wbp *= g2; wc *= g2;
	}
	if ((sym == 1) && (idx == 0)) {
		wbm = wbp;
		wc *= 2.0;
	}
	*a = wa;
	*b = wbm + wbp;
	*c = wc;
}

// 点 (ix, iy) の電界成分に掛かる比誘電率
__device__ __forceinline__
static cplxd deps_at(const struct wabpm_dev &D, const cplxd *n2, long ix, long iy)
{
	const long i = ix + iy * (long)D.Nx;
	if (D.polx >= YEE) return dface_eps(n2, i, 1, ix);
	if (D.poly >= YEE) return dface_eps(n2, i, D.Nx, iy);
	return n2[i];
}

// 偏波方向のステンシル重み (pol = 1 なら Stern, 0 なら標準ラプラシアン)
// 対角項は -側/+側の面の寄与に分けて持ち、PML 使用時は面ごとの係数 gm/gp を
// 掛ける (CPU 版 bpm/wabpm.cpp の stencil() と同一規約)。
__device__ __forceinline__
static void dstencil(int pol, const cplxd *n2, long i, long stride, long idx, long num,
                     const cplxd *gm, const cplxd *gp,
                     cplxd *a, cplxd *b, cplxd *c)
{
	if (pol >= YEE) {
		dstencil_yee(pol - YEE, n2, i, stride, idx, num, gm, gp, a, b, c);
		return;
	}
	double wa, wbm, wbp, wc;
	if (pol) {
		const double nc = n2[i].real();
		const double nm = (idx > 0)       ? n2[i - stride].real() : nc;
		const double np = (idx < num - 1) ? n2[i + stride].real() : nc;
		wa  = 2 * nm / (nc + nm);
		wc  = 2 * np / (nc + np);
		wbm = -(2 * nc / (nc + nm));
		wbp = -(2 * nc / (nc + np));
	}
	else {
		wa  = 1;
		wc  = 1;
		wbm = -1;
		wbp = -1;
	}
	if (gm != NULL) {
		*a = wa * gm[idx];
		*b = (wbm * gm[idx]) + (wbp * gp[idx]);
		*c = wc * gp[idx];
	}
	else {
		*a = wa;
		*b = wbm + wbp;
		*c = wc;
	}
}

// 陽的 y : T = (1 + dm*Py) E
__global__
static void k_explicit_y(struct wabpm_dev D, const cplxd *E, cplxd *T, const cplxd *n2)
{
	const long N = (long)D.Nx * D.Ny;
	for (long i = blockIdx.x * (long)blockDim.x + threadIdx.x; i < N; i += gridDim.x * (long)blockDim.x) {
		const long iy = i / D.Nx;
		cplxd a, b, c;
		dstencil(D.poly, n2, i, D.Nx, iy, D.Ny, D.gym, D.gyp, &a, &b, &c);
		cplxd lap = b * E[i];
		if (iy > 0)          lap += a * E[i - D.Nx];
		else if (D.hasSy)    lap += (a * D.sgny) * E[i];   // 鏡像セル
		if (iy < D.Ny - 1)   lap += c * E[i + D.Nx];
		const cplxd V2 = D.vy * D.k0 * D.k0 * (deps_at(D, n2, i % D.Nx, iy) - D.n02);
		T[i] = E[i] + D.dm * (lap * D.idy2 + V2 * E[i]);
	}
}

// 陽的 x : E = (1 + dm*Px) T
__global__
static void k_explicit_x(struct wabpm_dev D, cplxd *E, const cplxd *T, const cplxd *n2)
{
	const long N = (long)D.Nx * D.Ny;
	for (long i = blockIdx.x * (long)blockDim.x + threadIdx.x; i < N; i += gridDim.x * (long)blockDim.x) {
		const long ix = i % D.Nx;
		cplxd a, b, c;
		dstencil(D.polx, n2, i, 1, ix, D.Nx, D.gxm, D.gxp, &a, &b, &c);
		cplxd lap = b * T[i];
		if (ix > 0)          lap += a * T[i - 1];
		else if (D.hasSx)    lap += (a * D.sgnx) * T[i];   // 鏡像セル
		if (ix < D.Nx - 1)   lap += c * T[i + 1];
		const cplxd V2 = D.vx * D.k0 * D.k0 * (deps_at(D, n2, ix, i / D.Nx) - D.n02);
		E[i] = T[i] + D.dm * (lap * D.idx2 + V2 * T[i]);
	}
}

// 陰的 x : (1 + dp*Px) E' = E を行毎に Thomas 法で解く (1 行 = 1 スレッド)
__global__
static void k_implicit_x(struct wabpm_dev D, cplxd *E, const cplxd *n2, cplxd *cw)
{
	for (long iy = blockIdx.x * (long)blockDim.x + threadIdx.x; iy < D.Ny; iy += gridDim.x * (long)blockDim.x) {
		cplxd *e = &E[iy * (long)D.Nx];
		cplxd *w = &cw[iy * (long)D.Nx];
		for (long ix = 0; ix < D.Nx; ix++) {
			const long i = ix + iy * (long)D.Nx;
			cplxd a, b, c;
			dstencil(D.polx, n2, i, 1, ix, D.Nx, D.gxm, D.gxp, &a, &b, &c);
			const cplxd V2 = D.vx * D.k0 * D.k0 * (deps_at(D, n2, ix, iy) - D.n02);
			const cplxd sub  = D.dp * (a * D.idx2);
			cplxd       diag = 1.0 + D.dp * (b * D.idx2 + V2);
			const cplxd sup  = D.dp * (c * D.idx2);
			if (ix > 0) {
				// w / e の前要素は対角で正規化済み (c', r')
				diag  -= sub * w[ix - 1];
				e[ix] -= sub * e[ix - 1];
			}
			else if (D.hasSx) {
				diag += sub * D.sgnx;   // E[-1] = sgn*E[0] を対角へ畳み込む
			}
			w[ix] = sup / diag;
			e[ix] /= diag;
		}
		for (long ix = D.Nx - 2; ix >= 0; ix--) {
			e[ix] -= w[ix] * e[ix + 1];
		}
	}
}

// 陰的 y : (1 + dp*Py) E' = E を列毎に Thomas 法で解く (1 列 = 1 スレッド)
__global__
static void k_implicit_y(struct wabpm_dev D, cplxd *E, const cplxd *n2, cplxd *cw)
{
	for (long ix = blockIdx.x * (long)blockDim.x + threadIdx.x; ix < D.Nx; ix += gridDim.x * (long)blockDim.x) {
		cplxd *w = &cw[ix * (long)D.Ny];
		for (long iy = 0; iy < D.Ny; iy++) {
			const long i = ix + iy * (long)D.Nx;
			cplxd a, b, c;
			dstencil(D.poly, n2, i, D.Nx, iy, D.Ny, D.gym, D.gyp, &a, &b, &c);
			const cplxd V2 = D.vy * D.k0 * D.k0 * (deps_at(D, n2, ix, iy) - D.n02);
			const cplxd sub  = D.dp * (a * D.idy2);
			cplxd       diag = 1.0 + D.dp * (b * D.idy2 + V2);
			const cplxd sup  = D.dp * (c * D.idy2);
			if (iy > 0) {
				diag -= sub * w[iy - 1];
				E[i] -= sub * E[i - D.Nx];
			}
			else if (D.hasSy) {
				diag += sub * D.sgny;   // E[-1] = sgn*E[0] を対角へ畳み込む
			}
			w[iy] = sup / diag;
			E[i] /= diag;
		}
		for (long iy = D.Ny - 2; iy >= 0; iy--) {
			E[ix + iy * (long)D.Nx] -= w[iy] * E[ix + (iy + 1) * (long)D.Nx];
		}
	}
}

// 演算子の適用 : T = s * (Px + Py) E  (対角ブロック。CPU 版 apply_diag)
__global__
static void k_apply_P(struct wabpm_dev D, const cplxd *E, cplxd *T, const cplxd *n2, cplxd s)
{
	const long N = (long)D.Nx * D.Ny;
	for (long i = blockIdx.x * (long)blockDim.x + threadIdx.x; i < N; i += gridDim.x * (long)blockDim.x) {
		const long ix = i % D.Nx;
		const long iy = i / D.Nx;
		cplxd a, b, c;
		dstencil(D.polx, n2, i, 1, ix, D.Nx, D.gxm, D.gxp, &a, &b, &c);
		cplxd lapx = b * E[i];
		if (ix > 0)          lapx += a * E[i - 1];
		else if (D.hasSx)    lapx += (a * D.sgnx) * E[i];   // 鏡像セル
		if (ix < D.Nx - 1)   lapx += c * E[i + 1];
		dstencil(D.poly, n2, i, D.Nx, iy, D.Ny, D.gym, D.gyp, &a, &b, &c);
		cplxd lapy = b * E[i];
		if (iy > 0)          lapy += a * E[i - D.Nx];
		else if (D.hasSy)    lapy += (a * D.sgny) * E[i];
		if (iy < D.Ny - 1)   lapy += c * E[i + D.Nx];
		T[i] = s * (lapx * D.idx2 + lapy * D.idy2 + D.k0 * D.k0 * (deps_at(D, n2, ix, iy) - D.n02) * E[i]);
	}
}

// 完全ベクトルの交差項 : cx = Pxy Ey, cy = Pyx Ex  (CPU 版 apply_cross と同じ 4 隅の差分)
// 領域外の点は 0 (Dirichlet)。一様媒質では係数が厳密に 0 になる
__global__
static void k_cross(struct wabpm_dev D, const cplxd *n2, const cplxd *Ex, const cplxd *Ey,
                    cplxd *cx, cplxd *cy)
{
	const long N = (long)D.Nx * D.Ny;
	const double s = 0.25 * D.idxdy;
	for (long i = blockIdx.x * (long)blockDim.x + threadIdx.x; i < N; i += gridDim.x * (long)blockDim.x) {
		const long ix = i % D.Nx;
		const long iy = i / D.Nx;
		cplxd ax = 0.0, ay = 0.0;
		for (int sx = -1; sx <= 1; sx += 2) {
			long jx = ix + sx;
			double mx = 1, my0 = 1;      // 鏡像点での Ex / Ey の符号 (Ey は Ex と逆のパリティ)
			if ((jx < 0) && D.hasSx) { jx = 0; mx = D.sgnx; my0 = -D.sgnx; }
			if ((jx < 0) || (jx >= D.Nx)) continue;
			for (int sy = -1; sy <= 1; sy += 2) {
				long jy = iy + sy;
				double gx = mx, gy = my0;
				if ((jy < 0) && D.hasSy) { jy = 0; gx *= D.sgny; gy *= -D.sgny; }
				if ((jy < 0) || (jy >= D.Ny)) continue;
				const long   k   = jx + jy * D.Nx;                      // 隅の点
				const double nk  = n2[k].real();
				const double wxy = nk / n2[jx + iy * D.Nx].real() - 1.0;  // /n²_{i+sx,j}
				const double wyx = nk / n2[ix + jy * D.Nx].real() - 1.0;  // /n²_{i,j+sy}
				const double sg  = (double)(sx * sy);
				ax += (sg * gy * wxy) * Ey[k];
				ay += (sg * gx * wyx) * Ex[k];
			}
		}
		cx[i] = ax * s;
		cy[i] = ay * s;
	}
}

// Yee 格子の交差項 (CPU 版 apply_cross_yee)
__device__ __forceinline__
static cplxd dyee_div(const cplxd *n2, const cplxd *u, long i, long stride, long idx, long num)
{
	cplxd d = -(dface_eps(n2, i, stride, idx) / n2[i] - 1.0) * u[i];
	if (idx < num - 1) d += (dface_eps(n2, i + stride, stride, idx + 1) / n2[i] - 1.0) * u[i + stride];
	return d;
}

__global__
static void k_cross_yee(struct wabpm_dev D, const cplxd *n2, const cplxd *Ex, const cplxd *Ey,
                        cplxd *cx, cplxd *cy)
{
	const long Nx = D.Nx, N = Nx * D.Ny;
	const double fx = (D.hasSx && (D.sgnx > 0)) ? 2.0 : 0.0;
	const double fy = (D.hasSy && (D.sgny < 0)) ? 2.0 : 0.0;
	for (long i = blockIdx.x * (long)blockDim.x + threadIdx.x; i < N; i += gridDim.x * (long)blockDim.x) {
		const long ix = i % Nx;
		const long iy = i / Nx;
		const cplxd dy = dyee_div(n2, Ey, i, Nx, iy, D.Ny), dx = dyee_div(n2, Ex, i, 1, ix, Nx);
		cplxd ax = fx * dy, ay = fy * dx;
		if (ix > 0) ax = dy - dyee_div(n2, Ey, i - 1, Nx, iy, D.Ny);
		if (iy > 0) ay = dx - dyee_div(n2, Ex, i - Nx, 1, ix, Nx);
		cx[i] = D.idxdy * ax;
		cy[i] = D.idxdy * ay;
	}
}

// ベクトル演算 : out = a*x + b*y  (out は x, y と同じ配列でもよい)
__global__
static void k_lin(long N, cplxd *out, cplxd a, const cplxd *x, cplxd b, const cplxd *y)
{
	for (long i = blockIdx.x * (long)blockDim.x + threadIdx.x; i < N; i += gridDim.x * (long)blockDim.x) {
		out[i] = a * x[i] + b * y[i];
	}
}

// 内積 conj(a)*b を行ごとに集計する (1 行 = 1 スレッド)。ホストで行番号順に足すので
// 結果はスレッドの実行順に依らず再現する (atomicAdd では最終桁が実行ごとに変わる)
__global__
static void k_dot_rows(long Nx, long rows, const cplxd *a, const cplxd *b, cplxd *out)
{
	for (long r = blockIdx.x * (long)blockDim.x + threadIdx.x; r < rows; r += gridDim.x * (long)blockDim.x) {
		cplxd s = 0.0;
		for (long i = r * Nx; i < (r + 1) * Nx; i++) s += thrust::conj(a[i]) * b[i];
		out[r] = s;
	}
}

// 端部吸収体
__global__
static void k_multiplier(struct wabpm_dev D, cplxd *E, const float *mult)
{
	const long N = (long)D.Nx * D.Ny;
	for (long i = blockIdx.x * (long)blockDim.x + threadIdx.x; i < N; i += gridDim.x * (long)blockDim.x) {
		E[i] *= (double)mult[i];
	}
}

// セル i の強度 |E|^2 (Yee 格子では両側の面の平均)
__device__ __forceinline__
static double dinten(const struct wabpm_dev &D, const cplxd *E, const cplxd *Ey, long i)
{
	if (D.yee) {
		const long ix = i % D.Nx, iy = i / D.Nx;
		return 0.5 * (thrust::norm(E[i]) + ((ix < D.Nx - 1) ? thrust::norm(E[i + 1]) : 0.0)
		            + thrust::norm(Ey[i]) + ((iy < D.Ny - 1) ? thrust::norm(Ey[i + D.Nx]) : 0.0));
	}
	return thrust::norm(E[i]) + ((Ey != NULL) ? thrust::norm(Ey[i]) : 0.0);
}

// Yee 格子の TPA : セルごとの吸収 q を求めてから、面の上の界に両側のセルの平均を掛ける
__global__
static void k_tpa_yee_rate(struct wabpm_dev D, const cplxd *E, const cplxd *Ey, const float *beta, double dz, cplxd *q)
{
	const long N = (long)D.Nx * D.Ny;
	for (long i = blockIdx.x * (long)blockDim.x + threadIdx.x; i < N; i += gridDim.x * (long)blockDim.x) {
		q[i] = cplxd((beta[i] > 0) ? (0.5 * log1p(beta[i] * dinten(D, E, Ey, i) * dz)) : 0.0, 0.0);
	}
}

__global__
static void k_tpa_yee(struct wabpm_dev D, cplxd *E, cplxd *Ey, const cplxd *q)
{
	const long N = (long)D.Nx * D.Ny;
	for (long i = blockIdx.x * (long)blockDim.x + threadIdx.x; i < N; i += gridDim.x * (long)blockDim.x) {
		E[i]  *= exp(-0.5 * (q[i].real() + q[(i % D.Nx > 0) ? (i - 1) : i].real()));
		Ey[i] *= exp(-0.5 * (q[i].real() + q[(i >= D.Nx) ? (i - D.Nx) : i].real()));
	}
}

// 二光子吸収 (TPA) : E *= 1/sqrt(1 + beta*I*dz), I = |E|^2 [W/m^2]
// (物理スケーリング済みの界を仮定。強度の減衰率 alpha = beta*I に対し界には alpha/2)
__global__
static void k_tpa(struct wabpm_dev D, cplxd *E, cplxd *Ey, const float *beta, double dz)
{
	const long N = (long)D.Nx * D.Ny;
	for (long i = blockIdx.x * (long)blockDim.x + threadIdx.x; i < N; i += gridDim.x * (long)blockDim.x) {
		const double b = beta[i];
		if (b > 0) {
			// 完全ベクトルでは全強度 |Ex|^2 + |Ey|^2 による吸収を両成分に掛ける
			const double i2 = thrust::norm(E[i]) + ((Ey != NULL) ? thrust::norm(Ey[i]) : 0.0);
			const double g = 1 / sqrt(1 + (b * i2 * dz));
			E[i] *= g;
			if (Ey != NULL) Ey[i] *= g;
		}
	}
}


// z 断面の統計量 (GUI 表示用の /trace) : 近軸版 fieldTrace と同一の集計
__global__
static void k_trace(struct wabpm_dev D, const cplxd *E, const cplxd *Ey, const double *xc, const double *yc, double *acc)
{
	const long N = (long)D.Nx * D.Ny;
	double s = 0, sx = 0, sy = 0, sxx = 0, syy = 0, pk = 0;
	for (long i = blockIdx.x * (long)blockDim.x + threadIdx.x; i < N; i += gridDim.x * (long)blockDim.x) {
		const long ix = i % D.Nx;
		const long iy = i / D.Nx;
		const double iv = dinten(D, E, Ey, i);
		s   += iv;
		sx  += xc[ix] * iv;
		sy  += yc[iy] * iv;
		sxx += xc[ix] * xc[ix] * iv;
		syy += yc[iy] * yc[iy] * iv;
		if (iv > pk) pk = iv;
	}
	atomicAdd(&acc[0], s);
	atomicAdd(&acc[1], sx);
	atomicAdd(&acc[2], sy);
	atomicAdd(&acc[3], sxx);
	atomicAdd(&acc[4], syy);
	atomicMax((unsigned long long *)&acc[5], (unsigned long long)__double_as_longlong(pk));
}

struct wabpm_gpu *wabpm_gpu_create(const wabpm_params *W,
                                   const wabpm_cplx *E_host, const float *mult_host)
{
	struct wabpm_gpu *G = (struct wabpm_gpu *)malloc(sizeof(struct wabpm_gpu));

	G->D.Nx = W->Nx;
	G->D.Ny = W->Ny;
	G->D.idx2 = (W->Nx > 1) ? (1.0 / (W->dx * W->dx)) : 0.0;   // 1 セルの方向は一様とみなす (wabpm.cpp と同じ)
	G->D.idy2 = (W->Ny > 1) ? (1.0 / (W->dy * W->dy)) : 0.0;
	G->D.idxdy = 1.0 / (W->dx * W->dy);
	G->D.vx = (W->Ny == 1) ? 1.0 : (W->Nx == 1) ? 0.0 : 0.5;   // wabpm.cpp の share_x と同じ
	G->D.vy = 1.0 - G->D.vx;
	G->D.k0 = W->k0;
	G->D.n02 = W->n0 * W->n0;
	G->D.polx = (W->pol == 1);
	G->D.poly = (W->pol == 2);
	G->D.hasSx = (W->symx != 0);
	G->D.hasSy = (W->symy != 0);
	G->D.sgnx = (W->symx == 2) ? -1.0 : 1.0;
	G->D.sgny = (W->symy == 2) ? -1.0 : 1.0;
	G->fv = (W->pol == WABPM_POL_FULL);
	G->D.yee = G->fv && W->yee;
	G->unsplit = (W->wideangle == 2);
	// damp (エバネッセント成分の減衰) は CPU 版 bpm/wabpm.cpp の step_coef と同じ式
	const double damp_b = 0.5 * W->damp;
	const double damp_c = damp_b / (4 * W->k0 * W->k0 * W->n0 * W->n0);
	G->delta = (!W->wideangle && (W->damp > 0));
	if (W->wideangle) {
		G->D.dp = cplxd(1.0,  W->k0 * W->n0 * W->dz + damp_b) / (4 * W->k0 * W->k0 * W->n0 * W->n0);
		G->D.dm = cplxd(1.0, -W->k0 * W->n0 * W->dz + damp_b) / (4 * W->k0 * W->k0 * W->n0 * W->n0);
	}
	else {
		G->D.dp = cplxd(0.0,  W->dz / (4 * W->k0 * W->n0) + damp_c);
		G->D.dm = cplxd(0.0, -W->dz / (4 * W->k0 * W->n0) + damp_c);
	}

	G->N = (size_t)W->Nx * W->Ny;
	G->M = G->fv ? (2 * G->N) : G->N;
	WABPM_CHECK(cudaMalloc(&G->d_E,    G->M * sizeof(cplxd)));
	WABPM_CHECK(cudaMalloc(&G->d_T,    G->N * sizeof(cplxd)));
	WABPM_CHECK(cudaMalloc(&G->d_n2,   G->N * sizeof(cplxd)));
	WABPM_CHECK(cudaMalloc(&G->d_cw,   G->N * sizeof(cplxd)));
	WABPM_CHECK(cudaMalloc(&G->d_mult, G->N * sizeof(float)));
	WABPM_CHECK(cudaMalloc(&G->d_beta, G->N * sizeof(float)));
	// 反復法の作業ベクトル : 分離しない広角 10 本 / 完全ベクトルの不動点反復 4 本
	const size_t nvec = G->unsplit ? 10 : (G->fv ? 4 : 0);
	G->d_V = G->d_K = G->d_row = G->h_row = NULL;
	if (nvec > 0) {
		const size_t rows = G->M / W->Nx;
		WABPM_CHECK(cudaMalloc(&G->d_V,   nvec * G->M * sizeof(cplxd)));
		WABPM_CHECK(cudaMalloc(&G->d_row, rows * sizeof(cplxd)));
		G->h_row = (cplxd *)malloc(rows * sizeof(cplxd));
	}
	WABPM_CHECK(cudaMemcpy(G->d_E,    E_host,    G->M * sizeof(cplxd), cudaMemcpyHostToDevice));
	WABPM_CHECK(cudaMemcpy(G->d_mult, mult_host, G->N * sizeof(float), cudaMemcpyHostToDevice));

	// PML (複素座標伸長) の係数をデバイスへ転送する (未指定なら NULL のまま)
	G->d_g[0] = G->d_g[1] = G->d_g[2] = G->d_g[3] = NULL;
	G->D.gxm = G->D.gxp = G->D.gym = G->D.gyp = NULL;
	if (W->gxm != NULL) {
		// std::complex<double> と thrust::complex<double> は同一レイアウト (double 2 個)
		const std::complex<double> *src[4] = {W->gxm, W->gxp, W->gym, W->gyp};
		const size_t num[4] = {(size_t)W->Nx, (size_t)W->Nx, (size_t)W->Ny, (size_t)W->Ny};
		for (int k = 0; k < 4; k++) {
			WABPM_CHECK(cudaMalloc(&G->d_g[k], num[k] * sizeof(cplxd)));
			WABPM_CHECK(cudaMemcpy(G->d_g[k], src[k], num[k] * sizeof(cplxd), cudaMemcpyHostToDevice));
		}
		G->D.gxm = G->d_g[0];
		G->D.gxp = G->d_g[1];
		G->D.gym = G->d_g[2];
		G->D.gyp = G->d_g[3];
	}

	return G;
}

// z 断面の統計量を集計してホストへ返す (acc_host は 6 要素)
// xc_dev / yc_dev は呼び出し側が確保・転送したデバイス側の座標配列
void wabpm_gpu_trace(struct wabpm_gpu *G, const double *xc_dev, const double *yc_dev,
                     double *acc_dev, double *acc_host)
{
	WABPM_CHECK(cudaMemset(acc_dev, 0, 6 * sizeof(double)));
	const int tpb = 256;
	const int nbe = (int)((G->N + tpb - 1) / tpb);
	k_trace <<<nbe, tpb>>>(G->D, G->d_E, (G->fv ? G->d_E + G->N : NULL), xc_dev, yc_dev, acc_dev);
	WABPM_CHECK(cudaGetLastError());
	WABPM_CHECK(cudaMemcpy(acc_host, acc_dev, 6 * sizeof(double), cudaMemcpyDeviceToHost));
}

// TPA を 1 ステップ分適用する (beta_host : このスライスの TPA 係数 [m/W], Nx*Ny)
void wabpm_gpu_tpa(struct wabpm_gpu *G, const float *beta_host, double dz)
{
	WABPM_CHECK(cudaMemcpy(G->d_beta, beta_host, G->N * sizeof(float), cudaMemcpyHostToDevice));
	const int tpb = 256;
	const int nbe = (int)((G->N + tpb - 1) / tpb);
	if (G->D.yee) {
		k_tpa_yee_rate <<<nbe, tpb>>>(G->D, G->d_E, G->d_E + G->N, G->d_beta, dz, G->d_T);
		k_tpa_yee <<<nbe, tpb>>>(G->D, G->d_E, G->d_E + G->N, G->d_T);
	}
	else k_tpa <<<nbe, tpb>>>(G->D, G->d_E, (G->fv ? G->d_E + G->N : NULL), G->d_beta, dz);
	WABPM_CHECK(cudaGetLastError());
	WABPM_CHECK(cudaDeviceSynchronize());
}

// ---- 1 ステップを構成する部品 (名前と役割は CPU 版 bpm/wabpm.cpp に対応) ----

static const int TPB = 256;   // 要素並列カーネルの 1 ブロックのスレッド数
static const int TPL = 64;    // 行 (列) 並列カーネルの 1 ブロックのスレッド数
static int nblk(size_t n, int t) { return (int)((n + t - 1) / t); }

// 成分 comp (0 = Ex, 1 = Ey) の対角ブロック用パラメータ。
// 完全ベクトルでは Ex に x 方向、Ey に y 方向の Stern 差分を使う
static struct wabpm_dev comp_dev(const struct wabpm_gpu *G, int comp)
{
	struct wabpm_dev D = G->D;
	if (G->fv) {
		D.polx = (comp == 0);
		D.poly = (comp == 1);
		if (comp == 1) {   // 対称境界 : Ey は Ex と逆のパリティ
			D.sgnx = -D.sgnx;
			D.sgny = -D.sgny;
		}
		if (D.yee && (comp == 0)) D.polx = YEE + (!D.hasSx ? 0 : (D.sgnx < 0) ? 2 : 1);
		if (D.yee && (comp == 1)) D.poly = YEE + (!D.hasSy ? 0 : (D.sgny < 0) ? 2 : 1);
	}
	return D;
}

// v = (1 + dm Px)(1 + dm Py) v
static void adi_explicit(struct wabpm_gpu *G, cplxd *v)
{
	for (int c = 0; c <= G->fv; c++) {
		const struct wabpm_dev D = comp_dev(G, c);
		k_explicit_y <<<nblk(G->N, TPB), TPB>>>(D, v + c * G->N, G->d_T, G->d_n2);
		k_explicit_x <<<nblk(G->N, TPB), TPB>>>(D, v + c * G->N, G->d_T, G->d_n2);
	}
}

// v = ((1 + dp Px)(1 + dp Py))^-1 v
static void adi_implicit(struct wabpm_gpu *G, cplxd *v)
{
	for (int c = 0; c <= G->fv; c++) {
		const struct wabpm_dev D = comp_dev(G, c);
		k_implicit_x <<<nblk(D.Ny, TPL), TPL>>>(D, v + c * G->N, G->d_n2, G->d_cw);
		k_implicit_y <<<nblk(D.Nx, TPL), TPL>>>(D, v + c * G->N, G->d_n2, G->d_cw);
	}
}

// out = a*x + b*y (M 要素)
static void lin(struct wabpm_gpu *G, cplxd *out, cplxd a, const cplxd *x, cplxd b, const cplxd *y)
{
	k_lin <<<nblk(G->M, TPB), TPB>>>((long)G->M, out, a, x, b, y);
}

static void copy(struct wabpm_gpu *G, cplxd *dst, const cplxd *src)
{
	WABPM_CHECK(cudaMemcpy(dst, src, G->M * sizeof(cplxd), cudaMemcpyDeviceToDevice));
}

// 内積 sum conj(a) b (M 要素)
static cplxd dot(struct wabpm_gpu *G, const cplxd *a, const cplxd *b)
{
	const long rows = (long)(G->M / G->D.Nx);
	k_dot_rows <<<nblk(rows, TPL), TPL>>>((long)G->D.Nx, rows, a, b, G->d_row);
	WABPM_CHECK(cudaGetLastError());
	WABPM_CHECK(cudaMemcpy(G->h_row, G->d_row, rows * sizeof(cplxd), cudaMemcpyDeviceToHost));
	cplxd sum = 0.0;
	for (long r = 0; r < rows; r++) sum += G->h_row[r];
	return sum;
}

// out = C v (交差項のみ。out は v と別の配列)
static void apply_cross(struct wabpm_gpu *G, const cplxd *v, cplxd *out)
{
	if (G->D.yee) {
		k_cross_yee <<<nblk(G->N, TPB), TPB>>>(G->D, G->d_n2, v, v + G->N, out, out + G->N);
		return;
	}
	k_cross <<<nblk(G->N, TPB), TPB>>>(G->D, G->d_n2, v, v + G->N, out, out + G->N);
}

// out = s P v (tmp は完全ベクトルの交差項用。スカラー / 半ベクトルでは使わない)
static void apply_P(struct wabpm_gpu *G, cplxd s, const cplxd *v, cplxd *out, cplxd *tmp)
{
	for (int c = 0; c <= G->fv; c++) {
		k_apply_P <<<nblk(G->N, TPB), TPB>>>(comp_dev(G, c), v + c * G->N, out + c * G->N, G->d_n2, s);
	}
	if (G->fv) {
		apply_cross(G, v, tmp);
		lin(G, out, 1.0, out, s, tmp);
	}
}

// out = q + dp C y, y = M^-1 q
static void krylov_apply(struct wabpm_gpu *G, const cplxd *q, cplxd *y, cplxd *out)
{
	copy(G, y, q);
	adi_implicit(G, y);
	apply_cross(G, y, out);
	lin(G, out, 1.0, q, G->D.dp, out);
}

// 交差項の不動点反復が収束しないときの解法 : (M + dp C) x = R を右前処理付き BiCGSTAB で解く。
// アルゴリズム・しきい値は CPU 版 fv_krylov と同じ。作業領域は初めて必要になったときに確保する
static int fv_krylov(struct wabpm_gpu *G, const cplxd *R, cplxd *x, int base)
{
	const size_t M = G->M;
	const int    maxit = 1000;
	const double tol2  = 1e-20;
	if (G->d_K == NULL) WABPM_CHECK(cudaMalloc(&G->d_K, M * 8 * sizeof(cplxd)));
	cplxd *K = G->d_K;
	cplxd *r = K,         *r0 = K + M,     *p = K + 2 * M, *v = K + 3 * M;
	cplxd *t = K + 4 * M, *y  = K + 5 * M, *z = K + 6 * M, *best = K + 7 * M;

	const double bn = dot(G, R, R).real();
	WABPM_CHECK(cudaMemset(x, 0, M * sizeof(cplxd)));
	WABPM_CHECK(cudaMemset(best, 0, M * sizeof(cplxd)));
	copy(G, r, R);
	int it = 0, ok = (bn <= 0), restart = 1;
	double rbest = bn;
	cplxd rho = 1.0, alpha = 1.0, omega = 1.0;
	while (!ok && (it < maxit)) {
		it++;
		if (restart) {
			copy(G, r0, r);
			copy(G, p, r);
			rho = dot(G, r0, r);
			restart = 0;
		}
		krylov_apply(G, p, y, v);
		const cplxd r0v = dot(G, r0, v);
		if (thrust::abs(r0v) == 0) break;
		alpha = rho / r0v;
		lin(G, x, 1.0, x, alpha, y);
		lin(G, r, 1.0, r, -alpha, v);
		if (dot(G, r, r).real() <= tol2 * bn) { ok = 1; break; }
		krylov_apply(G, r, z, t);
		const double tt = dot(G, t, t).real();
		if (tt == 0) break;
		omega = dot(G, t, r) / tt;
		lin(G, x, 1.0, x, omega, z);
		lin(G, r, 1.0, r, -omega, t);
		const double rn = dot(G, r, r).real();
		if (rn <= tol2 * bn) { ok = 1; break; }
		if (!(rn < 1e6 * bn)) break;   // 発散・NaN
		if (rn < rbest) {
			rbest = rn;
			copy(G, best, x);
		}
		const cplxd rho1 = dot(G, r0, r);
		if ((thrust::norm(rho1) <= 1e-28 * rn * dot(G, r0, r0).real()) || (thrust::abs(omega) == 0)) {
			restart = 1;
			continue;
		}
		const cplxd beta = (rho1 / rho) * (alpha / omega);
		rho = rho1;
		lin(G, p, 1.0, p, -omega, v);
		lin(G, p, 1.0, r, beta, p);
	}
	if (!ok) copy(G, x, best);
	return ok ? (base + it) : -(base + it);
}

// 完全ベクトルの不動点反復 : F^{k+1} = M^-1 (R - dp C F^k)。M は対角ブロックの ADI 分解。
// F は初期推定を入れて呼ぶ。nrm2 < 0 なら毎回の |F|^2 を収束判定の基準にする。
// 戻り値は反復回数 (収束しなければ負)
static int fv_fixed_point(struct wabpm_gpu *G, const cplxd *R, cplxd *F, cplxd *W1, cplxd *W2, double nrm2)
{
	const int    maxit = 50;
	const double tol2  = 1e-24;   // 相対変化 1e-12 (CPU 版と同じ)
	int it;
	for (it = 1; it <= maxit; it++) {
		apply_cross(G, F, W1);
		lin(G, W1, 1.0, R, -G->D.dp, W1);
		adi_implicit(G, W1);
		lin(G, W2, 1.0, W1, -1.0, F);
		copy(G, F, W1);
		const double dif = dot(G, W2, W2).real();
		const double nrm = (nrm2 >= 0) ? nrm2 : dot(G, F, F).real();
		if (dif <= tol2 * nrm) break;
	}
	return (it <= maxit) ? it : fv_krylov(G, R, F, maxit);
}

// 分離しない Pade(1,1) : (1 + dp P) E' = (1 + dm P) E を ADI 前処理付き BiCGSTAB で解く。
// アルゴリズム・しきい値・破綻時の扱いは CPU 版 unsplit_step と同じ
static int unsplit_step(struct wabpm_gpu *G)
{
	const size_t M = G->M;
	const int    maxit = 1000;
	const double tol2  = 1e-20;   // 相対残差 1e-10 の 2 乗
	const cplxd  dp = G->D.dp, dm = G->D.dm;
	cplxd *x  = G->d_E;
	cplxd *V  = G->d_V;
	cplxd *b  = V,         *r = V + M,     *r0 = V + 2 * M, *p = V + 3 * M, *v = V + 4 * M;
	cplxd *t  = V + 5 * M, *y = V + 6 * M, *z  = V + 7 * M, *best = V + 8 * M, *tmp = V + 9 * M;

	apply_P(G, dm, x, b, tmp);
	lin(G, b, 1.0, x, 1.0, b);
	adi_explicit(G, x);           // 初期推定 : 従来の ADI 1 ステップ
	adi_implicit(G, x);

	const double bn = dot(G, b, b).real();
	int it = 0, ok = 0, restart = 1;
	cplxd rho = 1.0, alpha = 1.0, omega = 1.0;
	double rbest = 0;
	if (bn <= 0) ok = 1;          // 界が 0
	else {
		apply_P(G, dp, x, r, tmp);
		lin(G, r, -1.0, r, -1.0, x);
		lin(G, r, 1.0, b, 1.0, r);
		rbest = dot(G, r, r).real();
		if (rbest <= tol2 * bn) ok = 1;
		copy(G, best, x);
	}
	while (!ok && (it < maxit)) {
		it++;
		if (restart) {
			copy(G, r0, r);
			copy(G, p, r);
			rho = dot(G, r0, r);
			restart = 0;
		}
		copy(G, y, p);
		adi_implicit(G, y);
		apply_P(G, dp, y, v, tmp);
		lin(G, v, 1.0, y, 1.0, v);
		const cplxd r0v = dot(G, r0, v);
		if (thrust::abs(r0v) == 0) break;
		alpha = rho / r0v;
		lin(G, x, 1.0, x, alpha, y);
		lin(G, r, 1.0, r, -alpha, v);
		if (dot(G, r, r).real() <= tol2 * bn) { ok = 1; break; }
		copy(G, z, r);
		adi_implicit(G, z);
		apply_P(G, dp, z, t, tmp);
		lin(G, t, 1.0, z, 1.0, t);
		const double tt = dot(G, t, t).real();
		if (tt == 0) break;
		omega = dot(G, t, r) / tt;
		lin(G, x, 1.0, x, omega, z);
		lin(G, r, 1.0, r, -omega, t);
		const double rn = dot(G, r, r).real();
		if (rn <= tol2 * bn) { ok = 1; break; }
		if (!(rn < 1e6 * bn)) break;   // 発散・NaN
		if (rn < rbest) {
			rbest = rn;
			copy(G, best, x);
		}
		const cplxd rho1 = dot(G, r0, r);
		// 影の残差とほぼ直交したら (破綻)、現在の残差から始め直す
		if ((thrust::norm(rho1) <= 1e-28 * rn * dot(G, r0, r0).real()) || (thrust::abs(omega) == 0)) {
			restart = 1;
			continue;
		}
		const cplxd beta = (rho1 / rho) * (alpha / omega);
		rho = rho1;
		lin(G, p, 1.0, p, -omega, v);
		lin(G, p, 1.0, r, beta, p);
	}
	if (!ok) copy(G, x, best);
	if (it < 1) it = 1;
	return ok ? it : -it;
}

int wabpm_gpu_step(struct wabpm_gpu *G, const wabpm_cplx *n2_host)
{
	WABPM_CHECK(cudaMemcpy(G->d_n2, n2_host, G->N * sizeof(cplxd), cudaMemcpyHostToDevice));
	int ret = 1;
	cplxd *E = G->d_E;
	const size_t M = G->M;

	if (G->unsplit) {
		ret = unsplit_step(G);
	}
	else if (G->delta) {
		// 増分形 (減衰付き近軸) : (1 + dp Px)(1 + dp Py) (E' - E) = (dm - dp) P E
		if (G->fv) {
			cplxd *R = G->d_V, *F = R + M, *W1 = R + 2 * M, *W2 = R + 3 * M;
			apply_P(G, G->D.dm - G->D.dp, E, R, W1);
			WABPM_CHECK(cudaMemset(F, 0, M * sizeof(cplxd)));
			ret = fv_fixed_point(G, R, F, W1, W2, dot(G, E, E).real());
			lin(G, E, 1.0, E, 1.0, F);
		}
		else {
			apply_P(G, G->D.dm - G->D.dp, E, G->d_T, NULL);
			adi_implicit(G, G->d_T);
			lin(G, E, 1.0, E, 1.0, G->d_T);
		}
	}
	else if (G->fv) {
		// 交差項は一様媒質でのみ 0 になる (CPU 版 has_cross)
		int cross = 0;
		for (size_t i = 1; (i < G->N) && !cross; i++) {
			cross = (n2_host[i].real() != n2_host[0].real())
			     || (G->D.yee && (n2_host[i].imag() != n2_host[0].imag()));   // Yee 格子の重みは複素数
		}
		if (cross) {
			// R = (1 + dm D) E + dm C E、初期推定は E
			cplxd *R = G->d_V, *W1 = R + M, *W2 = R + 2 * M;
			copy(G, R, E);
			adi_explicit(G, R);
			apply_cross(G, E, W1);
			lin(G, R, 1.0, R, G->D.dm, W1);
			ret = fv_fixed_point(G, R, E, W1, W2, -1);
		}
		else {
			adi_explicit(G, E);
			adi_implicit(G, E);
		}
	}
	else {
		adi_explicit(G, E);
		adi_implicit(G, E);
	}
	for (int c = 0; c <= G->fv; c++) {
		k_multiplier <<<nblk(G->N, TPB), TPB>>>(G->D, E + c * G->N, G->d_mult);
	}
	WABPM_CHECK(cudaGetLastError());
	WABPM_CHECK(cudaDeviceSynchronize());
	return ret;
}

void wabpm_gpu_get_field(struct wabpm_gpu *G, wabpm_cplx *E_host)
{
	WABPM_CHECK(cudaMemcpy(E_host, G->d_E, G->M * sizeof(cplxd), cudaMemcpyDeviceToHost));
}

void wabpm_gpu_destroy(struct wabpm_gpu *G)
{
	cudaFree(G->d_E);
	cudaFree(G->d_T);
	if (G->d_V != NULL) cudaFree(G->d_V);
	if (G->d_K != NULL) cudaFree(G->d_K);
	if (G->d_row != NULL) cudaFree(G->d_row);
	free(G->h_row);
	cudaFree(G->d_n2);
	cudaFree(G->d_cw);
	cudaFree(G->d_mult);
	cudaFree(G->d_beta);
	for (int k = 0; k < 4; k++) {
		if (G->d_g[k] != NULL) cudaFree(G->d_g[k]);
	}
	free(G);
}
