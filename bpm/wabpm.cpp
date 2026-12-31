/*
wabpm.cpp

一般化 BPM 伝搬エンジン (広角 Pade(1,1) / 半ベクトル対応, CPU, 倍精度)

  (1 + d+ * P) E^{n+1} = (1 + d- * P) E^n
  P  = Px + Py
  Px = Lx + (1/2) k0^2 (n^2 - n0^2)
  Py = Ly + (1/2) k0^2 (n^2 - n0^2)
  (x か y が 1 セルなら、もう一方に全部を割り振る)

  近軸      : d± = ±i dz/(4 k0 n0)
  Pade(1,1) : d± = (1 ± i k0 n0 dz)/(4 k0^2 n0^2)
              (∂E/∂z = -i k0 n0 [(X/2)/(1+X/4)] E, X = P/(k0 n0)^2
               の Crank-Nicolson 離散化)

ADI 分離:
  T = (1 + d- Py) E      (陽的 y)
  E = (1 + d- Px) T      (陽的 x)
  (1 + d+ Px) E = E      (陰的 x : 行毎の三重対角)
  (1 + d+ Py) E = E      (陰的 y : 列毎の三重対角)

  この分離の誤差は (d+^2 - d-^2) Px Py。近軸は d+ = -d- なので 0 だが、
  Pade(1,1) では i dz/(4 k0^3 n0^3) Px Py が残り、dz を細かくしても消えない
  (√(1+X+Y) の交差項 -XY/4 が抜けることに相当する)。wideangle = 2 では
  分離せずに (1 + d+ P) E' = (1 + d- P) E をそのまま解く (unsplit_step)。

半ベクトル (Stern) 差分 : 偏波方向の 2 階微分を
  d/dx[(1/n^2) d(n^2 E)/dx]_i
  = [a_i E_{i-1} + b_i E_i + c_i E_{i+1}] / dx^2
  a_i = 2 n^2_{i-1}/(n^2_i + n^2_{i-1})
  c_i = 2 n^2_{i+1}/(n^2_i + n^2_{i+1})
  b_i = -[2 n^2_i/(n^2_i + n^2_{i-1}) + 2 n^2_i/(n^2_i + n^2_{i+1})]
で置き換える (重みには n^2 の実部を使用)。均一媒質では標準の
ラプラシアン (1, -2, 1) に一致する。境界は Dirichlet (領域外 E = 0)。
1 セルしかない方向は一様とみなし、微分を 0 とする。
*/

#include <complex>
#include <cstdlib>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "bpm/wabpm.h"

typedef std::complex<double> cplx;

// 屈折率の項を Px に割り振る割合 (Py は残り)。1 セルしかない方向には割り振らず、もう一方にまとめる。
// 2 次元の計算では Px Py = 0 になり、Pade(1,1) でも分離の誤差が残らない
static inline double share_x(const wabpm_params *W)
{
	return (W->Ny == 1) ? 1.0 : (W->Nx == 1) ? 0.0 : 0.5;
}

// 差分の係数 1/h^2。1 セルしかない方向は一様 (微分 = 0) とみなす。近軸カーネルと同じ扱いで、
// 領域外 E = 0 や PML をそのまま適用すると、スラブの実効屈折率がセルの幅で変わり、無損失でも減衰する
static inline double inv_h2(long N, double h)
{
	return (N > 1) ? (1.0 / (h * h)) : 0.0;
}

// Yee 格子 (W->yee = 1) の偏波方向の差分。電界の成分 u (x 偏波なら Ex) を i - 1/2 の面に置き、
//   d/dx[(1/n^2) d(e u)/dx]_{i-1/2} = [D_i - D_{i-1}] / dx,  D_i = (e_{i+1/2} u_{i+1/2} - e_{i-1/2} u_{i-1/2}) / (n^2_i dx)
// とする。面の比誘電率 e は両側のセルの調和平均 (面に垂直な電界では n^2 E が連続)。
// D はセル中心の値なので、界が不連続になる所をまたいだ差分や平均が現れない。同じ点に Ex, Ey を置く
// 従来の式は、高コントラストの曲面で格子を細かくしても厳密解に収束しない。
// 始端 (idx = 0) の面は領域の端 (鏡像面) そのものに当たる : 対称 (sym = 1) では u_{-1} = u_{1}、反対称 (sym = 2) と
// 対称境界なし (sym = 0。終端の外側の面と同じく 0 にしないと領域が左右対称にならず、縮退した偏波が傾く) では u_0 = 0
// (その行と列を切り離し、固有値が導波域に入らないように対角を負にする)
static const int YEE = 2;   // polx / poly に YEE + sym を入れて Yee 格子の差分を指定する

static inline cplx face_eps(const cplx *n2, long i, long stride, long idx)
{
	if (idx == 0) return n2[i];
	return 2.0 * n2[i - stride] * n2[i] / (n2[i - stride] + n2[i]);
}

static inline void stencil_yee(int sym, const cplx *n2, long i, long stride, long idx, long num,
                               const cplx *gm, const cplx *gp, cplx *a, cplx *b, cplx *c)
{
	if ((sym != 1) && (idx == 0)) {
		*a = *c = 0.0;
		*b = -4.0;
		return;
	}
	const cplx np = n2[i], nm = (idx > 0) ? n2[i - stride] : np;   // 面の両側のセル
	const cplx e = face_eps(n2, i, stride, idx);
	cplx wa  = (idx > 0) ? (face_eps(n2, i - stride, stride, idx - 1) / nm) : cplx(0.0);
	cplx wbm = -e / nm, wbp = -e / np;
	cplx wc  = (idx < num - 1) ? (face_eps(n2, i + stride, stride, idx + 1) / np) : cplx(0.0);
	if ((sym != 1) && (idx == 1)) wa = 0.0;
	if (gm != NULL) {
		// 面 i の左右のセル中心の伸長係数 : gp[i-1] = 1/(s(cent[i-1]) s(node[i])), gm[i] = 1/(s(cent[i]) s(node[i]))
		const cplx g1 = (idx > 0) ? gp[idx - 1] : gm[0], g2 = gm[idx];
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

// 偏波方向の差分の種類 : 従来の Stern か、Yee 格子 (対称境界の種類つき) か
static inline int pol_kind(const wabpm_params *W, int pol_dir, int sym)
{
	return (pol_dir && W->yee) ? (YEE + sym) : pol_dir;
}

// 点 (ix, iy) の電界成分に掛かる比誘電率 : Yee 格子では面の値、従来の格子ではセルの値
static inline cplx eps_at(int polx, int poly, const cplx *n2, long ix, long iy, long Nx)
{
	const long i = ix + iy * Nx;
	if (polx >= YEE) return face_eps(n2, i, 1, ix);
	if (poly >= YEE) return face_eps(n2, i, Nx, iy);
	return n2[i];
}

// 偏波方向のステンシル重み (pol_dir = 1 なら Stern, 0 なら標準, YEE 以上なら Yee 格子)
//
// 対角項 b は「-側の面の寄与 bm」と「+側の面の寄与 bp」に分けて持つ。
// PML (複素座標伸長) 使用時は面ごとに異なる係数 gm/gp を掛けるため、
// b をまとめてしまうと PML を適用できない。
//   標準  : a = 1, bm = bp = -1, c = 1       (合計 b = -2)
//   Stern : a = 2nm/(nc+nm), bm = -2nc/(nc+nm), c = 2np/(nc+np), bp = -2nc/(nc+np)
// gm/gp が NULL のときは従来と同じ実数係数になる。
static inline void stencil(int pol_dir, const cplx *n2, long i, long stride, long idx, long num,
                           const cplx *gm, const cplx *gp,
                           cplx *a, cplx *b, cplx *c)
{
	if (pol_dir >= YEE) {
		stencil_yee(pol_dir - YEE, n2, i, stride, idx, num, gm, gp, a, b, c);
		return;
	}
	double wa, wbm, wbp, wc;
	if (pol_dir) {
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

// 完全ベクトルの Ey 用パラメータ : 対称境界のパリティだけが Ex と逆になる
static wabpm_params ey_params(const wabpm_params *W)
{
	wabpm_params Wy = *W;
	Wy.symx = wabpm_flip_sym(W->symx);
	Wy.symy = wabpm_flip_sym(W->symy);
	return Wy;
}

// ADI の陽的部分 : E = (1 + dm*Px)(1 + dm*Py) E (T は Nx*Ny の作業領域)
//   polx / poly : x / y 方向の 2 階微分に Stern 差分を使うか
static void adi_explicit(const wabpm_params *W, int polx, int poly,
                         cplx *E, const cplx *n2, cplx dm, cplx *T)
{
	const long Nx = W->Nx;
	const long Ny = W->Ny;
	const double idx2 = inv_h2(W->Nx, W->dx);
	const double idy2 = inv_h2(W->Ny, W->dy);
	const double vx = share_x(W), vy = 1.0 - vx;
	const double k0 = W->k0;
	const double n02 = W->n0 * W->n0;
	// 対称境界 : ix=0 / iy=0 の手前 (半セル外) に鏡像面。E[-1] = sgn*E[0]
	const int    hasSx = (W->symx != 0), hasSy = (W->symy != 0);
	const double sgnx = (W->symx == 2) ? -1.0 : 1.0;
	const double sgny = (W->symy == 2) ? -1.0 : 1.0;
	polx = pol_kind(W, polx, W->symx);
	poly = pol_kind(W, poly, W->symy);

	// 陽的 y : T = (1 + dm*Py) E
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (long iy = 0; iy < Ny; iy++) {
		for (long ix = 0; ix < Nx; ix++) {
			const long i = ix + iy * Nx;
			cplx a, b, c;
			stencil(poly, n2, i, Nx, iy, Ny, W->gym, W->gyp, &a, &b, &c);
			cplx lap = b * E[i];
			if (iy > 0)      lap += a * E[i - Nx];
			else if (hasSy)  lap += (a * sgny) * E[i];   // 鏡像セル
			if (iy < Ny - 1) lap += c * E[i + Nx];
			const cplx V2 = vy * k0 * k0 * (eps_at(polx, poly, n2, ix, iy, Nx) - n02);
			T[i] = E[i] + dm * (lap * idy2 + V2 * E[i]);
		}
	}

	// 陽的 x : E = (1 + dm*Px) T
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (long iy = 0; iy < Ny; iy++) {
		for (long ix = 0; ix < Nx; ix++) {
			const long i = ix + iy * Nx;
			cplx a, b, c;
			stencil(polx, n2, i, 1, ix, Nx, W->gxm, W->gxp, &a, &b, &c);
			cplx lap = b * T[i];
			if (ix > 0)      lap += a * T[i - 1];
			else if (hasSx)  lap += (a * sgnx) * T[i];   // 鏡像セル
			if (ix < Nx - 1) lap += c * T[i + 1];
			const cplx V2 = vx * k0 * k0 * (eps_at(polx, poly, n2, ix, iy, Nx) - n02);
			E[i] = T[i] + dm * (lap * idx2 + V2 * T[i]);
		}
	}
}

// ADI の陰的部分 : (1 + dp*Py)(1 + dp*Px) E' = E を解く (E を上書き)
static void adi_implicit(const wabpm_params *W, int polx, int poly,
                         cplx *E, const cplx *n2, cplx dp)
{
	const long Nx = W->Nx;
	const long Ny = W->Ny;
	const double idx2 = inv_h2(W->Nx, W->dx);
	const double idy2 = inv_h2(W->Ny, W->dy);
	const double vx = share_x(W), vy = 1.0 - vx;
	const double k0 = W->k0;
	const double n02 = W->n0 * W->n0;
	const int    hasSx = (W->symx != 0), hasSy = (W->symy != 0);
	const double sgnx = (W->symx == 2) ? -1.0 : 1.0;
	const double sgny = (W->symy == 2) ? -1.0 : 1.0;
	polx = pol_kind(W, polx, W->symx);
	poly = pol_kind(W, poly, W->symy);

	// 陰的 x : (1 + dp*Px) E' = E を行毎に Thomas 法で解く
#ifdef _OPENMP
#pragma omp parallel
#endif
	{
		cplx *cw = new cplx[Nx > Ny ? Nx : Ny];  // 前進消去した上対角
#ifdef _OPENMP
#pragma omp for
#endif
		for (long iy = 0; iy < Ny; iy++) {
			cplx *e = &E[iy * Nx];
			for (long ix = 0; ix < Nx; ix++) {
				const long i = ix + iy * Nx;
				cplx a, b, c;
				stencil(polx, n2, i, 1, ix, Nx, W->gxm, W->gxp, &a, &b, &c);
				const cplx V2 = vx * k0 * k0 * (eps_at(polx, poly, n2, ix, iy, Nx) - n02);
				const cplx sub  = dp * (a * idx2);
				cplx       diag = 1.0 + dp * (b * idx2 + V2);
				const cplx sup  = dp * (c * idx2);
				if (ix > 0) {
					// cw / e の前要素は対角で正規化済み (c', r')
					diag  -= sub * cw[ix - 1];
					e[ix] -= sub * e[ix - 1];
				}
				else if (hasSx) {
					diag += sub * sgnx;   // E[-1] = sgn*E[0] を対角へ畳み込む
				}
				cw[ix] = sup / diag;
				e[ix] /= diag;
			}
			for (long ix = Nx - 2; ix >= 0; ix--) {
				e[ix] -= cw[ix] * e[ix + 1];
			}
		}

		// 陰的 y : (1 + dp*Py) E' = E を列毎に Thomas 法で解く
#ifdef _OPENMP
#pragma omp for
#endif
		for (long ix = 0; ix < Nx; ix++) {
			for (long iy = 0; iy < Ny; iy++) {
				const long i = ix + iy * Nx;
				cplx a, b, c;
				stencil(poly, n2, i, Nx, iy, Ny, W->gym, W->gyp, &a, &b, &c);
				const cplx V2 = vy * k0 * k0 * (eps_at(polx, poly, n2, ix, iy, Nx) - n02);
				const cplx sub  = dp * (a * idy2);
				cplx       diag = 1.0 + dp * (b * idy2 + V2);
				const cplx sup  = dp * (c * idy2);
				if (iy > 0) {
					// cw / E の前要素は対角で正規化済み (c', r')
					diag -= sub * cw[iy - 1];
					E[i] -= sub * E[i - Nx];
				}
				else if (hasSy) {
					diag += sub * sgny;   // E[-1] = sgn*E[0] を対角へ畳み込む
				}
				cw[iy] = sup / diag;
				E[i] /= diag;
			}
			for (long iy = Ny - 2; iy >= 0; iy--) {
				E[ix + iy * Nx] -= cw[iy] * E[ix + (iy + 1) * Nx];
			}
		}

		delete[] cw;
	}
}

// ADI 1 ステップ (共通カーネル) : (1 + dp*P) E' = (1 + dm*P) E を解く
static void adi_step(const wabpm_params *W, cplx *E, const cplx *n2, cplx dp, cplx dm)
{
	const int polx = (W->pol == 1);
	const int poly = (W->pol == 2);
	cplx *T = new cplx[(size_t)W->Nx * W->Ny];
	adi_explicit(W, polx, poly, E, n2, dm, T);
	adi_implicit(W, polx, poly, E, n2, dp);
	delete[] T;
}

// 1 ステップの係数 d+ / d-
//
// W->damp = β > 0 のときは両方に iβ/(8 k0² n0²) を足す。dz -> 0 で
//   ∂E/∂z = -i k0 n0 R(X) E,  R(X) = (X/2)/(1 + (w + iβ/2) X/4)   (w = 0 近軸, 1 広角)
// となり Im R = -(β X²/16)/|1 + (w + iβ/2) X/4|² <= 0、すなわち成分 X が減衰する。
// 導波・小角成分 (|X| << 1) の減衰は X² に比例して小さく、エバネッセント成分
// (X < -1) は強く減衰する。近軸 / Pade(1,1) は本来減衰するエバネッセント成分を
// 振幅 1 のまま運ぶため、半ベクトル / 完全ベクトルの演算子がそこに持つ複素固有値が
// そのまま成長モードになる。それを止めるための係数 (虚軸伝搬では使わない)。
static void step_coef(const wabpm_params *W, cplx *dp, cplx *dm)
{
	const double k0 = W->k0;
	const double n0 = W->n0;
	const double b = 0.5 * W->damp;
	if (W->wideangle) {
		*dp = cplx(1.0,  k0 * n0 * W->dz + b) / (4 * k0 * k0 * n0 * n0);
		*dm = cplx(1.0, -k0 * n0 * W->dz + b) / (4 * k0 * k0 * n0 * n0);
	}
	else {
		const double c = b / (4 * k0 * k0 * n0 * n0);
		*dp = cplx(0.0,  W->dz / (4 * k0 * n0) + c);
		*dm = cplx(0.0, -W->dz / (4 * k0 * n0) + c);
	}
}

static int unsplit_step(const wabpm_params *W, int fv, cplx *Ex, cplx *Ey,
                        const cplx *n2, cplx dp, cplx dm);

// 減衰 (damp > 0) 付きの近軸 1 ステップ : 増分形の ADI
//
//   (1 + d+ Px)(1 + d+ Py)(E' - E) = (d- - d+) P E
//
// 通常の積の形 (adi_step) は分離誤差 (d+² - d-²) Px Py を持ち、減衰を入れると
// これが 0 でなくなって、P E = 0 の導波モードまで減衰してしまう (高コントラストでは
// Px E と Py E が個別に大きい)。増分形では P E = 0 なら厳密に E' = E。
// 安定性 : d+ = i s, s = δ + c (δ = dz/(4k0n0), c = 減衰) とすると、実固有値
// px, py (p = px + py, q = px py) に対する増幅率は
//   ((1 - s²q)² + (c - δ)² p²) / ((1 - s²q)² + (c + δ)² p²) <= 1  (無条件安定)
// c = 0 では積の形と数学的に同じ (丸めを変えないため damp = 0 では使わない)。
static void delta_step(const wabpm_params *W, cplx *E, const cplx *n2, cplx dp, cplx dm)
{
	const long N = (long)W->Nx * W->Ny;
	cplx *R = new cplx[N];
	wabpm_apply_P(W, E, n2, R);
	for (long i = 0; i < N; i++) R[i] *= (dm - dp);
	adi_implicit(W, (W->pol == 1), (W->pol == 2), R, n2, dp);
	for (long i = 0; i < N; i++) E[i] += R[i];
	delete[] R;
}

static int fv_delta_step(const wabpm_params *W, cplx *Ex, cplx *Ey, const cplx *n2, cplx dp, cplx dm);

int wabpm_step(const wabpm_params *W, cplx *E, const cplx *n2)
{
	cplx dp, dm;
	step_coef(W, &dp, &dm);
	if (W->wideangle == 2) return unsplit_step(W, 0, E, NULL, n2, dp, dm);
	if (!W->wideangle && (W->damp > 0)) delta_step(W, E, n2, dp, dm);
	else                                adi_step(W, E, n2, dp, dm);
	return 1;
}

void wabpm_imagdist_step_be(const wabpm_params *W, cplx *E, const cplx *n2)
{
	// 後退オイラー : (1 - a Px)(1 - a Py) E' = E (陽的部分なし = dm = 0)
	const double a = W->dz / (4 * W->k0 * W->n0);
	adi_step(W, E, n2, cplx(-a, 0.0), cplx(0.0, 0.0));
}

// 対角ブロックの演算子 P = Lx + Ly + k0^2(n^2 - n0^2) の適用 (polx/poly は Stern の有無)
static void apply_diag(const wabpm_params *W, int polx, int poly,
                       const cplx *E, const cplx *n2, cplx *out)
{
	const long Nx = W->Nx;
	const long Ny = W->Ny;
	const double idx2 = inv_h2(W->Nx, W->dx);
	const double idy2 = inv_h2(W->Ny, W->dy);
	const double k0 = W->k0;
	const double n02 = W->n0 * W->n0;
	const int    hasSx = (W->symx != 0), hasSy = (W->symy != 0);
	const double sgnx = (W->symx == 2) ? -1.0 : 1.0;
	const double sgny = (W->symy == 2) ? -1.0 : 1.0;
	polx = pol_kind(W, polx, W->symx);
	poly = pol_kind(W, poly, W->symy);

#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (long iy = 0; iy < Ny; iy++) {
		for (long ix = 0; ix < Nx; ix++) {
			const long i = ix + iy * Nx;
			cplx a, b, c;
			stencil(polx, n2, i, 1, ix, Nx, W->gxm, W->gxp, &a, &b, &c);
			cplx lapx = b * E[i];
			if (ix > 0)      lapx += a * E[i - 1];
			else if (hasSx)  lapx += (a * sgnx) * E[i];
			if (ix < Nx - 1) lapx += c * E[i + 1];
			stencil(poly, n2, i, Nx, iy, Ny, W->gym, W->gyp, &a, &b, &c);
			cplx lapy = b * E[i];
			if (iy > 0)      lapy += a * E[i - Nx];
			else if (hasSy)  lapy += (a * sgny) * E[i];
			if (iy < Ny - 1) lapy += c * E[i + Nx];
			out[i] = lapx * idx2 + lapy * idy2 + k0 * k0 * (eps_at(polx, poly, n2, ix, iy, Nx) - n02) * E[i];
		}
	}
}

void wabpm_apply_P(const wabpm_params *W, const cplx *E, const cplx *n2, cplx *out)
{
	apply_diag(W, (W->pol == 1), (W->pol == 2), E, n2, out);
}

// ===================================================================
// 完全ベクトル BPM (pol = WABPM_POL_FULL)
//
//   d/dz [Ex; Ey] = (-i/(2 k0 n0)) [[Pxx, Pxy], [Pyx, Pyy]] [Ex; Ey]
//   Pxx Ex = d/dx[(1/n^2) d(n^2 Ex)/dx] + d2Ex/dy2 + k0^2(n^2 - n0^2) Ex
//   Pyy Ey = d2Ey/dx2 + d/dy[(1/n^2) d(n^2 Ey)/dy] + k0^2(n^2 - n0^2) Ey
//   Pxy Ey = d/dx[(1/n^2) d(n^2 Ey)/dy] - d2Ey/dxdy
//   Pyx Ex = d/dy[(1/n^2) d(n^2 Ex)/dx] - d2Ex/dydx
// (横方向のベクトル波動方程式 ∇²E + k²n²E + ∇(E·∇ln n²) = 0 の x, y 成分)
//
// 対角ブロック Pxx / Pyy は半ベクトル (Stern) と同じ演算子で、従来の ADI で解く。
// 交差項 C = [[0, Pxy], [Pyx, 0]] は中心差分 (4 隅の点) で離散化する:
//   Pxy Ey|ij = Σ_{sx,sy=±1} sx sy (n²_{i+sx,j+sy}/n²_{i+sx,j} - 1) Ey_{i+sx,j+sy} / (4 dx dy)
//   Pyx Ex|ij = Σ_{sx,sy=±1} sx sy (n²_{i+sx,j+sy}/n²_{i,j+sy} - 1) Ex_{i+sx,j+sy} / (4 dx dy)
// 一様媒質では係数が厳密に 0 になり、Ex / Ey は独立なスカラー伝搬に帰着する。
//
// 時間積分は (1 + dp(D + C)) E' = (1 + dm(D + C)) E を
//   (1 + dp D) E'^{k+1} = (1 + dm D) E + dm C E - dp C E'^k
// の不動点反復で解く (左辺の (1 + dp D) は従来の ADI 分解)。収束すれば
// 交差項を含めた Crank-Nicolson (広角では Pade(1,1)) と同じ離散式になる。
// 交差項は屈折率が x, y 両方向に変化する所 (コアの角・円周) にしか無く小さいため
// 反復は数回で収束する。
//
// 対称境界 (symx/symy) は Ex のパリティで、Ey は逆のパリティになる (Pxy, Pyx が
// ∂x∂y 型のため)。交差項の隅の点が鏡像側に出たら、折り返した点の値に符号を掛ける。
// PML の伸長係数は対角ブロックにのみ掛ける
// (交差項は n が一様な PML 層内では 0)。重みは n^2 の実部を使う (Stern と同じ)。
// ===================================================================

// Yee 格子の交差項。D (上の stencil_yee) のうち相手の成分による分と d2/dxdy の差を、セル中心で
//   Dy_ij = [(e_{j+1/2}/n²_ij - 1) Ey_{j+1/2} - (e_{j-1/2}/n²_ij - 1) Ey_{j-1/2}]     (Dx も同様)
// と求め、Pxy Ey = (Dy_i - Dy_{i-1})/(dx dy), Pyx Ex = (Dx_j - Dx_{j-1})/(dx dy) とする。
// 鏡像面では Dy は x 方向に Ey と同じパリティ、Dx は y 方向に Ex と同じパリティを持つ
static void apply_cross_yee(const wabpm_params *W, const cplx *n2,
                            const cplx *Ex, const cplx *Ey, cplx *cx, cplx *cy)
{
	const long Nx = W->Nx;
	const long Ny = W->Ny;
	const double s = 1.0 / (W->dx * W->dy);
	const double fx = (W->symx == 1) ? 2 : 0;   // 始端の行 : Dy_0 - Dy_{-1} = fx Dy_0
	const double fy = (W->symy == 2) ? 2 : 0;   // Dx_0 - Dx_{-1} = fy Dx_0
	auto div = [&](const cplx *u, long ix, long iy, long stride, long idx, long num) {
		const long i = ix + iy * Nx;
		cplx d = -(face_eps(n2, i, stride, idx) / n2[i] - 1.0) * u[i];
		if (idx < num - 1) d += (face_eps(n2, i + stride, stride, idx + 1) / n2[i] - 1.0) * u[i + stride];
		return d;
	};
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (long iy = 0; iy < Ny; iy++) {
		for (long ix = 0; ix < Nx; ix++) {
			const long i = ix + iy * Nx;
			const cplx dy = div(Ey, ix, iy, Nx, iy, Ny), dx = div(Ex, ix, iy, 1, ix, Nx);
			cx[i] = s * ((ix > 0) ? (dy - div(Ey, ix - 1, iy, Nx, iy, Ny)) : (fx * dy));
			cy[i] = s * ((iy > 0) ? (dx - div(Ex, ix, iy - 1, 1, ix, Nx)) : (fy * dx));
		}
	}
}

// 交差項 cx = Pxy Ey, cy = Pyx Ex
static void apply_cross(const wabpm_params *W, const cplx *n2,
                        const cplx *Ex, const cplx *Ey, cplx *cx, cplx *cy)
{
	if (W->yee) {
		apply_cross_yee(W, n2, Ex, Ey, cx, cy);
		return;
	}
	const long Nx = W->Nx;
	const long Ny = W->Ny;
	const double s = 1.0 / (4 * W->dx * W->dy);
	const double sgnx = (W->symx == 2) ? -1.0 : 1.0;   // Ex のパリティ (Ey は逆符号)
	const double sgny = (W->symy == 2) ? -1.0 : 1.0;

#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (long iy = 0; iy < Ny; iy++) {
		for (long ix = 0; ix < Nx; ix++) {
			const long i = ix + iy * Nx;
			cplx ax = 0, ay = 0;
			for (int sx = -1; sx <= 1; sx += 2) {
				long jx = ix + sx;
				double mx = 1, my0 = 1;      // 鏡像点での Ex / Ey の符号
				if ((jx < 0) && W->symx) { jx = 0; mx = sgnx; my0 = -sgnx; }
				if ((jx < 0) || (jx >= Nx)) continue;
				for (int sy = -1; sy <= 1; sy += 2) {
					long jy = iy + sy;
					double gx = mx, gy = my0;
					if ((jy < 0) && W->symy) { jy = 0; gx *= sgny; gy *= -sgny; }
					if ((jy < 0) || (jy >= Ny)) continue;
					const long   k   = jx + jy * Nx;           // 隅の点
					const double nk  = n2[k].real();
					const double wxy = nk / n2[jx + iy * Nx].real() - 1.0;  // /n²_{i+sx,j}
					const double wyx = nk / n2[ix + jy * Nx].real() - 1.0;  // /n²_{i,j+sy}
					const double sg  = (double)(sx * sy);
					ax += (sg * gy * wxy) * Ey[k];
					ay += (sg * gx * wyx) * Ex[k];
				}
			}
			cx[i] = ax * s;
			cy[i] = ay * s;
		}
	}
}

// 交差項が存在するか。係数 n²_k/n²_l - 1 は隣接点で n² が異なると 0 でなくなる
// (x のみに変化するスラブでも、界が y に変化すれば Pyx Ex = (∂y Ex)(∂x ln n²) が残る)
// ため、Re(n²) が全点で等しい一様媒質のときだけ 0 になる。
static int has_cross(const wabpm_params *W, const cplx *n2)
{
	const long N = (long)W->Nx * W->Ny;
	const double r0 = n2[0].real();
	for (long i = 1; i < N; i++) {
		if (n2[i].real() != r0) return 1;
		if (W->yee && (n2[i].imag() != n2[0].imag())) return 1;   // Yee 格子の重みは複素数
	}
	return 0;
}

static cplx dot(long Nx, long rows, const cplx *a, const cplx *b);

// 交差項の不動点反復が収束しないとき (屈折率差が大きく、広角や dz が大きい場合) の解法。
//   (M + d+ C) x = R   (M は対角ブロックの ADI 分解、C は交差項。R, x は [Ex, Ey] を続けた 2N 要素)
// を M^-1 を右前処理にした BiCGSTAB で解く。(M + d+ C) M^-1 = 1 + d+ C M^-1 なので M 自体を掛ける計算は要らない。
// 判定と破綻時の扱いは unsplit_step と同じ。戻り値は先に行った不動点反復 (base 回) との合計の反復回数
// (収束しなければ負で、残差が最小の値を返す)
static int fv_krylov(const wabpm_params *W, const cplx *n2, cplx dp, const cplx *R, cplx *x, int base)
{
	const wabpm_params Wy = ey_params(W);
	const long N = (long)W->Nx * W->Ny, M = 2 * N, Nx = W->Nx, rows = 2 * (long)W->Ny;
	const int    maxit = 1000;
	const double tol2  = 1e-20;   // 相対残差 1e-10 の 2 乗
	cplx *buf = new cplx[(size_t)M * 9];
	cplx *r = buf,         *r0 = buf + M,     *p = buf + 2 * M, *v = buf + 3 * M, *t = buf + 4 * M;
	cplx *y = buf + 5 * M, *z  = buf + 6 * M, *c = buf + 7 * M, *best = buf + 8 * M;

	// y = M^-1 q, out = q + dp C y
	auto apply = [&](const cplx *q, cplx *yy, cplx *out) {
		for (long i = 0; i < M; i++) yy[i] = q[i];
		adi_implicit(W, 1, 0, yy, n2, dp);
		adi_implicit(&Wy, 0, 1, yy + N, n2, dp);
		apply_cross(W, n2, yy, yy + N, c, c + N);
		for (long i = 0; i < M; i++) out[i] = q[i] + dp * c[i];
	};

	const double bn = dot(Nx, rows, R, R).real();
	for (long i = 0; i < M; i++) {
		x[i] = best[i] = 0;
		r[i] = R[i];
	}
	int it = 0, ok = (bn <= 0), restart = 1;
	double rbest = bn;
	cplx rho = 1, alpha = 1, omega = 1;
	while (!ok && (it < maxit)) {
		it++;
		if (restart) {
			for (long i = 0; i < M; i++) r0[i] = p[i] = r[i];
			rho = dot(Nx, rows, r0, r);
			restart = 0;
		}
		apply(p, y, v);
		const cplx r0v = dot(Nx, rows, r0, v);
		if (std::abs(r0v) == 0) break;
		alpha = rho / r0v;
		for (long i = 0; i < M; i++) {
			x[i] += alpha * y[i];
			r[i] -= alpha * v[i];
		}
		if (dot(Nx, rows, r, r).real() <= tol2 * bn) { ok = 1; break; }
		apply(r, z, t);
		const double tt = dot(Nx, rows, t, t).real();
		if (tt == 0) break;
		omega = dot(Nx, rows, t, r) / tt;
		for (long i = 0; i < M; i++) {
			x[i] += omega * z[i];
			r[i] -= omega * t[i];
		}
		const double rn = dot(Nx, rows, r, r).real();
		if (rn <= tol2 * bn) { ok = 1; break; }
		if (!(rn < 1e6 * bn)) break;   // 発散・NaN
		if (rn < rbest) {
			rbest = rn;
			for (long i = 0; i < M; i++) best[i] = x[i];
		}
		const cplx rho1 = dot(Nx, rows, r0, r);
		if ((std::norm(rho1) <= 1e-28 * rn * dot(Nx, rows, r0, r0).real()) || (std::abs(omega) == 0)) {
			restart = 1;
			continue;
		}
		const cplx beta = (rho1 / rho) * (alpha / omega);
		rho = rho1;
		for (long i = 0; i < M; i++) p[i] = r[i] + beta * (p[i] - omega * v[i]);
	}
	if (!ok) for (long i = 0; i < M; i++) x[i] = best[i];
	delete[] buf;
	return ok ? (base + it) : -(base + it);
}

static int fv_adi(const wabpm_params *W, cplx *Ex, cplx *Ey, const cplx *n2, cplx dp, cplx dm)
{
	const wabpm_params Wy = ey_params(W);
	const size_t N = (size_t)W->Nx * W->Ny;
	cplx *T  = new cplx[N];
	cplx *Rx = new cplx[N];
	cplx *Ry = new cplx[N];

	// 右辺の対角部分 (1 + dm D) E
	for (size_t i = 0; i < N; i++) { Rx[i] = Ex[i]; Ry[i] = Ey[i]; }
	if (dm != cplx(0.0, 0.0)) {
		adi_explicit(W, 1, 0, Rx, n2, dm, T);
		adi_explicit(&Wy, 0, 1, Ry, n2, dm, T);
	}

	if (!has_cross(W, n2)) {
		// 交差項なし : Ex は Pxx, Ey は Pyy の半ベクトル伝搬そのもの
		adi_implicit(W, 1, 0, Rx, n2, dp);
		adi_implicit(&Wy, 0, 1, Ry, n2, dp);
		for (size_t i = 0; i < N; i++) { Ex[i] = Rx[i]; Ey[i] = Ry[i]; }
		delete[] T; delete[] Rx; delete[] Ry;
		return 1;
	}

	cplx *cx = new cplx[N];
	cplx *cy = new cplx[N];
	cplx *Nxf = new cplx[N];
	cplx *Nyf = new cplx[N];

	// 右辺の交差項 dm C E
	if (dm != cplx(0.0, 0.0)) {
		apply_cross(W, n2, Ex, Ey, cx, cy);
		for (size_t i = 0; i < N; i++) { Rx[i] += dm * cx[i]; Ry[i] += dm * cy[i]; }
	}

	// 不動点反復 (初期推定 E'^0 = E)
	const int    maxit = 50;
	const double tol2  = 1e-24;   // 相対変化 1e-12 (倍精度の丸め近傍)
	int it;
	for (it = 1; it <= maxit; it++) {
		apply_cross(W, n2, Ex, Ey, cx, cy);
		for (size_t i = 0; i < N; i++) {
			Nxf[i] = Rx[i] - dp * cx[i];
			Nyf[i] = Ry[i] - dp * cy[i];
		}
		adi_implicit(W, 1, 0, Nxf, n2, dp);
		adi_implicit(&Wy, 0, 1, Nyf, n2, dp);
		double dif = 0, nrm = 0;
		for (size_t i = 0; i < N; i++) {
			dif += std::norm(Nxf[i] - Ex[i]) + std::norm(Nyf[i] - Ey[i]);
			nrm += std::norm(Nxf[i]) + std::norm(Nyf[i]);
			Ex[i] = Nxf[i];
			Ey[i] = Nyf[i];
		}
		if (dif <= tol2 * nrm) break;
	}
	int ret = it;
	if (it > maxit) {   // 収束しない : 発散した値を次のステップに渡さず、BiCGSTAB で解き直す
		std::vector<cplx> R(2 * N), x(2 * N);
		for (size_t i = 0; i < N; i++) { R[i] = Rx[i]; R[N + i] = Ry[i]; }
		ret = fv_krylov(W, n2, dp, R.data(), x.data(), maxit);
		for (size_t i = 0; i < N; i++) { Ex[i] = x[i]; Ey[i] = x[N + i]; }
	}

	delete[] T; delete[] Rx; delete[] Ry;
	delete[] cx; delete[] cy; delete[] Nxf; delete[] Nyf;
	return ret;
}

int wabpm_fv_step(const wabpm_params *W, cplx *Ex, cplx *Ey, const cplx *n2)
{
	cplx dp, dm;
	step_coef(W, &dp, &dm);
	if (W->wideangle == 2) return unsplit_step(W, 1, Ex, Ey, n2, dp, dm);
	if (!W->wideangle && (W->damp > 0)) return fv_delta_step(W, Ex, Ey, n2, dp, dm);
	return fv_adi(W, Ex, Ey, n2, dp, dm);
}

// delta_step の完全ベクトル版。増分 F = E' - E について
//   (1 + d+ D) F^{k+1} = (d- - d+)(D + C) E - d+ C F^k   (D の逆は ADI 分解)
// を不動点反復で解く (初期値 F = 0)。戻り値は反復回数 (収束しなければ負)
static int fv_delta_step(const wabpm_params *W, cplx *Ex, cplx *Ey, const cplx *n2, cplx dp, cplx dm)
{
	const wabpm_params Wy = ey_params(W);
	const long N = (long)W->Nx * W->Ny;
	const int  maxit = 50;
	const double tol2 = 1e-24;   // 電界に対する相対変化 1e-12 (fv_adi と同じ)
	cplx *buf = new cplx[(size_t)N * 8]();
	cplx *Rx = buf,         *Ry = buf + N,     *Fx = buf + 2 * N, *Fy = buf + 3 * N;
	cplx *cx = buf + 4 * N, *cy = buf + 5 * N, *Gx = buf + 6 * N, *Gy = buf + 7 * N;

	wabpm_fv_apply_P(W, Ex, Ey, n2, Rx, Ry);
	double nrm = 0;
	for (long i = 0; i < N; i++) {
		Rx[i] *= (dm - dp);
		Ry[i] *= (dm - dp);
		nrm += std::norm(Ex[i]) + std::norm(Ey[i]);
	}
	int it;
	for (it = 1; it <= maxit; it++) {
		apply_cross(W, n2, Fx, Fy, cx, cy);
		for (long i = 0; i < N; i++) {
			Gx[i] = Rx[i] - dp * cx[i];
			Gy[i] = Ry[i] - dp * cy[i];
		}
		adi_implicit(W, 1, 0, Gx, n2, dp);
		adi_implicit(&Wy, 0, 1, Gy, n2, dp);
		double dif = 0;
		for (long i = 0; i < N; i++) {
			dif += std::norm(Gx[i] - Fx[i]) + std::norm(Gy[i] - Fy[i]);
			Fx[i] = Gx[i];
			Fy[i] = Gy[i];
		}
		if (dif <= tol2 * nrm) break;
	}
	const int ret = (it <= maxit) ? it : fv_krylov(W, n2, dp, Rx, Fx, maxit);   // Rx, Ry と Fx, Fy は続きの領域
	for (long i = 0; i < N; i++) {
		Ex[i] += Fx[i];
		Ey[i] += Fy[i];
	}
	delete[] buf;
	return ret;
}

void wabpm_fv_apply_P(const wabpm_params *W, const cplx *Ex, const cplx *Ey,
                      const cplx *n2, cplx *outx, cplx *outy)
{
	const wabpm_params Wy = ey_params(W);
	const size_t N = (size_t)W->Nx * W->Ny;
	cplx *cx = new cplx[N];
	cplx *cy = new cplx[N];
	apply_diag(W, 1, 0, Ex, n2, outx);
	apply_diag(&Wy, 0, 1, Ey, n2, outy);
	apply_cross(W, n2, Ex, Ey, cx, cy);
	for (size_t i = 0; i < N; i++) {
		outx[i] += cx[i];
		outy[i] += cy[i];
	}
	delete[] cx;
	delete[] cy;
}

// ===================================================================
// 分離しない Pade(1,1) (wideangle = 2)
//
//   A E' = b,  A = 1 + d+ P,  b = (1 + d- P) E
// を、従来の ADI の陰的部分 M = (1 + d+ Px)(1 + d+ Py) を右前処理にした
// BiCGSTAB で解く (A - M = -d+^2 Px Py なので M は A の良い近似)。
// P が実対称 (スカラー・無損失) なら |1 + d- p| = |1 + d+ p| (d- = conj(d+)) で
// ユニタリ、すなわち電力を厳密に保存する。初期推定は従来の ADI の 1 ステップ。
// 高コントラストで dz が小さいと A の固有値 1 + X/4 + i(k0 n0 dz)X/4 が X = -4 付近で
// 0 に近づき、反復が増えるか収束しない。その場合は残差が最小だった反復値を返す
// (初期推定の ADI より残差は悪くならない)。戻り値が負になるので呼び出し側で警告する。
// 完全ベクトル (fv = 1) では P に交差項 Pxy / Pyx も含める (前処理は対角ブロック)。
// ===================================================================

// 内積 Σ conj(a) b。行ごとの和を行番号順に足すので結果はスレッド数に依らない
static cplx dot(long Nx, long rows, const cplx *a, const cplx *b)
{
	cplx *row = new cplx[rows];
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
	for (long r = 0; r < rows; r++) {
		cplx s = 0;
		for (long i = r * Nx; i < (r + 1) * Nx; i++) s += std::conj(a[i]) * b[i];
		row[r] = s;
	}
	cplx sum = 0;
	for (long r = 0; r < rows; r++) sum += row[r];
	delete[] row;
	return sum;
}

// out = (1 + d P) v  (fv = 1 のとき v, out は [Ex, Ey] を連結した 2N 要素)
static void apply_shifted(const wabpm_params *W, int fv, const cplx *n2, cplx d,
                          const cplx *v, cplx *out)
{
	const long N = (long)W->Nx * W->Ny;
	const long M = fv ? (2 * N) : N;
	if (fv) wabpm_fv_apply_P(W, v, v + N, n2, out, out + N);
	else    wabpm_apply_P(W, v, n2, out);
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (long i = 0; i < M; i++) out[i] = v[i] + d * out[i];
}

// out = M^-1 v (ADI の陰的部分)
static void precond(const wabpm_params *W, int fv, const cplx *n2, cplx dp,
                    const cplx *v, cplx *out)
{
	const long N = (long)W->Nx * W->Ny;
	const long M = fv ? (2 * N) : N;
	for (long i = 0; i < M; i++) out[i] = v[i];
	if (fv) {
		const wabpm_params Wy = ey_params(W);
		adi_implicit(W, 1, 0, out,     n2, dp);
		adi_implicit(&Wy, 0, 1, out + N, n2, dp);
	}
	else {
		adi_implicit(W, (W->pol == 1), (W->pol == 2), out, n2, dp);
	}
}

static int unsplit_step(const wabpm_params *W, int fv, cplx *Ex, cplx *Ey,
                        const cplx *n2, cplx dp, cplx dm)
{
	const long Nx = W->Nx;
	const long N = Nx * W->Ny;
	const long M = fv ? (2 * N) : N;
	const long rows = M / Nx;
	const int    maxit = 1000;
	const double tol2  = 1e-20;   // 相対残差 1e-10 の 2 乗

	cplx *buf = new cplx[(size_t)M * 10];
	cplx *x  = buf,         *b = buf + M,     *r = buf + 2 * M;
	cplx *r0 = buf + 3 * M, *p = buf + 4 * M, *v = buf + 5 * M;
	cplx *t  = buf + 6 * M, *y = buf + 7 * M, *z = buf + 8 * M;
	cplx *best = buf + 9 * M;   // 残差が最小だった反復値

	for (long i = 0; i < N; i++) x[i] = Ex[i];
	if (fv) for (long i = 0; i < N; i++) x[N + i] = Ey[i];
	apply_shifted(W, fv, n2, dm, x, b);

	// 初期推定 : 従来の ADI 1 ステップ
	if (fv) {
		const wabpm_params Wy = ey_params(W);
		adi_explicit(W, 1, 0, x,     n2, dm, t);
		adi_explicit(&Wy, 0, 1, x + N, n2, dm, t);
		adi_implicit(W, 1, 0, x,     n2, dp);
		adi_implicit(&Wy, 0, 1, x + N, n2, dp);
	}
	else {
		adi_step(W, x, n2, dp, dm);
	}

	const double bn = dot(Nx, rows, b, b).real();
	int it = 0, ok = 0, restart = 1;
	cplx rho = 1, alpha = 1, omega = 1;
	double rbest = 0;
	if (bn <= 0) ok = 1;   // 界が 0
	else {
		apply_shifted(W, fv, n2, dp, x, r);
		for (long i = 0; i < M; i++) r[i] = b[i] - r[i];
		rbest = dot(Nx, rows, r, r).real();
		if (rbest <= tol2 * bn) ok = 1;
		for (long i = 0; i < M; i++) best[i] = x[i];
	}
	while (!ok && (it < maxit)) {
		it++;
		if (restart) {
			for (long i = 0; i < M; i++) { r0[i] = r[i]; p[i] = r[i]; }
			rho = dot(Nx, rows, r0, r);
			restart = 0;
		}
		precond(W, fv, n2, dp, p, y);
		apply_shifted(W, fv, n2, dp, y, v);
		const cplx r0v = dot(Nx, rows, r0, v);
		if (std::abs(r0v) == 0) break;
		alpha = rho / r0v;
#ifdef _OPENMP
#pragma omp parallel for
#endif
		for (long i = 0; i < M; i++) {
			x[i] += alpha * y[i];
			r[i] -= alpha * v[i];
		}
		if (dot(Nx, rows, r, r).real() <= tol2 * bn) { ok = 1; break; }
		precond(W, fv, n2, dp, r, z);
		apply_shifted(W, fv, n2, dp, z, t);
		const double tt = dot(Nx, rows, t, t).real();
		if (tt == 0) break;
		omega = dot(Nx, rows, t, r) / tt;
#ifdef _OPENMP
#pragma omp parallel for
#endif
		for (long i = 0; i < M; i++) {
			x[i] += omega * z[i];
			r[i] -= omega * t[i];
		}
		const double rn = dot(Nx, rows, r, r).real();
		if (rn <= tol2 * bn) { ok = 1; break; }
		if (!(rn < 1e6 * bn)) break;   // 発散・NaN
		if (rn < rbest) {
			rbest = rn;
			for (long i = 0; i < M; i++) best[i] = x[i];
		}
		const cplx rho1 = dot(Nx, rows, r0, r);
		// 影の残差とほぼ直交したら (破綻)、現在の残差から始め直す
		if ((std::norm(rho1) <= 1e-28 * rn * dot(Nx, rows, r0, r0).real()) || (std::abs(omega) == 0)) {
			restart = 1;
			continue;
		}
		const cplx beta = (rho1 / rho) * (alpha / omega);
		rho = rho1;
#ifdef _OPENMP
#pragma omp parallel for
#endif
		for (long i = 0; i < M; i++) p[i] = r[i] + beta * (p[i] - omega * v[i]);
	}

	const cplx *res = ok ? x : best;
	for (long i = 0; i < N; i++) Ex[i] = res[i];
	if (fv) for (long i = 0; i < N; i++) Ey[i] = res[N + i];
	delete[] buf;
	return ok ? ((it > 0) ? it : 1) : -((it > 0) ? it : 1);
}
