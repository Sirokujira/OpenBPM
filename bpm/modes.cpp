/*
modes.cpp

導波モードソルバ (虚軸伝搬法 + Gram-Schmidt 直交化)

虚軸伝搬 1 ステップ (wabpm_imagdist_step) を伝搬演算子とするべき乗法で、
実効屈折率の大きい順に導波モードを求める。m 番目のモード探索では、
既に得られたモード 0..m-1 への射影を毎反復で除去 (deflation) する。

実効屈折率は Rayleigh 商
  mu = <E, P E> / <E, E>,  neff = sqrt(n0^2 + mu/k0^2)
から算出し、反復間の neff 変化が tol を下回ったら収束とみなす。

スカラー Helmholtz 演算子は実対称のため固有モードは L2 直交であり、
標準内積の Gram-Schmidt で正しく deflation できる (スカラー使用を想定。
半ベクトル Stern 差分は非対称のため直交性は近似となる)。
*/

#include <complex>
#include <cmath>
#include <cstring>
#include <algorithm>

#include "bpm/wabpm.h"

typedef std::complex<double> cplx;

// 内積 <a, b> = sum conj(a)*b
static cplx dot(const cplx *a, const cplx *b, long N)
{
	cplx s = 0.0;
	for (long i = 0; i < N; i++) s += std::conj(a[i]) * b[i];
	return s;
}

static double normalize(cplx *E, long N)
{
	const double nrm = std::sqrt(dot(E, E, N).real());
	if (nrm > 0) {
		for (long i = 0; i < N; i++) E[i] /= nrm;
	}
	return nrm;
}

// 既出モードへの射影を除去 (Gram-Schmidt deflation)
static void deflate(cplx *E, const cplx *modes, int m, long N)
{
	for (int j = 0; j < m; j++) {
		const cplx *phi = &modes[(size_t)j * N];
		const cplx c = dot(phi, E, N);
		for (long i = 0; i < N; i++) E[i] -= c * phi[i];
	}
}

// Rayleigh 商から neff^2 に相当する量 v = n0^2 + mu/k0^2 を返す
// (クランプしない : 非導波状態では負にもなる。収束判定はこの生の値で行う。
//  クランプした値で判定すると、連続して同じ値に丸められた非導波状態を
//  「収束」と誤判定してモード探索が即座に打ち切られてしまう)
static double rayleigh_v(const wabpm_params *W, const cplx *E, const cplx *n2, cplx *work)
{
	const long N = (long)W->Nx * W->Ny;
	wabpm_apply_P(W, E, n2, work);
	const double mu = dot(E, work, N).real() / dot(E, E, N).real();
	return (W->n0 * W->n0) + (mu / (W->k0 * W->k0));
}

// 導波判定のしきい値 (= クラッド相当の neff^2) を n^2 スライスの境界から求める。
//
// 導波モードは開いた境界へ向かって減衰する必要があるので、境界セルの屈折率と
// 比較する。参照屈折率 W->n0 を使わないのは、n0 は位相基準の選択にすぎず、
// GRIN のように「n0 = 軸上最大値」を選ぶと全モードが誤って棄却されるため。
//
// **辺ごとに最大値を取り、その最小値をしきい値とする**。境界リング全体の最大値に
// すると、y 不変のスラブ導波路 (コアが y の上下端に達する) のようにコアが境界へ
// 接する構造で「しきい値 = コア屈折率」となり、正しいモードまで棄却されてしまう
// (data/slab_polarization.ofd がこれに該当する)。辺ごとの最大値の最小値なら、
// ファイバのようにクラッドが 4 辺を囲む構造では従来と同じ値になり、
// スラブでは開いた辺 (クラッド) の屈折率が選ばれる。
// 対称境界 (symx/symy) の鏡像面 (ix = 0 / iy = 0) は物理境界ではないため除外する。
double wabpm_guided_threshold(const wabpm_params *W, const cplx *n2)
{
	const long Nx = W->Nx;
	const long Ny = W->Ny;
	double side[4] = {-1.0, -1.0, -1.0, -1.0};   // x-, x+, y-, y+ の各辺の最大値
	for (long iy = 0; iy < Ny; iy++) {
		for (long ix = 0; ix < Nx; ix++) {
			const int on_xlo = (ix == 0) && !W->symx;
			const int on_xhi = (ix == Nx - 1);
			const int on_ylo = (iy == 0) && !W->symy;
			const int on_yhi = (iy == Ny - 1);
			if (!on_xlo && !on_xhi && !on_ylo && !on_yhi) continue;
			const double v = n2[ix + iy * Nx].real();
			if (on_xlo && (v > side[0])) side[0] = v;
			if (on_xhi && (v > side[1])) side[1] = v;
			if (on_ylo && (v > side[2])) side[2] = v;
			if (on_yhi && (v > side[3])) side[3] = v;
		}
	}
	double v0 = -1.0;
	for (int k = 0; k < 4; k++) {
		if (side[k] < 0) continue;                    // 対称境界で存在しない辺
		if ((v0 < 0) || (side[k] < v0)) v0 = side[k];
	}
	return (v0 < 0) ? 0.0 : v0;
}

int wabpm_find_modes(const wabpm_params *W, const cplx *n2,
                     int nModes, int maxIter, double tol,
                     cplx *modes, double *neff)
{
	const long Nx = W->Nx;
	const long Ny = W->Ny;
	const long N = Nx * Ny;

	// 反復に使う参照屈折率は「境界 (クラッド) の屈折率」に取り直す。
	//
	// 虚軸伝搬の増幅率は Cayley 写像 (1 + a*mu)/(1 - a*mu) (mu = P の固有値) で、
	// これは |a*mu| >> 1 の高周波格子モードを減衰させない (絶対値が 1 に漸近する)。
	// 一方 P には屈折率項 k0^2 (n^2 - n0^2) が入るため、n0 をコアとクラッドの
	// 中間に取ると、コア領域で正の屈折率項を持つ「x 方向 Nyquist モード」の増幅率が
	// 導波モードを上回り、そちらへ収束してしまう (実測: n1=2.0/n2=1.0 のスラブに
	// refindex = 1.5 を与えると neff^2 = -372 のスプリアス状態に収束した)。
	// n0 を境界の屈折率に取ると導波モードの mu = k0^2(neff^2 - n_clad^2) が
	// 最大固有値になり、この病理が起きない (neff 自体は n0 に依らない量)。
	//
	// 虚軸ステップ幅は呼び出し側が a = dz/(4 k0 n0) を意図して決めているので、
	// a を保つように dz を n0 の変更に合わせて取り直す。
	const double v0_thr = wabpm_guided_threshold(W, n2);
	wabpm_params Wm = *W;
	if (v0_thr > 0) {
		const double n0_new = std::sqrt(v0_thr);
		const double a_keep = W->dz / (4 * W->k0 * W->n0);
		Wm.n0 = n0_new;
		Wm.dz = a_keep * 4 * W->k0 * n0_new;
	}
	W = &Wm;

	// 虚軸ステップ幅 : 段階 1 (選択) は呼び出し側の指定、段階 2・3 (仕上げ) は
	// 格子スケール a = c/(4/dx^2 + 4/dy^2)。
	//
	// Cayley 写像の最も負の固有値での増幅率は |(1-c)/(1+c)| < 1 なので c > 1 でも
	// 高周波格子モードは減衰するが、ADI 分離誤差は a^2 (= c^2 dx^4) に比例して増える。
	// 一方 c = 1 だけで仕上げると必要な反復数が dx^-2 で増え、細かい格子では
	// 弱導波の高次モード (2 モードスラブの TM1) が反復上限 (4 万回) までに収束せず
	// 見つからなかった (c = 2 でも不可、c >= 4 で可)。
	// そこで仕上げを 2 段に分け、段階 2 は c = 16 で速く収束させ、段階 3 は c = 1 で
	// 分離誤差を取り除く (段階 3 はほぼ収束済みの状態から始まるので短く済む)。
	const wabpm_params Wsel = Wm;
	const double a_sel = Wsel.dz / (4 * Wsel.k0 * Wsel.n0);
	const double a_grid = 1.0 / ((4.0 / (Wsel.dx * Wsel.dx)) + (4.0 / (Wsel.dy * Wsel.dy)));
	const double c_fast = 16.0;
	wabpm_params Wfast = Wsel;
	Wfast.dz = std::min(a_sel, c_fast * a_grid) * 4 * Wsel.k0 * Wsel.n0;
	wabpm_params Wpol = Wsel;
	Wpol.dz = a_grid * 4 * Wsel.k0 * Wsel.n0;
	const int usePolish = (a_grid < a_sel);

	cplx *E = new cplx[N];
	cplx *work = new cplx[N];

	// 再現性のある擬似乱数 (LCG) : 全モード成分を含むシードを作る
	unsigned long long seed = 88172645463325252ULL;
	auto frand = [&seed]() {
		seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
		return (double)(seed >> 33) / (double)(1ULL << 31) - 1.0;
	};

	int found = 0;
	for (int m = 0; m < nModes; m++) {
		// 初期値 : ガウシアン包絡 × 乱数 (全対称性のモードを含む)
		const double wx = 0.25 * Nx * W->dx;
		const double wy = 0.25 * Ny * W->dy;
		for (long iy = 0; iy < Ny; iy++) {
			for (long ix = 0; ix < Nx; ix++) {
				const double x = W->dx * (ix - (Nx - 1) / 2.0);
				const double y = W->dy * (iy - (Ny - 1) / 2.0);
				E[ix + iy * Nx] = frand() * std::exp(-(x * x) / (wx * wx) - (y * y) / (wy * wy));
			}
		}
		deflate(E, modes, m, N);
		normalize(E, N);

		// 導波条件のしきい値 (辺ごとの最大値の最小値)
		const double v0 = v0_thr;
		double v_prev = 0.0;
		int converged = 0;

		// 3 段階で反復する (段階 2・3 は「仕上げ」を速い段と精密な段に分けたもの)。
		//  段階 1 (選択)  : 呼び出し側が指定した (大きな) 虚軸ステップ幅で後退オイラー。
		//                   1 ステップの利得が大きく速い。高周波格子モードは確実に減衰する
		//                   が、後退オイラーは a について 1 次精度で分離誤差が大きい。
		//  段階 2 (速い仕上げ): 格子スケールの c = 16 倍で反復し、高周波成分を減衰させつつ
		//                   速く収束させる (分離誤差は a^2 に比例してまだ残る)。
		//  段階 3 (仕上げ): 格子スケール a = 1/(4/dx^2 + 4/dy^2) で反復する。高周波成分は
		//                   確実に減衰し、ADI 分離誤差 O(a^2 Px Py) も小さくなるため、
		//                   得られる neff が格子細分化で解析解に収束するようになる
		//                   (段階 1 のみだと dx を半分にすると誤差が増えていた)。
		// 段階 1 が導波条件に届かなくても段階 2 以降を試す (仕上げ段で導波モードへ
		// 収束し直すことがあるため、採否は最終段の結果で判定する)。
		for (int stage = 0; stage < 3; stage++) {
			const wabpm_params *Ws = (stage == 0) ? &Wsel : ((stage == 1) ? &Wfast : &Wpol);
			if ((stage >= 1) && !usePolish) break;
			// 段階 2 は前段の結果を初期値として引き継ぐ
			converged = 0;
			int stall = 0;
			for (int it = 0; it < maxIter; it++) {
				// 段階 1 は後退オイラー (1 - aP)^-1、段階 2 は Cayley (1 - aP)^-1 (1 + aP)。
				// 後退オイラーの増幅率 1/(1 - a mu) は高周波格子モード (mu << 0) を
				// a が大きくても確実に減衰させ、mu の大きい順に増幅するので、
				// 大きな a で速く選択してもスプリアスに落ちない。Cayley は |a mu| >> 1 で
				// 増幅率の絶対値が 1 に漸近し、弱く導波する高次モード (方向性結合器の
				// 奇超モード等) でスプリアス格子モードが勝ってしまう。
				// 段階 2 は a が格子スケールで |a mu| <= 1 なので Cayley でも安全であり、
				// 2 次精度で分離誤差の小さい固有ベクトルに仕上げる。
				if (stage == 0) wabpm_imagdist_step_be(Ws, E, n2);
				else            wabpm_imagdist_step(Ws, E, n2);
				deflate(E, modes, m, N);
				if (normalize(E, N) == 0.0) { stall = 1; break; }

				const double v = rayleigh_v(Ws, E, n2, work);
				// 十分反復しても導波条件に達しないなら放射状態と判断して打ち切る
				// (段階 2 はスプリアスからの復帰に時間がかかるので余裕を持たせる)
				const int giveup = (stage == 0) ? 2000 : 4000;
				if ((it >= giveup) && (v <= v0)) {
					v_prev = v;
					stall = 1;
					break;
				}
				if ((it > 0) && (std::fabs(v - v_prev) < tol)) {
					v_prev = v;
					converged = 1;
					break;
				}
				v_prev = v;
			}
			if (stall && !usePolish) break;
			if (stall && (stage >= 1)) break;
		}
		// 導波条件を満たすモードのみ採用する
		if (!converged || (v_prev <= v0)) break;

		// 初期値が乱数なので符号は不定で、損失のある構造 (n2 が複素) では反復ごとに位相も回る。
		// 重ね合わせ励振ではモード間の位相差がビームの形と寄る側を決めるので、最大振幅の点が
		// 正の実数になるよう揃える (bpm/vmodes.cpp と同じ規則 : ほぼ最大の点のうち先頭を使う)
		double amax = 0;
		for (long i = 0; i < N; i++) amax = std::max(amax, std::abs(E[i]));
		long im = 0;
		while (std::abs(E[im]) < 0.9999 * amax) im++;
		const cplx ph = std::conj(E[im]) / std::abs(E[im]);
		for (long i = 0; i < N; i++) E[i] *= ph;

		std::memcpy(&modes[(size_t)m * N], E, (size_t)N * sizeof(cplx));
		neff[m] = std::sqrt(v_prev);
		found++;
	}

	delete[] E;
	delete[] work;
	return found;
}

// ===================================================================
// 完全ベクトルの基本モード (HE11 型) : 虚軸伝搬 + べき乗法
//   pol_in = 1 なら x 偏波 (Ex 主成分)、2 なら y 偏波を初期値にして収束させる。
//   基本モードは x / y 偏波で縮退しているため、初期偏波の側に収束する
//   (交差項は主成分から副成分 Ey (Ex) を生み出すだけで偏波を回さない)。
//   段階構成・n0 の取り直しは wabpm_find_modes と同じ。
//   Ex, Ey : Nx*Ny [出力, |Ex|^2 + |Ey|^2 の和で L2 正規化]
//   戻り値 : 1 = 導波モードが収束, 0 = 見つからない
// ===================================================================
int wabpm_fv_find_mode(const wabpm_params *W, const cplx *n2, int pol_in,
                       int maxIter, double tol, cplx *Ex, cplx *Ey, double *neff)
{
	const long Nx = W->Nx;
	const long Ny = W->Ny;
	const long N = Nx * Ny;

	const double v0_thr = wabpm_guided_threshold(W, n2);
	wabpm_params Wsel = *W;
	Wsel.pol = WABPM_POL_FULL;
	if (v0_thr > 0) {
		const double n0_new = std::sqrt(v0_thr);
		const double a_keep = W->dz / (4 * W->k0 * W->n0);
		Wsel.n0 = n0_new;
		Wsel.dz = a_keep * 4 * W->k0 * n0_new;
	}
	const double a_sel = Wsel.dz / (4 * Wsel.k0 * Wsel.n0);
	const double a_grid = 1.0 / ((4.0 / (Wsel.dx * Wsel.dx)) + (4.0 / (Wsel.dy * Wsel.dy)));
	wabpm_params Wfast = Wsel;
	Wfast.dz = std::min(a_sel, 16.0 * a_grid) * 4 * Wsel.k0 * Wsel.n0;
	wabpm_params Wpol = Wsel;
	Wpol.dz = a_grid * 4 * Wsel.k0 * Wsel.n0;
	const int usePolish = (a_grid < a_sel);

	// 初期値 : 構造中心 (対称境界では鏡像面) のガウシアン (指定偏波のみ)
	const double wx = (W->symx ? 0.5 : 0.25) * Nx * W->dx;
	const double wy = (W->symy ? 0.5 : 0.25) * Ny * W->dy;
	const double cx = W->symx ? -0.5 : (Nx - 1) / 2.0;
	const double cy = W->symy ? -0.5 : (Ny - 1) / 2.0;
	for (long iy = 0; iy < Ny; iy++) {
		for (long ix = 0; ix < Nx; ix++) {
			const double x = W->dx * (ix - cx);
			const double y = W->dy * (iy - cy);
			const double g = std::exp(-(x * x) / (wx * wx) - (y * y) / (wy * wy));
			Ex[ix + iy * Nx] = (pol_in == 2) ? 0.0 : g;
			Ey[ix + iy * Nx] = (pol_in == 2) ? g : 0.0;
		}
	}

	cplx *wx_ = new cplx[N];
	cplx *wy_ = new cplx[N];
	auto norm2 = [&](double *nrm) {
		double s = 0;
		for (long i = 0; i < N; i++) s += std::norm(Ex[i]) + std::norm(Ey[i]);
		*nrm = std::sqrt(s);
		if (*nrm > 0) {
			for (long i = 0; i < N; i++) { Ex[i] /= *nrm; Ey[i] /= *nrm; }
		}
	};
	auto rayleigh = [&](const wabpm_params *Ws) {
		wabpm_fv_apply_P(Ws, Ex, Ey, n2, wx_, wy_);
		double num = 0, den = 0;
		for (long i = 0; i < N; i++) {
			num += (std::conj(Ex[i]) * wx_[i] + std::conj(Ey[i]) * wy_[i]).real();
			den += std::norm(Ex[i]) + std::norm(Ey[i]);
		}
		return (Ws->n0 * Ws->n0) + ((num / den) / (Ws->k0 * Ws->k0));
	};

	double nrm;
	norm2(&nrm);
	double v_prev = 0;
	int converged = 0;
	for (int stage = 0; stage < 3; stage++) {
		const wabpm_params *Ws = (stage == 0) ? &Wsel : ((stage == 1) ? &Wfast : &Wpol);
		if ((stage >= 1) && !usePolish) break;
		converged = 0;
		for (int it = 0; it < maxIter; it++) {
			wabpm_fv_imagdist_step(Ws, Ex, Ey, n2, (stage == 0));
			norm2(&nrm);
			if (nrm == 0.0) break;
			const double v = rayleigh(Ws);
			if ((it > 0) && (std::fabs(v - v_prev) < tol)) {
				v_prev = v;
				converged = 1;
				break;
			}
			v_prev = v;
		}
	}
	delete[] wx_;
	delete[] wy_;

	if (!converged || (v_prev <= v0_thr)) return 0;
	*neff = std::sqrt(v_prev);
	return 1;
}
