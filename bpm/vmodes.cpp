/*
vmodes.cpp

完全ベクトル / 半ベクトルの導波モード解析 (ブロック Davidson 法, CPU, 倍精度)

  P [Ex; Ey] = k0^2 (neff^2 - n0^2) [Ex; Ey]
  P は bpm/wabpm.cpp の完全ベクトル演算子 (wabpm_fv_apply_P)
  半ベクトル (Stern 差分) では 1 成分の wabpm_apply_P を同じ方法で解く。Stern 差分の演算子も
  自己共役でないので、下の理由がそのまま当てはまる

虚軸伝搬 (wabpm_fv_find_mode) ではなく部分空間法を使う理由:
  - P は自己共役でなくモードが互いに直交しないため、Gram-Schmidt による
    逐次の減次 (wabpm_find_modes の方法) では 2 番目以降が正しい固有関数にならない
  - ベクトルモードは縮退・近接が多く (HE11 の 2 偏波、TE01 / HE21 / TM01)、
    1 本ずつの反復では収束しない。ブロックで解けば収束は組の外との差で決まる
  - 残差 P x - μ x を 0 にするので、得られる neff に ADI の分離誤差が入らない

ADI の陰的部分 (後退オイラーの虚軸 1 ステップ) は前処理としてだけ使う。
Rayleigh-Ritz の小さな非対称固有値問題は Eigen で解く。
入力の比誘電率は実部だけを使う (モードは無損失断面で定義する)。
*/

#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>

#include <Eigen/Dense>

#include "bpm/wabpm.h"

typedef std::complex<double> cplx;
typedef Eigen::MatrixXd Mat;
typedef Eigen::VectorXd Vec;

// V に直交化した T の列を加える (1 次従属な列は捨てる)
static void expand(Mat &V, const Mat &T)
{
	for (long j = 0; j < T.cols(); j++) {
		Vec t = T.col(j);
		const double n0 = t.norm();
		if (!(n0 > 0)) continue;
		t /= n0;
		double nr = 1;
		for (int pass = 0; pass < 3; pass++) {
			if (V.cols() > 0) t -= V * (V.transpose() * t).eval();
			nr = t.norm();
			if (nr < 1e-10) break;
			t /= nr;
		}
		if (nr < 1e-10) continue;
		V.conservativeResize(Eigen::NoChange, V.cols() + 1);
		V.col(V.cols() - 1) = t;
	}
}

// nc : 成分数 (2 = 完全ベクトル [Ex, Ey], 1 = 半ベクトル / スカラー。演算子は W->pol)
static int find_modes(const wabpm_params *W, const cplx *n2, int nc, int nModes,
                      int maxIter, double tol, cplx *modes, double *neff)
{
	const long Nx = W->Nx;
	const long Ny = W->Ny;
	const long N = Nx * Ny;
	const long M = nc * N;
	const int fv = (nc == 2);
	if (nModes <= 0) return 0;

	std::vector<cplx> n2r((size_t)N);
	double n2max = 0;
	for (long i = 0; i < N; i++) {
		n2r[i] = cplx(n2[i].real(), 0.0);
		n2max = std::max(n2max, n2[i].real());
	}
	const double thr = wabpm_guided_threshold(W, &n2r[0]);
	if (!(n2max > thr)) return 0;

	// 基準を n2max に取ると求める固有値 μ = k0^2 (neff^2 - n2max) は 0 の近くの負値になり、
	// (1 - aP) が正定値に近いので前処理が安定する。a は ADI の最適値の目安である
	// スペクトルの下端 (導波域の幅) と上端 (格子の最大波数) の幾何平均の逆数の 3 倍
	// (石英細線・シリコン細線・通常のファイバで 1〜8 倍を比べ、反復が最も少ない付近)
	wabpm_params Q = *W;
	Q.pol = fv ? WABPM_POL_FULL : W->pol;
	Q.wideangle = 0;
	Q.damp = 0;
	Q.gxm = Q.gxp = Q.gym = Q.gyp = NULL;
	Q.n0 = std::sqrt(n2max);
	const double k02 = Q.k0 * Q.k0;
	const double lmax = 4 / (W->dx * W->dx) + 4 / (W->dy * W->dy);
	Q.dz = 4 * Q.k0 * Q.n0 * 3 / std::sqrt(k02 * (n2max - thr) * lmax);
	// 前処理は対角ブロック (Ex : x 方向 Stern, Ey : y 方向 Stern) だけで足りる
	wabpm_params Qx = Q, Qy = Q;
	if (fv) Qx.pol = 1;
	Qy.pol = 2;
	Qy.symx = wabpm_flip_sym(W->symx);   // Ey は Ex と逆のパリティ
	Qy.symy = wabpm_flip_sym(W->symy);

	std::vector<cplx> ex((size_t)N), ey((size_t)N), px((size_t)N), py((size_t)N);
	auto load = [&](const Mat &X, long j) {
		for (long i = 0; i < N; i++) { ex[i] = X(i, j); if (fv) ey[i] = X(N + i, j); }
	};
	auto applyP = [&](const Mat &X) {
		Mat Y(M, X.cols());
		for (long j = 0; j < X.cols(); j++) {
			load(X, j);
			if (fv) wabpm_fv_apply_P(&Q, &ex[0], &ey[0], &n2r[0], &px[0], &py[0]);
			else    wabpm_apply_P(&Q, &ex[0], &n2r[0], &px[0]);
			for (long i = 0; i < N; i++) { Y(i, j) = px[i].real(); if (fv) Y(N + i, j) = py[i].real(); }
		}
		return Y;
	};
	auto precond = [&](const Mat &R) {
		Mat Y(M, R.cols());
		for (long j = 0; j < R.cols(); j++) {
			load(R, j);
			wabpm_imagdist_step_be(&Qx, &ex[0], &n2r[0]);
			if (fv) wabpm_imagdist_step_be(&Qy, &ey[0], &n2r[0]);
			for (long i = 0; i < N; i++) { Y(i, j) = ex[i].real(); if (fv) Y(N + i, j) = ey[i].real(); }
		}
		return Y;
	};

	// 初期空間 : Ex / Ey それぞれにガウシアン × 低次の多項式
	// (x, y それぞれの偶奇を網羅し、対称な構造でも全ての対称性のモードを含むようにする)
	const long nb = std::min((long)nModes + 4, M);     // 収束を速めるため 4 本余分に持つ
	const long mmax = std::min(std::max(6 * nb, (long)48), M);
	Mat T(M, 10 * nc);
	{
		// 対称境界では鏡像面 (始端) が構造の中心
		const double wx = (W->symx ? 0.4 : 0.2) * Nx * W->dx, wy = (W->symy ? 0.4 : 0.2) * Ny * W->dy;
		const double cx = W->symx ? -0.5 : (Nx - 1) / 2.0, cy = W->symy ? -0.5 : (Ny - 1) / 2.0;
		static const int pq[10][2] = {{0,0},{1,0},{0,1},{1,1},{2,0},{0,2},{2,1},{1,2},{3,0},{0,3}};
		T.setZero();
		for (long i = 0; i < N; i++) {
			const double x = W->dx * ((i % Nx) - cx) / wx;
			const double y = W->dy * ((i / Nx) - cy) / wy;
			const double g = std::exp(-(x * x) - (y * y));
			for (int k = 0; k < 10; k++) {
				const double v = g * std::pow(x, pq[k][0]) * std::pow(y, pq[k][1]);
				for (int c = 0; c < nc; c++) T(c * N + i, nc * k + c) = v;
			}
		}
	}
	Mat V(M, 0), AV(M, 0), X;
	expand(V, T);
	AV = applyP(V);

	Vec mu;
	std::vector<double> res;
	int nconv = 0;
	for (int it = 0; it < maxIter; it++) {
		const Mat H = V.transpose() * AV;
		Eigen::EigenSolver<Mat> es(H);
		if (es.info() != Eigen::Success) break;
		const long m = V.cols();
		const long nk = std::min(nb, m);
		// 実部の大きい順。導波モードの固有値は実数で、複素のものはエバネッセント領域にある
		std::vector<long> ord((size_t)m);
		for (long i = 0; i < m; i++) ord[i] = i;
		std::stable_sort(ord.begin(), ord.end(), [&](long a, long b) {
			return es.eigenvalues()(a).real() > es.eigenvalues()(b).real();
		});
		Mat Y(m, nk);
		mu.resize(nk);
		for (long j = 0; j < nk; j++) {
			const cplx l = es.eigenvalues()(ord[j]);
			mu(j) = l.real();
			// 複素共役対は実部・虚部で同じ不変部分空間を張る
			if (l.imag() < 0) Y.col(j) = es.eigenvectors().col(ord[j]).imag();
			else              Y.col(j) = es.eigenvectors().col(ord[j]).real();
			const double yn = Y.col(j).norm();
			if (yn > 0) Y.col(j) /= yn;
		}
		X = V * Y;
		Mat R = AV * Y - X * mu.asDiagonal();
		// 残差を neff^2 の単位で評価する。上位から連続して収束した導波モードを数える
		res.assign((size_t)nk, 0);
		nconv = 0;
		int counting = 1, want = 0;
		for (long j = 0; j < nk; j++) {
			res[j] = R.col(j).norm() / X.col(j).norm() / k02;
			if (counting && (j < nModes)) {
				if ((mu(j) / k02 + n2max > thr) && (res[j] < tol)) nconv++;
				else counting = 0;
			}
			// 導波モードでないと確定したもの (残差より十分下) は追わない
			if ((j < nModes) && (res[j] >= tol) && (mu(j) / k02 + n2max + res[j] > thr)) want = 1;
		}
		if (!want) break;

		std::vector<long> act;
		for (long j = 0; j < nk; j++) if (res[j] >= tol) act.push_back(j);
		Mat Ra(M, (long)act.size());
		for (size_t j = 0; j < act.size(); j++) Ra.col((long)j) = R.col(act[j]);
		if (m + (long)act.size() > mmax) {
			V.resize(M, 0);
			expand(V, X);
			AV = applyP(V);
		}
		const long m0 = V.cols();
		expand(V, precond(Ra));
		if (V.cols() == m0) break;      // 空間が広がらない (丸めの限界)
		const Mat Anew = applyP(V.rightCols(V.cols() - m0));
		AV.conservativeResize(Eigen::NoChange, V.cols());
		AV.rightCols(V.cols() - m0) = Anew;
	}
	if (nconv == 0) return 0;

	// 縮退した組の中では任意の線形結合が返るので、Ex の電力比が大きい順になるように
	// 向きを揃える (HE11 なら 1 本目が x 偏波、2 本目が y 偏波)。
	for (int s = 0; fv && (s < nconv); ) {
		int e = s + 1;
		while ((e < nconv) && (std::fabs(mu(e) - mu(s)) / k02 < 1e-7)) e++;
		if (e - s > 1) {
			const Mat C = X.middleCols(s, e - s);
			const Mat Mx = C.topRows(N).transpose() * C.topRows(N);
			const Mat Ms = C.transpose() * C;
			Eigen::GeneralizedSelfAdjointEigenSolver<Mat> gs(Mx, Ms);
			if (gs.info() == Eigen::Success) {
				X.middleCols(s, e - s) = (C * gs.eigenvectors()).rowwise().reverse().eval();
			}
		}
		s = e;
	}
	for (int j = 0; j < nconv; j++) {
		// 符号は最大振幅の点を正にして決める。対称なモードでは同じ振幅の点が複数あり、
		// 丸め (スレッド数) で選ばれる点が変わるので、ほぼ最大の点のうち先頭を使う
		const double amax = X.col(j).cwiseAbs().maxCoeff();
		long im = 0;
		while (std::fabs(X(im, j)) < 0.9999 * amax) im++;
		X.col(j) *= ((X(im, j) < 0) ? -1.0 : 1.0) / X.col(j).norm();
		for (long i = 0; i < M; i++) modes[(size_t)j * M + i] = X(i, j);
		neff[j] = std::sqrt(mu(j) / k02 + n2max);
	}
	return nconv;
}

int wabpm_fv_find_modes(const wabpm_params *W, const cplx *n2, int nModes,
                        int maxIter, double tol, cplx *modes, double *neff)
{
	return find_modes(W, n2, 2, nModes, maxIter, tol, modes, neff);
}

int wabpm_sv_find_modes(const wabpm_params *W, const cplx *n2, int nModes,
                        int maxIter, double tol, cplx *modes, double *neff)
{
	return find_modes(W, n2, 1, nModes, maxIter, tol, modes, neff);
}
