/*
vmodes.cpp

完全ベクトル / 半ベクトル / スカラーの導波モード解析 (ブロック Davidson 法, CPU, 倍精度)

  P [Ex; Ey] = k0^2 (neff^2 - n0^2) [Ex; Ey]
  P は bpm/wabpm.cpp の完全ベクトル演算子 (wabpm_fv_apply_P)
  半ベクトル (Stern 差分) では 1 成分の wabpm_apply_P を同じ方法で解く。Stern 差分の演算子も
  自己共役でないので、下の理由がそのまま当てはまる

虚軸伝搬 (べき乗法) で 1 本ずつ求めずに部分空間法を使う理由:
  - P は自己共役でなくモードが互いに直交しないため、Gram-Schmidt による
    逐次の減次では 2 番目以降が正しい固有関数にならない
  - モードは縮退・近接が多く (HE11 の 2 偏波、TE01 / HE21 / TM01、離れた 2 コアの偶奇モード、
    わずかに歪んだ円形コアの LP11)、1 本ずつの反復では混ざったまま収束したと誤判定したり、
    順位が入れ替わったりする。ブロックで解けば収束は組の外との差で決まる
  - 残差 P x - μ x を 0 にするので、得られる neff に ADI の分離誤差が入らない

ADI の陰的部分 (後退オイラーの虚軸 1 ステップ) は前処理としてだけ使う。
Rayleigh-Ritz の小さな非対称固有値問題は Eigen で解く。
入力の比誘電率は実部だけを使う (モードは無損失断面で定義する)。
*/

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <vector>

#include <Eigen/Dense>

#include "bpm/wabpm.h"

typedef std::complex<double> cplx;
typedef Eigen::MatrixXd Mat;
typedef Eigen::VectorXd Vec;

// 導波判定のしきい値 (= クラッド相当の neff^2) を n^2 スライスの境界から求める。
//
// 導波モードは開いた境界へ向かって減衰する必要があるので、境界セルの屈折率と
// 比較する。参照屈折率 W->n0 を使わないのは、n0 は位相基準の選択にすぎず、
// GRIN のように「n0 = 軸上最大値」を選ぶと全モードが誤って棄却されるため。
//
// 光は屈折率の高い側へ漏れるので、**向かい合う 2 辺では大きい方**を取る (基板と空気に挟まれた細線なら基板)。
// x 方向と y 方向では**小さい方**を取る。境界全体の最大値にすると、y 不変のスラブ導波路 (コアが y の上下端に
// 達する) のようにコアが境界へ接する構造で「しきい値 = コア屈折率」となり、正しいモードまで棄却される
// (data/slab_polarization.ofd がこれに該当する)。スラブ層が左右の端まで続くリブ導波路では、
// スラブ層のモードへの漏れまでは判定できない (しきい値は下限になる)。
// 対称境界 (symx/symy) の鏡像面 (ix = 0 / iy = 0) は物理境界ではないため除外する。
// 金属 (Re(n^2) < 0) だけで囲まれた構造では 0 (neff が実数) とする。
double wabpm_guided_threshold(const wabpm_params *W, const cplx *n2)
{
	const long Nx = W->Nx;
	const long Ny = W->Ny;
	double side[2] = {-HUGE_VAL, -HUGE_VAL};   // x の 2 辺、y の 2 辺の最大値
	for (long iy = 0; iy < Ny; iy++) {
		for (long ix = 0; ix < Nx; ix++) {
			const int on_xlo = (ix == 0) && !W->symx;
			const int on_xhi = (ix == Nx - 1);
			const int on_ylo = (iy == 0) && !W->symy;
			const int on_yhi = (iy == Ny - 1);
			if (!on_xlo && !on_xhi && !on_ylo && !on_yhi) continue;
			const double v = n2[ix + iy * Nx].real();
			if ((on_xlo || on_xhi) && (v > side[0])) side[0] = v;
			if ((on_ylo || on_yhi) && (v > side[1])) side[1] = v;
		}
	}
	return std::max(0.0, std::min(side[0], side[1]));
}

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

// H の固有値 l の近くにある 2 次元の不変部分空間の正規直交基底 (特異値の小さい 2 本)。
// 縮退した組では、固有ベクトルが平行になったり虚部が 0 になったりして 2 本目が失われることがある
static Mat pair_basis(const Mat &H, double l)
{
	const long m = H.rows();
	Eigen::JacobiSVD<Mat> svd(H - (l * Mat::Identity(m, m)), Eigen::ComputeFullV);
	return svd.matrixV().rightCols(2);
}

// 縮退した組 X (列) を op の対角化で並べ直し、大きい順にする。op : 組の中での 2 次形式の行列。戻り値は対角の値
static Vec align(Eigen::Ref<Mat> X, const Mat &op)
{
	const Mat Ms = X.transpose() * X;
	Eigen::GeneralizedSelfAdjointEigenSolver<Mat> gs((op + op.transpose()) / 2, Ms);
	if (gs.info() != Eigen::Success) return Vec();
	const Mat C = X;
	X = (C * gs.eigenvectors()).rowwise().reverse().eval();
	return gs.eigenvalues().reverse();
}

// nc : 成分数 (2 = 完全ベクトル [Ex, Ey], 1 = 半ベクトル / スカラー。演算子は W->pol)
static int find_modes(const wabpm_params *W, const cplx *n2, int nc, int nModes,
                      int maxIter, double tol, cplx *modes, double *neff, wabpm_mode_info *info)
{
	if (info != NULL) info->unconverged = info->complex_pairs = 0;
	const long Nx = W->Nx;
	const long Ny = W->Ny;
	const long N = Nx * Ny;
	const long M = nc * N;
	const int fv = (nc == 2);
	const int selfadj = !fv && (W->pol == 0);   // スカラーの演算子は対称行列
	if (nModes <= 0) return 0;

	std::vector<cplx> n2r((size_t)N);
	double vtop = 0;               // 求める neff^2 の上限の見積もり。誘電体だけなら n^2 の最大値
	for (long i = 0; i < N; i++) {
		n2r[i] = cplx(n2[i].real(), 0.0);
		vtop = std::max(vtop, n2[i].real());
	}
	// 金属と誘電体の境界の表面波は neff^2 = e1 e2 / (e1 + e2) (平らな境界) で、誘電体の n^2 より大きい
	for (long i = 0; !selfadj && (i < N); i++) {
		for (int d = 0; d < 2; d++) {
			if (d ? (i + Nx >= N) : (i % Nx == Nx - 1)) continue;
			const double e1 = n2r[i].real(), e2 = n2r[i + (d ? Nx : 1)].real();
			if ((e1 * e2 < 0) && (e1 + e2 < 0)) vtop = std::max(vtop, e1 * e2 / (e1 + e2));
		}
	}
	const double thr = wabpm_guided_threshold(W, &n2r[0]);
	if (!(vtop > thr)) return 0;

	// 基準を上限に取ると求める固有値 μ = k0^2 (neff^2 - vref) は 0 の近くの負値になり、
	// (1 - aP) が正定値に近いので前処理が安定する。a は ADI の最適値の目安である
	// スペクトルの下端 (導波域の幅) と上端 (格子の最大波数) の幾何平均の逆数の 3 倍
	// (石英細線・シリコン細線・通常のファイバで 1〜8 倍を比べ、反復が最も少ない付近)
	wabpm_params Q = *W, Qx, Qy;
	Q.pol = fv ? WABPM_POL_FULL : W->pol;
	Q.wideangle = 0;
	Q.damp = 0;
	Q.gxm = Q.gxp = Q.gym = Q.gyp = NULL;
	const double k02 = Q.k0 * Q.k0;
	const double lmax = 4 / (W->dx * W->dx) + 4 / (W->dy * W->dy);
	double vref = 0;
	auto set_ref = [&](double v) {
		vref = v;
		Q.n0 = std::sqrt(v);
		Q.dz = 4 * Q.k0 * Q.n0 * 3 / std::sqrt(k02 * (v - thr) * lmax);
		// 前処理は対角ブロック (Ex : x 方向 Stern, Ey : y 方向 Stern) だけで足りる
		Qx = Qy = Q;
		if (fv) Qx.pol = 1;
		Qy.pol = 2;
		Qy.symx = wabpm_flip_sym(W->symx);   // Ey は Ex と逆のパリティ
		Qy.symy = wabpm_flip_sym(W->symy);
	};
	set_ref(vtop);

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
	std::vector<int> pair;          // 1, 2 = 複素共役対の実部・虚部, 0 = 実数の固有値
	std::vector<long> sel;          // 返すモードの列番号 (縮退した組の残りを含めて nModes 本を超えることがある)
	int ncplx = 0, want = 0;
	// 演算子は構造の対称性を保つので、途中で落とした対称性のモードは戻ってこない (リング形のコアや 3 x 3 のコアの列で
	// 上位のモードを見落とす)。初めの nfull 回は初期空間の全部を改良し、その間は打ち切らない
	const int nfull = 6;
	for (int it = 0; it < maxIter; it++) {
		const long m = V.cols();
		const long nadd = std::max((long)nModes + 4 + ncplx, (it < nfull) ? (long)T.cols() : 0);   // 収束を速めるため 4 本余分に持つ
		const long nb = std::min(nadd, M);
		const long mmax = std::min(std::max(6 * nb, (long)48), M);
		const long nk = std::min(nb, m);
		const Mat H = V.transpose() * AV;
		std::vector<cplx> ev((size_t)m);
		Mat Yr(m, m), Yi = Mat::Zero(m, m);
		if (selfadj) {
			Eigen::SelfAdjointEigenSolver<Mat> es((H + H.transpose()) / 2);
			if (es.info() != Eigen::Success) break;
			for (long i = 0; i < m; i++) ev[i] = es.eigenvalues()(i);
			Yr = es.eigenvectors();
		}
		else {
			Eigen::EigenSolver<Mat> es(H);
			if (es.info() != Eigen::Success) break;
			for (long i = 0; i < m; i++) ev[i] = es.eigenvalues()(i);
			Yr = es.eigenvectors().real();
			Yi = es.eigenvectors().imag();
		}
		// 実部の大きい順 (複素共役対は虚部が正のものが先)
		std::vector<long> ord((size_t)m);
		for (long i = 0; i < m; i++) ord[i] = i;
		std::stable_sort(ord.begin(), ord.end(), [&](long a, long b) { return ev[a].real() > ev[b].real(); });
		Mat Y(m, nk);
		mu.resize(nk);
		pair.assign((size_t)nk, 0);
		for (long j = 0; j < nk; j++) {
			const cplx l = ev[ord[j]];
			mu(j) = l.real();
			// 複素共役対は実部・虚部で同じ不変部分空間を張る
			// (虚部は組の 1 本目の固有ベクトルのもの。2 本目はその共役で符号が逆)
			if (l.imag() < 0) Y.col(j) = -Yi.col(ord[j]);
			else              Y.col(j) = Yr.col(ord[j]);
			// 導波域にも、格子の粗い高屈折率差の構造では複素の固有値が現れる。伝搬定数が複素で導波モードではない
			// ので返さないが、その下の実数のモードは探し続ける。丸めで付いた小さな虚部は実数とみなす
			if ((l.imag() < 0) && (-l.imag() / k02 > tol) && (j > 0) && (ev[ord[j - 1]] == std::conj(l))) {
				Y.col(j - 1) = Yr.col(ord[j - 1]);   // 実部と虚部は同じ倍率のまま使う
				pair[j - 1] = 1;
				pair[j] = 2;
				continue;
			}
			const double yn = Y.col(j).norm();
			if (yn > 0) Y.col(j) /= yn;
			if ((j > 0) && (pair[j - 1] == 0) && ((mu(j - 1) - mu(j)) / k02 < tol)
			 && (!(yn > 1e-8) || (std::fabs(Y.col(j).dot(Y.col(j - 1))) > 1 - 1e-8))) {
				Y.middleCols(j - 1, 2) = pair_basis(H, mu(j));
			}
		}
		X = V * Y;
		const Mat AX = AV * Y;
		Mat R = AX - X * mu.asDiagonal();
		// 残差を neff^2 の単位で評価する
		res.assign((size_t)nk, 0);
		ncplx = 0;
		for (long j = 0; j < nk; j++) {
			if (pair[j] == 1) {
				// P (u + iv) = (mu + i w)(u + iv)
				const double w = ev[ord[j]].imag();
				R.col(j) += w * X.col(j + 1);
				R.col(j + 1) -= w * X.col(j);
				res[j] = std::hypot(R.col(j).norm(), R.col(j + 1).norm())
				       / std::hypot(X.col(j).norm(), X.col(j + 1).norm()) / k02;
				ncplx += 2;
			}
			else {
				res[j] = (pair[j] == 2) ? res[j - 1] : (R.col(j).norm() / X.col(j).norm() / k02);
			}
		}
		// 狭いすきまや薄膜の表面波は見積もりより neff が大きい。基準を上げてやり直す
		if ((mu(0) > 0) && (res[0] < 5 * mu(0) / k02)) {
			set_ref(vref + 1.5 * mu(0) / k02);
			AV = applyP(V);
			continue;
		}
		// 上位から連続して収束した導波モードを選ぶ。最後のモードが縮退した組の途中なら、組の残りも収束させる
		// (組の向きは全員がそろわないと決まらない)
		sel.clear();
		int counting = 1;
		want = 0;
		for (long j = 0; j < nk; j++) {
			const double v = mu(j) / k02 + vref;
			if ((long)sel.size() >= nModes) {
				if (pair[j] || (mu(sel.back()) - mu(j)) / k02 > WABPM_DEGENERATE + (10 * res[j])) break;
				if (res[j] >= tol) { want++; break; }
				if ((mu(sel.back()) - mu(j)) / k02 < WABPM_DEGENERATE) sel.push_back(j);
				continue;
			}
			// 導波モードでないと確定したもの (残差より十分下) は追わない
			if (v + res[j] <= thr) break;
			if (!(res[j] < tol)) { want++; counting = 0; }
			else if (!(v > thr)) counting = 0;
			else if (counting && !pair[j]) sel.push_back(j);
		}
		if (!want && (it >= nfull)) break;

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
	if (info != NULL) {
		info->unconverged = ((long)sel.size() < nModes) ? want : 0;
		for (size_t j = 0; j < pair.size(); j++) {
			if ((pair[j] == 1) && (mu((long)j) / k02 + vref > thr)) info->complex_pairs++;
		}
	}
	const long ns = (long)sel.size();
	if (ns == 0) return 0;
	Mat Z(M, ns);
	for (long j = 0; j < ns; j++) Z.col(j) = X.col(sel[j]);

	// 縮退した組の中では任意の線形結合が返るので、向きを揃える。
	//   完全ベクトル : Ex の電力比が大きい順 (HE11 なら 1 本目が x 偏波、2 本目が y 偏波)
	//   Ex の比で決まらない組とスカラー / 半ベクトル : 構造の中心を通る x 軸の上に強い順
	//   (LP11 なら x 方向に並ぶ 2 つの山が 1 本目)
	for (long s = 0; s < ns; ) {
		long e = s + 1;
		while ((e < ns) && (mu(sel[s]) - mu(sel[e])) / k02 < WABPM_DEGENERATE) e++;
		Vec g = Vec::Zero(e - s);
		if (fv && (e - s > 1)) {
			g = align(Z.middleCols(s, e - s), Z.block(0, s, N, e - s).transpose() * Z.block(0, s, N, e - s));
			if (g.size() == 0) g = Vec::LinSpaced(e - s, e - s, 1);
		}
		for (long p = s; p < e; ) {
			long q = p + 1;
			while ((q < e) && (std::fabs(g(q - s) - g(p - s)) < 1e-6)) q++;
			if (q - p > 1) {
				Vec row = Vec::Zero(Ny);
				for (long k = p; k < q; k++) {
					for (long i = 0; i < M; i++) row((i % N) / Nx) += Z(i, k) * Z(i, k);
				}
				double c = 0, r = 0;
				for (long iy = 0; iy < Ny; iy++) c += iy * row(iy) / row.sum();
				if (W->symy) c = -0.5;
				for (long iy = 0; iy < Ny; iy++) r += (iy - c) * (iy - c) * row(iy) / row.sum();
				Mat T1 = Z.block(0, p, N, q - p);
				for (long i = 0; i < N; i++) {
					const double y = (i / Nx) - c;
					T1.row(i) *= std::exp(-(y * y) / (0.0625 * r));      // 幅は広がり (rms) の 1/4
				}
				align(Z.middleCols(p, q - p), Z.block(0, p, N, q - p).transpose() * T1);
			}
			p = q;
		}
		s = e;
	}
	const int nret = (int)std::min(ns, (long)nModes);
	for (int j = 0; j < nret; j++) {
		// 符号は最大振幅の点を正にして決める。対称なモードでは同じ振幅の点が複数あり、
		// 丸め (スレッド数) で選ばれる点が変わるので、ほぼ最大の点のうち先頭を使う
		const double amax = Z.col(j).cwiseAbs().maxCoeff();
		long im = 0;
		while (std::fabs(Z(im, j)) < 0.9999 * amax) im++;
		Z.col(j) *= ((Z(im, j) < 0) ? -1.0 : 1.0) / Z.col(j).norm();
		for (long i = 0; i < M; i++) modes[(size_t)j * M + i] = Z(i, j);
		neff[j] = std::sqrt(mu(sel[j]) / k02 + vref);
	}
	return nret;
}

int wabpm_fv_find_modes(const wabpm_params *W, const cplx *n2, int nModes,
                        int maxIter, double tol, cplx *modes, double *neff, wabpm_mode_info *info)
{
	return find_modes(W, n2, 2, nModes, maxIter, tol, modes, neff, info);
}

int wabpm_sv_find_modes(const wabpm_params *W, const cplx *n2, int nModes,
                        int maxIter, double tol, cplx *modes, double *neff, wabpm_mode_info *info)
{
	return find_modes(W, n2, 1, nModes, maxIter, tol, modes, neff, info);
}

// 偏波角 angle [rad] の基本モード。モードは番号でなく形で選ぶ : 屈折率差の大きい細線では y 偏波の基本モードが
// 2 番目以降になり、幅が広いと x 偏波の高次モードより下に来る。
//
// 目標は半ベクトルの x (y) 偏波の基本モード φx (φy)。固有モードのうち φx, φy との重なりが大きいものを選び、
// その線形結合で φx, φy に最も近い界をそれぞれ作って cos, sin で足す。固有モードを直接 cos, sin で足すと、
// 偏波の軸が x, y から傾いた構造 (中心が格子からずれた円形コアなど) で角度がずれ、縮退した複数のコアでは
// 同じ偏波の 2 本を足してしまう
int wabpm_fv_find_mode(const wabpm_params *W, const cplx *n2, double angle, int maxIter, double tol,
                       cplx *Ex, cplx *Ey, wabpm_fv_mode *info,
                       int K0, int nf0, const cplx *md0, const double *ne0)
{
	const long N = (long)W->Nx * W->Ny;
	const double w[2] = {std::cos(angle), std::sin(angle)};
	const int need[2] = {std::fabs(w[0]) > 1e-9, std::fabs(w[1]) > 1e-9};
	wabpm_fv_mode tmp;
	if (info == NULL) info = &tmp;
	*info = wabpm_fv_mode();
	Vec phi[2];
	for (int p = 0; p < 2; p++) {
		// 鏡像面があると偏波の軸は傾かないので、使う偏波だけを調べる
		// (もう一方の偏波は、この対称性では基本モードにならない)
		if (!need[p] && (W->symx || W->symy)) continue;
		wabpm_params Q = *W;
		Q.pol = p + 1;
		if (p == 1) { Q.symx = wabpm_flip_sym(W->symx); Q.symy = wabpm_flip_sym(W->symy); }
		double ns;
		std::vector<cplx> f((size_t)N);
		wabpm_mode_info mi;
		if (wabpm_sv_find_modes(&Q, n2, 1, maxIter, tol, &f[0], &ns, &mi)) {
			phi[p].resize(N);
			for (long i = 0; i < N; i++) phi[p](i) = f[i].real();
		}
		else if (need[p]) {
			info->missing |= 1 << p;
			info->unconverged += mi.unconverged;
		}
	}
	const int usable[2] = {need[0] && (phi[0].size() > 0), need[1] && (phi[1].size() > 0)};
	if (!usable[0] && !usable[1]) return 0;

	std::vector<cplx> mdv;
	std::vector<double> nev;
	int K = (K0 > 0) ? K0 : 2, nf = nf0;
	const cplx *md = md0;
	const double *ne = ne0;
	Mat F;                       // 選んだ固有モード (Ex, Ey の順)
	std::vector<int> sel;        // その番号
	Vec a[2];
	double cap[2];               // φx, φy のうち選んだモードで表せる割合
	for (int first = 1; ; first = 0, K *= 2) {
		if (!first || (K0 <= 0)) {
			mdv.assign((size_t)K * 2 * N, cplx(0.0));
			nev.assign((size_t)K, 0.0);
			wabpm_mode_info mi;
			nf = wabpm_fv_find_modes(W, n2, K, maxIter, tol, &mdv[0], &nev[0], &mi);
			info->unconverged = mi.unconverged;
			md = &mdv[0];
			ne = &nev[0];
		}
		Mat c = Mat::Zero(2, nf);
		sel.clear();
		for (int j = 0; j < nf; j++) {
			for (int p = 0; p < 2; p++) {
				const cplx *e = &md[((size_t)j * 2 + p) * N];
				for (long i = 0; i < phi[p].size(); i++) c(p, j) += phi[p](i) * e[i].real();
			}
			if (c.col(j).squaredNorm() > 0.1) sel.push_back(j);
		}
		const long ns = (long)sel.size();
		F.resize(2 * N, ns);
		for (long k = 0; k < ns; k++) {
			for (long i = 0; i < 2 * N; i++) F(i, k) = md[(size_t)sel[k] * 2 * N + i].real();
		}
		const Mat G = F.transpose() * F;
		int more = 0;
		for (int p = 0; p < 2; p++) {
			cap[p] = 0;
			a[p] = Vec::Zero(ns);
			if (phi[p].size() == 0) continue;
			Vec b = Vec::Zero(ns);
			for (long k = 0; k < ns; k++) b(k) = c(p, sel[k]);
			if (ns > 0) {
				a[p] = G.ldlt().solve(b);
				cap[p] = b.dot(a[p]);
			}
			// 使わない偏波でも、選んだモードに混ざっていれば (偏波の軸が傾いていれば) 相手のモードが要る
			if ((cap[p] < 0.8) && (need[p] || (b.squaredNorm() > 0.01))) more = 1;
		}
		if (!more || (nf < K) || (K >= 32)) break;     // まだ求めていないモードがあれば続ける
	}
	Vec t = Vec::Zero((long)sel.size());
	for (int p = 0; p < 2; p++) {
		if (usable[p] && (cap[p] >= 0.5)) t += (w[p] / std::sqrt(cap[p])) * a[p];
		else if (need[p]) info->missing |= 1 << p;
	}
	const double tn = t.squaredNorm();
	if (!(tn > 0)) return 0;
	for (long k = 0; k < t.size(); k++) if (t(k) * t(k) < 1e-10 * tn) t(k) = 0;
	Vec E = F * t;
	E /= E.norm();
	for (long i = 0; i < N; i++) { Ex[i] = E(i); Ey[i] = E(N + i); }
	info->eyfrac = E.tail(N).squaredNorm();
	// 使ったモード : neff がほぼ同じ (差 1e-6 未満) ものはまとめ、電力の割合の大きい 2 組を返す
	for (long k = 0; k < t.size(); ) {
		double f = 0, n0 = ne[sel[k]];
		long e = k;
		for (; (e < t.size()) && (n0 - ne[sel[e]] < 1e-6); e++) f += t(e) * t(e) / t.squaredNorm();
		k = e;
		if (f < 1e-3) continue;
		if (info->n == 2) {
			const int l = (info->frac[0] < info->frac[1]) ? 0 : 1;
			if (f <= info->frac[l]) continue;
			if (l == 0) { info->neff[0] = info->neff[1]; info->frac[0] = info->frac[1]; }
			info->n = 1;
		}
		info->neff[info->n] = n0;
		info->frac[info->n++] = f;
	}
	return info->n;
}

// 使ったモードの説明 (ログ用)。2 組あるときは割合とうなりの長さを加える
int wabpm_fv_describe(const wabpm_fv_mode *m, double k0, char *str)
{
	int len = std::sprintf(str, "neff = %.6f", m->neff[0]);
	if (m->n > 1) {
		len += std::sprintf(str + len, " (%.1f%%) + %.6f (%.1f%%), beat length = %.3e [m]", 100 * m->frac[0],
		                    m->neff[1], 100 * m->frac[1], 2 * 3.14159265358979 / (k0 * (m->neff[0] - m->neff[1])));
	}
	return len;
}
