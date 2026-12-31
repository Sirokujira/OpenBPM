/*
setup.c

setup
*/

#include "obpm.h"
#include "obpm_prototype.h"

extern void setupId_vector(void);
extern void setupId_surface_vector(void);
extern void setup_material_vector(void);
extern void setupId_surface(void);
//extern void debugId(void);
//extern void debugId2(void);

// time step
static void setup_timestep(void)
{
	double dxmin = fabs(Xn[1] - Xn[0]);
	for (int i = 1; i < Nx; i++) {
		dxmin = MIN(dxmin, fabs(Xn[i + 1] - Xn[i]));
	}

	double dymin = fabs(Yn[1] - Yn[0]);
	for (int j = 1; j < Ny; j++) {
		dymin = MIN(dymin, fabs(Yn[j + 1] - Yn[j]));
	}

	double dzmin = fabs(Zn[1] - Zn[0]);
	for (int k = 1; k < Nz; k++) {
		dzmin = MIN(dzmin, fabs(Zn[k + 1] - Zn[k]));
	}

	Dt = 1 / sqrt(1 / (dxmin * dxmin) + 1 / (dymin * dymin) + 1 / (dzmin * dzmin)) / SPEED_OF_LIGHT;
	//printf("%e %e %e %e\n", dxmin, dymin, dzmin, Dt);
}


// pulse width
static void setup_pulsewidth(void)
{
	double f0;
	if      (NFreq1 > 0) {
		f0 = (Freq1[0] + Freq1[NFreq1 - 1]) / 2;
	}
	else if (NFreq2 > 0) {
		f0 = (Freq2[0] + Freq2[NFreq2 - 1]) / 2;
	}
	else {
		f0 = 1 / (20 * Dt);
	}

	Tw = 1.27 / f0;
	//printf("f0=%e Tw=%e\n", f0, Tw);
}


// material parameters
static void setup_material(void)
{
	// air
	C1[0] = 1;
	C2[0] = 1;
	D1[0] = 1;
	D2[0] = 1;

	// PEC
	C1[1] = 0;
	C2[1] = 0;
	D1[1] = 0;
	D2[1] = 0;

	for (int m = 2; m < NMaterial; m++) {
		if      (Material[m].type == 1) {
			const double denom = Material[m].epsr + (Material[m].esgm * ETA0 * SPEED_OF_LIGHT * Dt);
			C1[m] = (real_t)(Material[m].epsr / denom);
			C2[m] = (real_t)(1 / denom);
		}
		else if (Material[m].type == 2) {
			const double einf = Material[m].einf;
			const double ae   = Material[m].ae;
			const double be   = Material[m].be;
			const double ce   = Material[m].ce;
			const double ke = exp(-ce * Dt);
			const double xi0 = (ae * Dt) + (be / ce) * (1 - ke);
			const double denom = einf + xi0;
			C1[m] = (real_t)(einf / denom);
			C2[m] = (real_t)(1    / denom);
		}
	}

	for (int m = 2; m < NMaterial; m++) {
		const double denom = Material[m].amur + (Material[m].msgm / ETA0 * SPEED_OF_LIGHT * Dt);
		D1[m] = (real_t)(Material[m].amur / denom);
		D2[m] = (real_t)(1 / denom);
	}
/*
	// debug
	for (int m = 0; m < NMaterial; m++) {
		printf("%d %e %e %e %e\n", m, C1[m], C2[m], D1[m], D2[m]);
	}
*/
}


// mesh factor : c * dt / d
static void setup_mesh(void)
{
	double cdt = SPEED_OF_LIGHT * Dt;

	for (int i = 1; i < Nx; i++) {
		RXn[i] = (real_t)(cdt / ((Xn[i + 1] - Xn[i - 1]) / 2));
	}
	for (int j = 1; j < Ny; j++) {
		RYn[j] = (real_t)(cdt / ((Yn[j + 1] - Yn[j - 1]) / 2));
	}
	for (int k = 1; k < Nz; k++) {
		RZn[k] = (real_t)(cdt / ((Zn[k + 1] - Zn[k - 1]) / 2));
	}

	RXn[0]  = (real_t)(cdt / (Xn[1]  - Xn[0]));
	RYn[0]  = (real_t)(cdt / (Yn[1]  - Yn[0]));
	RZn[0]  = (real_t)(cdt / (Zn[1]  - Zn[0]));
	RXn[Nx] = (real_t)(cdt / (Xn[Nx] - Xn[Nx - 1]));
	RYn[Ny] = (real_t)(cdt / (Yn[Ny] - Yn[Ny - 1]));
	RZn[Nz] = (real_t)(cdt / (Zn[Nz] - Zn[Nz - 1]));
/*
	// debug
	for (int i = 0; i <= Nx; i++) {
		printf("RXn[%d]=%.5f\n", i, RXn[i]);
	}
	for (int j = 0; j <= Ny; j++) {
		printf("RYn[%d]=%.5f\n", j, RYn[j]);
	}
	for (int k = 0; k <= Nz; k++) {
		printf("RZn[%d]=%.5f\n", k, RZn[k]);
	}
*/
	for (int i = 0; i < Nx; i++) {
		RXc[i] = (real_t)(cdt / (Xn[i + 1] - Xn[i]));
	}
	for (int j = 0; j < Ny; j++) {
		RYc[j] = (real_t)(cdt / (Yn[j + 1] - Yn[j]));
	}
	for (int k = 0; k < Nz; k++) {
		RZc[k] = (real_t)(cdt / (Zn[k + 1] - Zn[k]));
	}
/*
	// debug
	for (int i = 0; i < Nx; i++) {
		printf("RXc[%d]=%.5f\n", i, RXc[i]);
	}
	for (int j = 0; j < Ny; j++) {
		printf("RYc[%d]=%.5f\n", j, RYc[j]);
	}
	for (int k = 0; k < Nz; k++) {
		printf("RZc[%d]=%.5f\n", k, RZc[k]);
	}
*/
}


// Mur factor
double factorMur(double d, id_t m)
{
	if (m != PEC) {
		const double vdt = (SPEED_OF_LIGHT * Dt) / sqrt(Material[m].epsr * Material[m].amur);
		return (vdt - d) / (vdt + d);
	}
	else {
		return -1;
	}
}


// 材料 m の角周波数 omega での複素屈折率 n = nr - i*ni (ni > 0 が損失)。CPU / CUDA の BPM で共用
//   type 1 : eps = epsr - i*esgm/(omega*eps0)
//   type 2 : eps = einf + ae/(i*omega) + be/(ce + i*omega)
//            FDTD の感受率 chi(t) = ae + be*exp(-ce*t) (setupDispersion.c) の exp(+i*omega*t) での周波数応答
void bpm_material_index(int64_t m, double omega, double *nr, double *ni)
{
	double epsr, s;
	if (Material[m].type == 2) {
		const double ae = Material[m].ae;
		const double be = Material[m].be;
		const double ce = Material[m].ce;
		const double den = (ce * ce) + (omega * omega);
		epsr = Material[m].einf + (be * ce / den);
		s = (ae / omega) + (be * omega / den);
	}
	else {
		epsr = Material[m].epsr;
		s = Material[m].esgm / (omega * EPS0);
	}
	const double mag = sqrt((epsr * epsr) + (s * s));
	// 大きい方を平方根で、小さい方を積 nr * ni = s / 2 から求める。両方を平方根で求めると、
	// 弱い吸収では mag - epsr が桁落ちする (約 1 dB/m で 1 割の誤差、0.2 dB/m では 0 になる)
	if (epsr >= 0) {
		*nr = sqrt((mag + epsr) / 2);
		*ni = (*nr > 0) ? (s / (2 * *nr)) : 0;
	}
	else {
		*ni = copysign(sqrt((mag - epsr) / 2), s);
		*nr = fabs(s / (2 * *ni));
	}
}


// 計算の方式に向かない材料の警告 (CPU / CUDA の BPM で共用)
//   近軸 (既定) + 金属 : 屈折率の項と回折を交互に解くので、|n^2| の大きい金属では z の刻みをかなり細かく
//     しないと損失が大きく出る (金クラッドのスラブで dz = 12.5 nm でも固有値の 2.3 倍。wideangle = 2 は
//     dz = 50 nm で 8% 以内)
//   wideangle = 1 + 大きな屈折率差 : x, y を分けて解くときの誤差で、無損失でも |E|^2 の和が増減する。
//     dz を細かくしても減らない (屈折率の比 1.11 で 0.5% 以下、1.25 で 3% 程度、2 以上で数 % 〜 4.6 倍)
// rip : ripfile の屈折率 (nrip 個。使わないときは NULL)。指定されたときは材料の代わりにその範囲を使う
void bpm_check_scheme(FILE *fp, double k0, const float *rip, size_t nrip)
{
	char str[BUFSIZ];
	const int paraxial = !(BPM.pol || BPM.wideangle || (BPM.evdamp > 0));
	double nmin = 0, nmax = 0;

	for (size_t i = 0; (rip != NULL) && (i < nrip); i++) {
		nmin = (i > 0) ? MIN(nmin, rip[i]) : rip[i];
		nmax = MAX(nmax, rip[i]);
	}
	for (int64_t m = 0; (m < NMaterial) && (rip == NULL); m++) {
		int used = 0;
		for (int64_t n = 0; n < NGeometry; n++) {
			if ((int64_t)Geometry[n].m == m) used = 1;
		}
		if (!used) continue;
		double nr, ni;
		bpm_material_index(m, k0 * SPEED_OF_LIGHT, &nr, &ni);
		if (ni > 0.5 * nr) {   // 導電率だけで与えた金属は ni が nr をわずかに下回る
			if (paraxial) {
				snprintf(str, sizeof(str), "*** warning : material #%d is metallic or strongly absorbing (n = %.4f - %.4fi). The default paraxial"
				         " scheme overestimates its loss unless dz is very small. Use wideangle = 2 or check the"
				         " convergence in dz.", (int)m, nr, ni);
				printf("%s\n", str);
				if (fp != NULL) fprintf(fp, "%s\n", str);
			}
			continue;
		}
		nmin = (nmax > 0) ? MIN(nmin, nr) : nr;
		nmax = MAX(nmax, nr);
	}

	if ((BPM.wideangle == 1) && (BPM.pol == 0) && (Nx > 1) && (Ny > 1) && (nmax > 1.2 * nmin)) {   // 2 次元では分離の誤差が無い
		snprintf(str, sizeof(str), "*** warning : wideangle = 1 does not conserve power at this index contrast (%.3f / %.3f)."
		         " Reducing dz does not help. Use wideangle = 2.", nmax, nmin);
		printf("%s\n", str);
		if (fp != NULL) fprintf(fp, "%s\n", str);
	}
}


// 参照屈折率 n0 と入射ビームの傾きが計算に使える値かを確認し、使えなければ警告する (CPU / CUDA の BPM で共用)
//   k0 : 真空の波数, ni : n0 を材料から決めたときの虚部 (refindex 指定時は 0), fp : ログ (無ければ NULL)
void bpm_check_reference(FILE *fp, double k0, double n0, double ni)
{
	char str[BUFSIZ];

	if (ni > 0.1 * n0) {
		snprintf(str, sizeof(str), "*** warning : refindex is omitted and the material at the center of the domain is"
		         " strongly absorbing (n = %.4f - %.4fi), so n_0 = %.4f is not a meaningful reference."
		         " Specify 'refindex' (e.g. the index of the surrounding medium).", n0, ni, n0);
		printf("%s\n", str);
		if (fp != NULL) fprintf(fp, "%s\n", str);
	}

	// 波面の傾きによるセル間の位相差。pi を超えると折り返して別の向きのビームになり、
	// pi/2 でも差分の誤差で横方向の速さが sin(p)/p = 0.64 倍になる
	const double px = k0 * n0 * fabs(sin(BPM.tiltx * DTOR)) * (Xn[Nx] - Xn[0]) / Nx;
	const double py = k0 * n0 * fabs(sin(BPM.tilty * DTOR)) * (Yn[Ny] - Yn[0]) / Ny;
	if (MAX(px, py) > PI / 2) {
		snprintf(str, sizeof(str), "*** warning : the mesh is too coarse for beamtilt (phase step %.2f rad per cell,"
		         " should be well below pi/2). The beam direction will be wrong.", MAX(px, py));
		printf("%s\n", str);
		if (fp != NULL) fprintf(fp, "%s\n", str);
	}
}


// setup
// BPM 専用のセットアップ (obpm / obpm_cuda 用)
//
// BPM は FDTD の時間更新を一切行わないため、setup() のうち
//   - Yee 格子の材料 ID (setupId / setupId_surface / *_vector)
//   - 分散性材料テーブル (setupDispersion)
//   - 吸収境界 (Mur / PML) の係数配列
// は使われない (これらの配列を参照するのは efeed / updateE*/H* / setupMur* /
// setupPml* / setup_vector といった FDTD 専用コードだけ)。
// BPM の屈折率分布はセル中心で独自にラスタライズする (solve_bpm の bpmIdPoint)。
//
// 領域が大きいと ID ラスタライズと分散走査だけで実行時間の半分近くを占めるため、
// BPM ではこれらを行わない。obpm.out (FDTD 形式) の内容は変わらない
// (writeout が書くのは DFT 配列・Surface・給電情報で、ID 配列は含まない)。
void setup_bpm(void)
{
	// time step (default value)
	if (Dt < 1e-20) {
		setup_timestep();
	}

	// pulse width (default value)
	if (Tw < 1e-20) {
		setup_pulsewidth();
	}

	// material factor (材料数ぶんの小さなテーブル)
	setup_material();

	// mesh factor
	setup_mesh();

	// setup DFT factor
	setupDft();
}


void setup(void)
{
	// time step (default value)
	if (Dt < 1e-20) {
		setup_timestep();
	}

	// pulse width (default value)
	if (Tw < 1e-20) {
		setup_pulsewidth();
	}

	// material ID
	setupId();
	//debugId2();
	if (VECTOR) {
		setupId_vector();
		setupId_surface_vector();
	}
	else {
		setupId_surface();
	}
	//debugId2();
	//debugId();

	// material factor
	setup_material();
	if (VECTOR) {
		setup_material_vector();
	}

	// dispersion
	setupDispersion();

	// mesh factor
	setup_mesh();

	// ABC arrays
	if      (iABC == 0) {
		setupMurHx(1);
		setupMurHy(1);
		setupMurHz(1);
	}
	else if (iABC == 1) {
		setupPmlEx(1);
		setupPmlEy(1);
		setupPmlEz(1);
		setupPmlHx(1);
		setupPmlHy(1);
		setupPmlHz(1);
		setupPml();
	}

	// setup DFT factor
	setupDft();
}
