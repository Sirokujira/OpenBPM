/*
readout.c

read obpm.out
*/

#include "obpm.h"

// 読み込んだ要素数の合計と、失敗したかどうか (ファイルが途中で切れている、メモリ不足)
static size_t num;
static int    err;

// 読み込む。一度でも失敗したら以降は読まない
static void get(void *data, size_t size, size_t n, FILE *fp)
{
	if (err || (n == 0)) return;
	const size_t m = fread(data, size, n, fp);
	num += m;
	if (m != n) err = 1;
}

// 配列を確保して読み込む
static void *load(size_t size, size_t n, FILE *fp)
{
	if (err) return NULL;
	void *data = malloc((n > 0) ? (size * n) : 1);
	if (data == NULL) {
		err = 1;
		return NULL;
	}
	get(data, size, n, fp);
	return data;
}

// obpm.out を読む。正常なら 0、壊れたファイルなら 1 を返す
int readout(FILE *fp)
{
	num = 0;
	err = 0;

	get(Title,           sizeof(char),        256, fp);
	get(&Nx,             sizeof(int),         1,   fp);
	get(&Ny,             sizeof(int),         1,   fp);
	get(&Nz,             sizeof(int),         1,   fp);
	get(&Ni,             sizeof(int),         1,   fp);
	get(&Nj,             sizeof(int),         1,   fp);
	get(&Nk,             sizeof(int),         1,   fp);
	get(&N0,             sizeof(int),         1,   fp);
	get(&NN,             sizeof(int64_t),     1,   fp);
	get(&NFreq1,         sizeof(int),         1,   fp);
	get(&NFreq2,         sizeof(int),         1,   fp);
	get(&NFeed,          sizeof(int),         1,   fp);
	get(&NPoint,         sizeof(int),         1,   fp);
	get(&Niter,          sizeof(int),         1,   fp);
	get(&Ntime,          sizeof(int),         1,   fp);
	get(&Solver.maxiter, sizeof(int),         1,   fp);
	get(&Solver.nout,    sizeof(int),         1,   fp);
	get(&Dt,             sizeof(double),      1,   fp);
	get(&NGline,         sizeof(int),         1,   fp);
	get(&IPlanewave,     sizeof(int),         1,   fp);
	get(&Planewave,      sizeof(planewave_t), 1,   fp);
	Title[sizeof(Title) - 1] = '\0';

	// obpm.out でないファイルを読んだとき、でたらめな大きさの配列を確保しないための検査
	if (err || (Nx <= 0) || (Ny <= 0) || (Nz <= 0) || (NN <= 0) ||
	    (NFreq1 < 0) || (NFreq2 < 0) || (NFeed < 0) || (NPoint < 0) ||
	    (Niter < 0) || (Solver.maxiter < 0) || (NGline < 0)) {
		return 1;
	}

	const size_t nx = (size_t)Nx;
	const size_t ny = (size_t)Ny;
	const size_t nz = (size_t)Nz;
	const size_t nn = (size_t)NN;
	const size_t nfeed = (size_t)NFeed;
	const size_t npoint = (size_t)NPoint;
	const size_t nwave = (size_t)Solver.maxiter + 1;

	Xn     =         (double *)load(sizeof(double),      nx + 1,             fp);
	Yn     =         (double *)load(sizeof(double),      ny + 1,             fp);
	Zn     =         (double *)load(sizeof(double),      nz + 1,             fp);
	Xc     =         (double *)load(sizeof(double),      nx,                 fp);
	Yc     =         (double *)load(sizeof(double),      ny,                 fp);
	Zc     =         (double *)load(sizeof(double),      nz,                 fp);
	Eiter  =         (double *)load(sizeof(double),      Niter,              fp);
	Hiter  =         (double *)load(sizeof(double),      Niter,              fp);
	VFeed  =         (double *)load(sizeof(double),      nfeed * nwave,      fp);
	IFeed  =         (double *)load(sizeof(double),      nfeed * nwave,      fp);
	VPoint =         (double *)load(sizeof(double),      npoint * nwave,     fp);
	Freq1  =         (double *)load(sizeof(double),      NFreq1,             fp);
	Freq2  =         (double *)load(sizeof(double),      NFreq2,             fp);
	Feed   =         (feed_t *)load(sizeof(feed_t),      nfeed,              fp);
	Zin    =    (d_complex_t *)load(sizeof(d_complex_t), nfeed * NFreq1,     fp);
	Ref    =         (double *)load(sizeof(double),      nfeed * NFreq1,     fp);
	Pin[0] =         (double *)load(sizeof(double),      nfeed * NFreq2,     fp);
	Pin[1] =         (double *)load(sizeof(double),      nfeed * NFreq2,     fp);
	Spara  =    (d_complex_t *)load(sizeof(d_complex_t), npoint * NFreq1,    fp);
	Gline  = (double (*)[2][3])load(sizeof(double),      (size_t)NGline * 6, fp);

	get(&NSurface, sizeof(int), 1, fp);
	if (err || (NSurface < 0)) return 1;
	Surface = (surface_t *)load(sizeof(surface_t), NSurface, fp);

	d_complex_t ***surf[] = {&SurfaceEx, &SurfaceEy, &SurfaceEz, &SurfaceHx, &SurfaceHy, &SurfaceHz};
	for (int m = 0; m < 6; m++) {
		*surf[m] = (d_complex_t **)malloc((size_t)(NFreq2 + 1) * sizeof(d_complex_t *));
		if (*surf[m] == NULL) return 1;
	}
	for (int ifreq = 0; ifreq < NFreq2; ifreq++) {
		for (int m = 0; m < 6; m++) {
			(*surf[m])[ifreq] = (d_complex_t *)load(sizeof(d_complex_t), NSurface, fp);
		}
	}

	float **near3d[] = {
		&cEx_r, &cEx_i, &cEy_r, &cEy_i, &cEz_r, &cEz_i,
		&cHx_r, &cHx_i, &cHy_r, &cHy_i, &cHz_r, &cHz_i};
	for (int m = 0; m < 12; m++) {
		*near3d[m] = err ? NULL : (float *)malloc((nn * NFreq2 + 1) * sizeof(float));
		if (*near3d[m] == NULL) return 1;
	}
	for (int ifreq = 0; ifreq < NFreq2; ifreq++) {
		for (int m = 0; m < 12; m++) {
			get(*near3d[m] + (nn * ifreq), sizeof(float), nn, fp);
		}
	}

	// 末尾 : 書き込んだ要素数の合計
	size_t num0 = 0;
	if (err || (fread(&num0, sizeof(size_t), 1, fp) != 1) || (num != num0)) return 1;

	return 0;
}
