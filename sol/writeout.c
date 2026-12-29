/*
writeout.c

write obpm.out
*/

#include "obpm.h"

// 0 個の配列は確保されておらず NULL なので、fwrite へ渡さない
static size_t put(const void *data, size_t size, size_t n, FILE *fp)
{
	return (n > 0) ? fwrite(data, size, n, fp) : 0;
}

// near3d の 1 成分・1 周波数。配列が無い (BPM : memalloc_bpm) ときは 0 を NN 個書く
static size_t put_near3d(const float *data, int64_t n0, FILE *fp)
{
	static const float zero[4096] = {0};
	size_t num = 0;

	if (data != NULL) {
		return put(&data[n0], sizeof(float), NN, fp);
	}
	for (int64_t n = 0; n < NN; n += 4096) {
		num += put(zero, sizeof(float), (size_t)MIN(4096, NN - n), fp);
	}

	return num;
}


void writeout(FILE *fp)
{
	size_t num = 0;

	num += put(Title,           sizeof(char),        256,                           fp);
	num += put(&Nx,             sizeof(int),         1,                             fp);
	num += put(&Ny,             sizeof(int),         1,                             fp);
	num += put(&Nz,             sizeof(int),         1,                             fp);
	num += put(&Ni,             sizeof(int),         1,                             fp);
	num += put(&Nj,             sizeof(int),         1,                             fp);
	num += put(&Nk,             sizeof(int),         1,                             fp);
	num += put(&N0,             sizeof(int),         1,                             fp);
	num += put(&NN,             sizeof(int64_t),     1,                             fp);
	num += put(&NFreq1,         sizeof(int),         1,                             fp);
	num += put(&NFreq2,         sizeof(int),         1,                             fp);
	num += put(&NFeed,          sizeof(int),         1,                             fp);
	num += put(&NPoint,         sizeof(int),         1,                             fp);
	num += put(&Niter,          sizeof(int),         1,                             fp);
	num += put(&Ntime,          sizeof(int),         1,                             fp);
	num += put(&Solver.maxiter, sizeof(int),         1,                             fp);
	num += put(&Solver.nout,    sizeof(int),         1,                             fp);
	num += put(&Dt,             sizeof(double),      1,                             fp);
	num += put(&NGline,         sizeof(int),         1,                             fp);
	num += put(&IPlanewave,     sizeof(int),         1,                             fp);
	num += put(&Planewave,      sizeof(planewave_t), 1,                             fp);

	num += put(Xn,              sizeof(double),      Nx + 1,                        fp);
	num += put(Yn,              sizeof(double),      Ny + 1,                        fp);
	num += put(Zn,              sizeof(double),      Nz + 1,                        fp);
	num += put(Xc,              sizeof(double),      Nx,                            fp);
	num += put(Yc,              sizeof(double),      Ny,                            fp);
	num += put(Zc,              sizeof(double),      Nz,                            fp);
	num += put(Eiter,           sizeof(double),      Niter,                         fp);
	num += put(Hiter,           sizeof(double),      Niter,                         fp);
	num += put(VFeed,           sizeof(double),      NFeed  * (Solver.maxiter + 1), fp);
	num += put(IFeed,           sizeof(double),      NFeed  * (Solver.maxiter + 1), fp);
	num += put(VPoint,          sizeof(double),      NPoint * (Solver.maxiter + 1), fp);
	num += put(Freq1,           sizeof(double),      NFreq1,                        fp);
	num += put(Freq2,           sizeof(double),      NFreq2,                        fp);
	num += put(Feed,            sizeof(feed_t),      NFeed,                         fp);
	num += put(Zin,             sizeof(d_complex_t), NFeed * NFreq1,                fp);
	num += put(Ref,             sizeof(double),      NFeed * NFreq1,                fp);
	num += put(Pin[0],          sizeof(double),      NFeed * NFreq2,                fp);
	num += put(Pin[1],          sizeof(double),      NFeed * NFreq2,                fp);
	num += put(Spara,           sizeof(d_complex_t), NPoint * NFreq1,               fp);
	num += put(Gline,           sizeof(double),      NGline * 2 * 3,                fp);

	num += put(&NSurface,       sizeof(int),         1,        fp);
	num += put(Surface,         sizeof(surface_t),   NSurface, fp);
	for (int ifreq = 0; ifreq < NFreq2; ifreq++) {
		num += put(SurfaceEx[ifreq], sizeof(d_complex_t), NSurface, fp);
		num += put(SurfaceEy[ifreq], sizeof(d_complex_t), NSurface, fp);
		num += put(SurfaceEz[ifreq], sizeof(d_complex_t), NSurface, fp);
		num += put(SurfaceHx[ifreq], sizeof(d_complex_t), NSurface, fp);
		num += put(SurfaceHy[ifreq], sizeof(d_complex_t), NSurface, fp);
		num += put(SurfaceHz[ifreq], sizeof(d_complex_t), NSurface, fp);
	}

	for (int ifreq = 0; ifreq < NFreq2; ifreq++) {
		int64_t n0 = ifreq * NN;
		num += put_near3d(cEx_r, n0, fp);
		num += put_near3d(cEx_i, n0, fp);
		num += put_near3d(cEy_r, n0, fp);
		num += put_near3d(cEy_i, n0, fp);
		num += put_near3d(cEz_r, n0, fp);
		num += put_near3d(cEz_i, n0, fp);
		num += put_near3d(cHx_r, n0, fp);
		num += put_near3d(cHx_i, n0, fp);
		num += put_near3d(cHy_r, n0, fp);
		num += put_near3d(cHy_i, n0, fp);
		num += put_near3d(cHz_r, n0, fp);
		num += put_near3d(cHz_i, n0, fp);
	}

	fwrite(&num, sizeof(size_t), 1, fp);
}
