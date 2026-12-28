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
		num += put(&cEx_r[n0], sizeof(float), NN, fp);
		num += put(&cEx_i[n0], sizeof(float), NN, fp);
		num += put(&cEy_r[n0], sizeof(float), NN, fp);
		num += put(&cEy_i[n0], sizeof(float), NN, fp);
		num += put(&cEz_r[n0], sizeof(float), NN, fp);
		num += put(&cEz_i[n0], sizeof(float), NN, fp);
		num += put(&cHx_r[n0], sizeof(float), NN, fp);
		num += put(&cHx_i[n0], sizeof(float), NN, fp);
		num += put(&cHy_r[n0], sizeof(float), NN, fp);
		num += put(&cHy_i[n0], sizeof(float), NN, fp);
		num += put(&cHz_r[n0], sizeof(float), NN, fp);
		num += put(&cHz_i[n0], sizeof(float), NN, fp);
	}

	fwrite(&num, sizeof(size_t), 1, fp);
}
