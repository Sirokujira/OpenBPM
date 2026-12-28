/*
outputSurface.c

遠方界用の閉曲面 (Surface*) の電磁界を time_series_data.h5 の /metadata へ書き込む。
曲面は計算領域の外周で、値は時間ループの後に集めた近傍界から計算する (outputChars の
setup_farfield)。そのため HDF5 を閉じた後にランク 0 だけが呼ぶ。

  /metadata/NSurface     : 要素数
  /metadata/Surface      : 要素の法線・中心座標・面積 (NSurface)
  /metadata/SurfaceField : Ex, Ey, Ez, Hx, Hy, Hz (NFreq2 x NSurface x 6, 複素数)
*/

#include "obpm.h"
#include "obpm_prototype.h"

#include "hdf5.h"
#define FILE_NAME "time_series_data.h5"

static int put(hid_t group, const char *name, hid_t type, int rank, const hsize_t dims[], const void *data)
{
	const hid_t space = (rank > 0) ? H5Screate_simple(rank, dims, NULL) : H5Screate(H5S_SCALAR);
	const hid_t dset = H5Dcreate(group, name, type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
	const herr_t status = (dset < 0) ? -1 : H5Dwrite(dset, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, data);
	if (dset >= 0) H5Dclose(dset);
	H5Sclose(space);
	return (status < 0);
}


// 戻り値 : 0 = 正常, 1 = エラー
int outputSurface(void)
{
	const hid_t file = H5Fopen(FILE_NAME, H5F_ACC_RDWR, H5P_DEFAULT);
	if (file < 0) {
		printf("*** file %s open error.\n", FILE_NAME);
		return 1;
	}
	const hid_t group = H5Gopen(file, "/metadata", H5P_DEFAULT);
	int err = (group < 0);

	const size_t num = (size_t)NFreq2 * NSurface * 6;
	d_complex_t *f = (d_complex_t *)malloc(num * sizeof(d_complex_t));
	if (!err && (f != NULL)) {
		size_t id = 0;
		for (int ifreq = 0; ifreq < NFreq2; ifreq++) {
			for (int64_t n = 0; n < NSurface; n++) {
				f[id++] = SurfaceEx[ifreq][n];
				f[id++] = SurfaceEy[ifreq][n];
				f[id++] = SurfaceEz[ifreq][n];
				f[id++] = SurfaceHx[ifreq][n];
				f[id++] = SurfaceHy[ifreq][n];
				f[id++] = SurfaceHz[ifreq][n];
			}
		}

		const hid_t tc = H5Tcreate(H5T_COMPOUND, sizeof(d_complex_t));
		H5Tinsert(tc, "real", HOFFSET(d_complex_t, r), H5T_NATIVE_DOUBLE);
		H5Tinsert(tc, "imag", HOFFSET(d_complex_t, i), H5T_NATIVE_DOUBLE);

		const hid_t ts = H5Tcreate(H5T_COMPOUND, sizeof(surface_t));
		H5Tinsert(ts, "nx", HOFFSET(surface_t, nx), H5T_NATIVE_DOUBLE);
		H5Tinsert(ts, "ny", HOFFSET(surface_t, ny), H5T_NATIVE_DOUBLE);
		H5Tinsert(ts, "nz", HOFFSET(surface_t, nz), H5T_NATIVE_DOUBLE);
		H5Tinsert(ts, "x",  HOFFSET(surface_t, x),  H5T_NATIVE_DOUBLE);
		H5Tinsert(ts, "y",  HOFFSET(surface_t, y),  H5T_NATIVE_DOUBLE);
		H5Tinsert(ts, "z",  HOFFSET(surface_t, z),  H5T_NATIVE_DOUBLE);
		H5Tinsert(ts, "ds", HOFFSET(surface_t, ds), H5T_NATIVE_DOUBLE);

		const int nsurface = (int)NSurface;
		const hsize_t dims[3] = {(hsize_t)NFreq2, (hsize_t)NSurface, 6};
		err |= put(group, "NSurface", H5T_NATIVE_INT, 0, NULL, &nsurface);
		err |= put(group, "Surface", ts, 1, &dims[1], Surface);
		err |= put(group, "SurfaceField", tc, 3, dims, f);
		H5Tclose(tc);
		H5Tclose(ts);
	}
	else {
		err = 1;
	}
	free(f);
	if (group >= 0) H5Gclose(group);
	if (H5Fclose(file) < 0) err = 1;
	if (err) printf("*** file %s write error.\n", FILE_NAME);

	return err;
}
