/*
postbpm.c

BPM 出力 (time_series_data.h5 の /field) の可視化。
  - /field/Ixz       : 伝搬マップ |E(x, y=Ny/2, z)|^2 (Nz x Nx) → 等高線ページ
  - /field/Iyz       : 伝搬マップ |E(x=Nx/2, y, z)|^2 (Nz x Ny) → 等高線ページ
  - /field/Efinal_r/i: 最終断面電界 (Ny x Nx) → |E| 等高線ページ
  - /field/frames    : |E(x,y)|^2 スナップショット (nframes x Ny x Nx)
                       → 等間隔に最大 BPM_FRAME_PAGES 枚の等高線ページ
  - /trace/*         : z 伝搬に沿ったスカラー推移 → 折れ線グラフページ
                       (パワー・ピーク強度・ビーム幅・重心・モード結合率)
FDTD 用の post が読む obpm.out には含まれないため、ここで HDF5 を直接読む。
座標も /metadata から読むので、obpm.out が無くても (-no-fdtd-out) 描画できる。
BPM 出力が無い場合 (純粋な FDTD 実行) は何もしない。
*/

#include <float.h>
#include "obpm.h"
#include "obpm_prototype.h"
#include "ev.h"

#include "hdf5.h"

#define BPM_H5_FILE   "time_series_data.h5"
#define BPM_CSV_FILE  "bpm_ixz.csv"
#define BPM_DB_RANGE  40.0    /* 等高線のダイナミックレンジ [dB] */
#define BPM_MAX_CELLS 250     /* 等高線 1 枚の縦横それぞれの最大セル数 (超えたら平均して間引く) */
#define BPM_FRAME_PAGES 6     /* frames から描画する最大ページ数 (等間隔に間引く) */

/* 2次元データセットを読む (呼び出し側で free)。失敗時 NULL */
static double *read2d(hid_t file, const char *path, hsize_t dims[2])
{
	if (H5Lexists(file, path, H5P_DEFAULT) <= 0) return NULL;
	hid_t dset = H5Dopen(file, path, H5P_DEFAULT);
	if (dset < 0) return NULL;
	hid_t space = H5Dget_space(dset);
	if (H5Sget_simple_extent_ndims(space) != 2) {
		H5Sclose(space);
		H5Dclose(dset);
		return NULL;
	}
	H5Sget_simple_extent_dims(space, dims, NULL);
	double *buf = (double *)malloc((size_t)dims[0] * dims[1] * sizeof(double));
	if (buf != NULL) {
		if (H5Dread(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL,
		            H5P_DEFAULT, buf) < 0) {
			free(buf);
			buf = NULL;
		}
	}
	H5Sclose(space);
	H5Dclose(dset);
	return buf;
}

/* 3次元データセットを読む (呼び出し側で free)。失敗時 NULL */
static double *read3d(hid_t file, const char *path, hsize_t dims[3])
{
	if (H5Lexists(file, path, H5P_DEFAULT) <= 0) return NULL;
	hid_t dset = H5Dopen(file, path, H5P_DEFAULT);
	if (dset < 0) return NULL;
	hid_t space = H5Dget_space(dset);
	if (H5Sget_simple_extent_ndims(space) != 3) {
		H5Sclose(space);
		H5Dclose(dset);
		return NULL;
	}
	H5Sget_simple_extent_dims(space, dims, NULL);
	double *buf = (double *)malloc((size_t)dims[0] * dims[1] * dims[2] * sizeof(double));
	if (buf != NULL) {
		if (H5Dread(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL,
		            H5P_DEFAULT, buf) < 0) {
			free(buf);
			buf = NULL;
		}
	}
	H5Sclose(space);
	H5Dclose(dset);
	return buf;
}

/* スカラーのメタデータを読む (無ければ def を返す) */
static double readScalar(hid_t file, const char *path, double def)
{
	if (H5Lexists(file, path, H5P_DEFAULT) <= 0) return def;
	hid_t dset = H5Dopen(file, path, H5P_DEFAULT);
	if (dset < 0) return def;
	double v = def;
	if (H5Dread(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &v) < 0) {
		v = def;
	}
	H5Dclose(dset);
	return v;
}

/* 1次元データセットを読む (呼び出し側で free)。失敗時 NULL、要素数を *n へ */
static double *read1d(hid_t file, const char *path, hsize_t *n)
{
	if (H5Lexists(file, path, H5P_DEFAULT) <= 0) return NULL;
	hid_t dset = H5Dopen(file, path, H5P_DEFAULT);
	if (dset < 0) return NULL;
	hid_t space = H5Dget_space(dset);
	if (H5Sget_simple_extent_ndims(space) != 1) {
		H5Sclose(space);
		H5Dclose(dset);
		return NULL;
	}
	H5Sget_simple_extent_dims(space, n, NULL);
	double *buf = (double *)malloc((size_t)(*n) * sizeof(double));
	if (buf != NULL) {
		if (H5Dread(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL,
		            H5P_DEFAULT, buf) < 0) {
			free(buf);
			buf = NULL;
		}
	}
	H5Sclose(space);
	H5Dclose(dset);
	return buf;
}

/* /trace/* を読む。長さが expect と違う場合は破棄して NULL を返す
   (同じ横軸 /trace/z に載せられないものを描かないため) */
static double *readTrace(hid_t file, const char *path, hsize_t expect)
{
	hsize_t n = 0;
	double *v = read1d(file, path, &n);
	if ((v != NULL) && (n != expect)) {
		free(v);
		v = NULL;
	}
	return v;
}

/* 節点座標 (/metadata/Xn など) の先頭と、セル 0..n-1 の終わりの座標。
   格子より長いデータなど座標が分からないものは番号 (0, n) にする */
static void nodeRange(hid_t file, const char *path, int n, double *lo, double *hi)
{
	hsize_t nn = 0;
	double *v = read1d(file, path, &nn);
	*lo = 0;
	*hi = n;
	if ((v != NULL) && ((hsize_t)n < nn)) {
		*lo = v[0];
		*hi = v[n];
	}
	free(v);
}

/* BPM の結果を開く。無ければ (FDTD の実行を含む) 負の値を返す */
static hid_t openBpm(void)
{
	/* 無いファイルを H5Fopen に渡すと HDF5 のエラー表示が出るので先に調べる */
	FILE *fp = fopen(BPM_H5_FILE, "rb");
	if (fp == NULL) return -1;
	fclose(fp);

	hid_t file = H5Fopen(BPM_H5_FILE, H5F_ACC_RDONLY, H5P_DEFAULT);
	if (file < 0) {
		printf("*** file %s open error.\n", BPM_H5_FILE);
		return -1;
	}
	if ((H5Lexists(file, "/field", H5P_DEFAULT) <= 0) ||
	    (H5Lexists(file, "/field/Efinal_r", H5P_DEFAULT) <= 0)) {
		H5Fclose(file);
		return -1;
	}
	return file;
}

/* BPM の結果 (time_series_data.h5) があれば 1 を返す */
int bpm_results(void)
{
	hid_t file = openBpm();
	if (file < 0) return 0;
	H5Fclose(file);
	return 1;
}

/* z を横軸とする折れ線グラフページを1枚描く。
   nseries 本の系列を同じ縦軸 (共通の min/max) で重ねる。
   縦軸を共有するので、単位の異なる量を混ぜないこと。 */
static int tracePage(int nz, const double *z,
	int nseries, const double *const *series, const char *const *labels,
	const char *title, const char *ylabel)
{
	if ((nz < 2) || (nseries < 1)) return 0;

	/* 全系列の値域 (0 を含めて原点からの大小が読めるようにする) */
	double ymin = 0, ymax = 0;
	for (int m = 0; m < nseries; m++) {
		for (int i = 0; i < nz; i++) {
			const double v = series[m][i];
			if (!(fabs(v) <= DBL_MAX)) {
				printf("BPM: \"%s\" is not drawn (the data contain inf or nan)\n", title);
				return 0;
			}
			if (v < ymin) ymin = v;
			if (v > ymax) ymax = v;
		}
	}
	if (ymin == ymax) {
		/* 定数系列 : 目盛りが潰れないよう幅を持たせる */
		const double d = (ymax != 0) ? (0.05 * fabs(ymax)) : 1.0;
		ymin -= d;
		ymax += d;
	}

	/* レイアウト (post/plot2dFeed.c と同じ流儀) */
	const double px0 = 0.13 * Width2d;
	const double px1 = 0.92 * Width2d;
	const double py0 = 0.13 * Height2d;
	const double py1 = 0.88 * Height2d;
	const double fs  = Fontsize2d;
	/* 系列の色 (最大 4 本。赤・青・緑・マゼンタ) */
	const unsigned char rgb[4][3] = {
		{200, 0, 0}, {0, 0, 200}, {0, 140, 0}, {180, 0, 180}
	};

	char str[BUFSIZ];
	ev2d_newPage();
	ev2d_setColor(0, 0, 0);
	ev2dlib_grid(px0, py0, px1, py1, 10, 10);

	for (int m = 0; m < nseries; m++) {
		const int c = m % 4;
		ev2d_setColor(rgb[c][0], rgb[c][1], rgb[c][2]);
		ev2dlib_func2(nz - 1, z, series[m], ymin, ymax, px0, py0, px1, py1);
		/* 凡例 (グラフ枠の上に横並び) */
		ev2d_drawString(px0 + m * 12.0 * fs, py1 + 1.9 * fs, 0.8 * fs, labels[m]);
	}

	ev2d_setColor(0, 0, 0);
	ev2d_drawString(px0, py1 + 3.2 * fs, fs, title);
	sprintf(str, "%.4e", z[0]);
	char smax[BUFSIZ];
	sprintf(smax, "%.4e", z[nz - 1]);
	ev2dlib_Xaxis(px0, px1, py0, 0.8 * fs, str, smax, "z[m]");
	sprintf(str, "%.4e", ymin);
	sprintf(smax, "%.4e", ymax);
	ev2dlib_Yaxis(py0, py1, px0, 0.8 * fs, str, smax, ylabel);
	return 1;
}

/* 等高線の節点 : セル b 個ずつの平均をブロックの中心に置き、両端は枠まで延ばす。
   u : 0 〜 1 の位置、id : 値を取るブロック (要素数はブロック数 + 2)。戻り値は節点数。
   shift : セルの中心から値のある位置まで (セル単位)。伝搬マップの行 iz は
   ステップ実行後 = セルの終端の値なので 0.5 */
static int contourNodes(int n, int b, double shift, double u[], int id[])
{
	const int nb = (n + b - 1) / b;
	int m = 0;
	u[m] = 0;
	id[m++] = 0;
	for (int k = 0; k < nb; k++) {
		const double c = ((0.5 * ((double)(k * b) + MIN((k + 1) * b, n))) + shift) / n;
		if (c > 1 - 1e-9) break;
		u[m] = c;
		id[m++] = k;
	}
	u[m] = 1;
	id[m++] = nb - 1;
	return m;
}

/* dB スケールの等高線ページを1枚描く (data は行 = 縦軸, 列 = 横軸)。
   equal = 1 なら縦横の縮尺を揃える (断面図用。円が円に見える)。
   伝搬マップは z が桁違いに長いので枠いっぱいに描く (equal = 0) */
static void contourPage(const double *src, int nrow, int ncol, int equal,
	const char *title, const char *xlabel, const char *ylabel,
	double xmin, double xmax, double ymin, double ymax)
{
	/* ピーク基準の dB へ変換 (床 -BPM_DB_RANGE dB) */
	/* 計算が発散すると inf / NaN が入る。そのまま描くと ev2dlib_contour が際限なく図形を作るので、
	   ピークからは除き、下で最大の色にする */
	double peak = 0;
	for (size_t i = 0; i < (size_t)nrow * ncol; i++) {
		if ((src[i] > peak) && (src[i] <= DBL_MAX)) peak = src[i];
	}
	if (peak <= 0) return;

	/* 描画の点数を画面の分解能程度に抑える。1 セルごとに数百バイトの図形になるので、
	   数千ステップの伝搬マップをそのまま描くと ev.ev2 が 1 GB 近くになる。
	   br x bc 個のセルの強度を平均する (端の余りはその個数で平均) */
	const int br = (nrow + BPM_MAX_CELLS - 1) / BPM_MAX_CELLS;
	const int bc = (ncol + BPM_MAX_CELLS - 1) / BPM_MAX_CELLS;
	const int rows = (nrow + br - 1) / br;
	const int cols = (ncol + bc - 1) / bc;
	double *data = (double *)calloc((size_t)rows * cols, sizeof(double));
	if (data == NULL) return;
	for (int r = 0; r < nrow; r++) {
		const int h = MIN(br, nrow - (r / br) * br);
		for (int c = 0; c < ncol; c++) {
			const int w = MIN(bc, ncol - (c / bc) * bc);
			data[(size_t)(r / br) * cols + (c / bc)] += src[(size_t)r * ncol + c] / (h * w);
		}
	}

	double **z = (double **)malloc((cols + 2) * sizeof(double *));
	double *zbuf = (double *)malloc((size_t)(cols + 2) * (rows + 2) * sizeof(double));
	double *xg = (double *)malloc((cols + 2) * sizeof(double));
	double *yg = (double *)malloc((rows + 2) * sizeof(double));
	int *ic = (int *)malloc((cols + 2) * sizeof(int));
	int *jr = (int *)malloc((rows + 2) * sizeof(int));
	if ((z == NULL) || (zbuf == NULL) || (xg == NULL) || (yg == NULL) || (ic == NULL) || (jr == NULL)) {
		free(z); free(zbuf); free(xg); free(yg); free(ic); free(jr); free(data);
		return;
	}

	/* ページ座標系: 余白付きの矩形にマップ */
	const double left = 0.14 * Width2d;
	double px0 = left, px1 = 0.92 * Width2d;
	const double py0 = 0.16 * Height2d;
	double py1 = 0.84 * Height2d;
	if (equal && (xmax > xmin) && (ymax > ymin)) {
		const double sx = (px1 - px0) / (xmax - xmin);
		const double sy = (py1 - py0) / (ymax - ymin);
		if (sx > sy) {
			const double w = sy * (xmax - xmin), xc = (px0 + px1) / 2;
			px0 = xc - (w / 2);
			px1 = xc + (w / 2);
		}
		else {
			py1 = py0 + (sx * (ymax - ymin));
		}
	}
	const int nx = contourNodes(ncol, bc, 0, xg, ic);
	const int ny = contourNodes(nrow, br, equal ? 0 : 0.5, yg, jr);
	for (int i = 0; i < nx; i++) xg[i] = px0 + ((px1 - px0) * xg[i]);
	for (int j = 0; j < ny; j++) yg[j] = py0 + ((py1 - py0) * yg[j]);
	/* ev2dlib_contour は z[i][j] (i: 横, j: 縦) の節点値を期待する */
	for (int i = 0; i < nx; i++) {
		z[i] = &zbuf[(size_t)i * (rows + 2)];
		for (int j = 0; j < ny; j++) {
			double v = data[(size_t)jr[j] * cols + ic[i]];
			if (!(v <= peak)) v = peak;   /* inf / NaN / 平均の丸め */
			double db = 10.0 * log10((v > 0 ? v : 1e-30) / peak);
			if (db < -BPM_DB_RANGE) db = -BPM_DB_RANGE;
			z[i][j] = db;
		}
	}

	ev2d_newPage();
	ev2dlib_contour(nx - 1, ny - 1, xg, yg, z, -BPM_DB_RANGE, 0.0, 1);
	ev2d_setColor(0, 0, 0);
	ev2d_drawRectangle(px0, py0, px1, py1);

	char str[BUFSIZ];
	const double fs = 0.025 * Width2d;
	/* 長い題名 (スナップショットの z 位置) がページの右にはみ出さないように縮める
	   (等幅フォントの 1 文字の幅は高さの約 0.6 倍) */
	const double fit = (0.98 * Width2d - left) / (0.6 * strlen(title));
	ev2d_drawString(left, py1 + 0.8 * fs, MIN(fs, fit), title);
	sprintf(str, "%s : %.3e - %.3e", xlabel, xmin, xmax);
	ev2d_drawString(left, py0 - 1.6 * fs, 0.8 * fs, str);
	sprintf(str, "%s : %.3e - %.3e", ylabel, ymin, ymax);
	ev2d_drawString(left, py0 - 2.8 * fs, 0.8 * fs, str);
	sprintf(str, "0dB(peak) - -%.0fdB", BPM_DB_RANGE);
	ev2d_drawString(0.92 * Width2d - (0.6 * 0.8 * fs * strlen(str)), py0 - 1.6 * fs, 0.8 * fs, str);

	free(data);
	free(z);
	free(zbuf);
	free(xg);
	free(yg);
	free(ic);
	free(jr);
}

int plot2dBpm(void)
{
	hid_t file = openBpm();
	if (file < 0) return 0;

	int pages = 0;

	/* ── 伝搬マップ Ixz (Nz x Nx) ── */
	hsize_t dims[2];
	double *ixz = read2d(file, "/field/Ixz", dims);
	if (ixz != NULL) {
		const int nz = (int)dims[0], nx = (int)dims[1];
		double x0, x1, z0, z1;
		nodeRange(file, "/metadata/Xn", nx, &x0, &x1);
		nodeRange(file, "/metadata/Zn", nz, &z0, &z1);
		contourPage(ixz, nz, nx, 0, "BPM propagation map |E(x,z)|^2 [dB]",
		            "x[m]", "z[m]", x0, x1, z0, z1);
		pages++;

		/* CSV 出力 (z 行 x 列) */
		FILE *fp = fopen(BPM_CSV_FILE, "w");
		if (fp != NULL) {
			for (int iz = 0; iz < nz; iz++) {
				for (int ix = 0; ix < nx; ix++) {
					fprintf(fp, "%s%.6e", (ix ? "," : ""),
					        ixz[(size_t)iz * nx + ix]);
				}
				fprintf(fp, "\n");
			}
			fclose(fp);
		}

		/* サマリ: 入射電力に対する出口の断面パワーの比 (伝搬損失の目安)。
		   Ixz は中央の 1 行だけなので、その和では回折や横ずれまで損失に見える。
		   断面全体を積分した /trace/power を使う。/trace/power の先頭は第 1 ステップ後の値で、
		   入射電力ではない (/metadata/power_in。無い古いファイルでは先頭との比を表示する) */
		printf("BPM: propagation map %d x %d", nz, nx);
		hsize_t np = 0;
		double *p = read1d(file, "/trace/power", &np);
		if ((p != NULL) && (np > 0) && (p[0] > 0)) {
			const double pin = readScalar(file, "/metadata/power_in", 0);
			if (pin > 0) printf(", P(end)/P(in) = %.4f", p[np - 1] / pin);
			else         printf(", P(end)/P(first step) = %.4f", p[np - 1] / p[0]);
		}
		printf("\n");
		free(p);
		free(ixz);
	}

	/* ── 伝搬マップ Iyz (Nz x Ny) ── */
	double *iyz = read2d(file, "/field/Iyz", dims);
	if (iyz != NULL) {
		const int nz = (int)dims[0], ny = (int)dims[1];
		double y0, y1, z0, z1;
		nodeRange(file, "/metadata/Yn", ny, &y0, &y1);
		nodeRange(file, "/metadata/Zn", nz, &z0, &z1);
		contourPage(iyz, nz, ny, 0, "BPM propagation map |E(y,z)|^2 [dB]",
		            "y[m]", "z[m]", y0, y1, z0, z1);
		pages++;
		free(iyz);
	}

	/* ── 最終断面 |Efinal| (Ny x Nx) ── */
	hsize_t dr[2], di[2];
	double *er = read2d(file, "/field/Efinal_r", dr);
	double *ei = read2d(file, "/field/Efinal_i", di);
	/* 完全ベクトル (polarization = full) のときだけ Ey がある。強度は両成分の和にし、
	   Ey 単独のページも追加する */
	hsize_t dyr[2] = {0, 0}, dyi[2] = {0, 0};
	double *yr = NULL, *yi = NULL;
	if (H5Lexists(file, "/field/Efinal_y_r", H5P_DEFAULT) > 0) {
		yr = read2d(file, "/field/Efinal_y_r", dyr);
		yi = read2d(file, "/field/Efinal_y_i", dyi);
	}
	if ((er != NULL) && (ei != NULL) &&
	    (dr[0] == di[0]) && (dr[1] == di[1])) {
		const int ny = (int)dr[0], nx = (int)dr[1];
		double *mag = (double *)malloc((size_t)ny * nx * sizeof(double));
		if (mag != NULL) {
			for (size_t i = 0; i < (size_t)ny * nx; i++) {
				mag[i] = er[i] * er[i] + ei[i] * ei[i];
			}
			const int hasEy = (yr != NULL) && (yi != NULL) &&
			                  (dyr[0] == dr[0]) && (dyr[1] == dr[1]) &&
			                  (dyi[0] == dr[0]) && (dyi[1] == dr[1]);
			if (hasEy) {
				for (size_t i = 0; i < (size_t)ny * nx; i++) {
					mag[i] += yr[i] * yr[i] + yi[i] * yi[i];
				}
			}
			double x0, x1, y0, y1;
			nodeRange(file, "/metadata/Xn", nx, &x0, &x1);
			nodeRange(file, "/metadata/Yn", ny, &y0, &y1);
			contourPage(mag, ny, nx, 1, "BPM final field |E(x,y)|^2 [dB]",
			            "x[m]", "y[m]", x0, x1, y0, y1);
			pages++;
			if (hasEy) {
				for (size_t i = 0; i < (size_t)ny * nx; i++) {
					mag[i] = yr[i] * yr[i] + yi[i] * yi[i];
				}
				contourPage(mag, ny, nx, 1, "BPM final field |Ey(x,y)|^2 [dB]",
				            "x[m]", "y[m]", x0, x1, y0, y1);
				pages++;
			}
			free(mag);
		}
	}
	free(er);
	free(ei);
	free(yr);
	free(yi);

	/* ── 伝搬スナップショット frames (nframes x Ny x Nx) ──
	   入力に frames = <interval> を指定した場合のみ存在する。
	   全フレームを描くとページ数が過大になるため等間隔に間引き、
	   各ページのタイトルには (取得できれば) z 位置を入れる。 */
	hsize_t fd[3];
	double *frames = read3d(file, "/field/frames", fd);
	if (frames != NULL) {
		const int nf = (int)fd[0], ny = (int)fd[1], nx = (int)fd[2];
		const double interval = readScalar(file, "/metadata/frame_interval", 0);
		const double dz = readScalar(file, "/metadata/grid_dz", 0);
		const int npage = (nf < BPM_FRAME_PAGES) ? nf : BPM_FRAME_PAGES;
		/* 各フレームの z 位置はソルバーが記録した /field/frames_z を正とする。
		   フレームは各ステップの伝搬「後」に記録されるため、
		   z = Zn[0] + idx*interval*dz と計算すると 1 ステップぶん手前にずれる。
		   frames_z が無い古いファイルだけ計算値 (伝搬後の位置) で代用する。 */
		hsize_t nfz = 0;
		double *framesZ = read1d(file, "/field/frames_z", &nfz);
		if ((framesZ != NULL) && ((int)nfz != nf)) {
			free(framesZ);
			framesZ = NULL;
		}
		double x0, x1, y0, y1, z0, z1;
		nodeRange(file, "/metadata/Xn", nx, &x0, &x1);
		nodeRange(file, "/metadata/Yn", ny, &y0, &y1);
		nodeRange(file, "/metadata/Zn", 0, &z0, &z1);
		for (int p = 0; p < npage; p++) {
			/* 先頭と末尾を必ず含む等間隔サンプリング (四捨五入で偏りを避ける) */
			const int idx = (npage > 1) ? (int)(((double)p * (nf - 1) / (npage - 1)) + 0.5) : 0;
			char title[BUFSIZ];
			if (framesZ != NULL) {
				sprintf(title, "BPM snapshot |E(x,y)|^2 [dB]  z = %.6e [m] (frame %d/%d)",
				        framesZ[idx], idx + 1, nf);
			}
			else if ((interval > 0) && (dz > 0)) {
				sprintf(title, "BPM snapshot |E(x,y)|^2 [dB]  z = %.6e [m] (frame %d/%d)",
				        z0 + (((idx * interval) + 1) * dz), idx + 1, nf);
			}
			else {
				sprintf(title, "BPM snapshot |E(x,y)|^2 [dB] (frame %d/%d)", idx + 1, nf);
			}
			contourPage(&frames[(size_t)idx * ny * nx], ny, nx, 1, title,
			            "x[m]", "y[m]", x0, x1, y0, y1);
			pages++;
		}
		printf("BPM: snapshots %d frames (%d x %d), plotted %d page(s)\n",
		       nf, ny, nx, npage);
		free(frames);
		if (framesZ != NULL) free(framesZ);
	}

	/* ── z 伝搬に沿ったスカラー推移 (/trace) ──
	   BPM は定常解法で時間軸を持たない。系列の独立変数は z である
	   (HDF5 のルート属性 marching_axis = "z" を参照)。
	   単位の異なる量を同じ縦軸に混ぜないよう、ページを分けて描く。 */
	if (H5Lexists(file, "/trace", H5P_DEFAULT) > 0) {
		hsize_t nzt = 0;
		double *z = read1d(file, "/trace/z", &nzt);
		if ((z != NULL) && (nzt >= 2)) {
			const int nz = (int)nzt;
			/* /trace/* はすべて /trace/z と同じ長さで書かれる。
			   長さが違うものは (将来の不整合に備えて) 読み捨てる。 */
			double *power = readTrace(file, "/trace/power", nzt);
			double *peak  = readTrace(file, "/trace/peak", nzt);
			double *wx    = readTrace(file, "/trace/width_x", nzt);
			double *wy    = readTrace(file, "/trace/width_y", nzt);
			double *cx    = readTrace(file, "/trace/centroid_x", nzt);
			double *cy    = readTrace(file, "/trace/centroid_y", nzt);

			if (power != NULL) {
				const double *ser[1] = {power};
				const char *lab[1] = {"power"};
				pages += tracePage(nz, z, 1, ser, lab,
				          "BPM trace : cross-section power", "P");
			}
			if (peak != NULL) {
				const double *ser[1] = {peak};
				const char *lab[1] = {"peak"};
				pages += tracePage(nz, z, 1, ser, lab,
				          "BPM trace : peak intensity |E|^2", "|E|^2");
			}
			if ((wx != NULL) && (wy != NULL)) {
				const double *ser[2] = {wx, wy};
				const char *lab[2] = {"width_x", "width_y"};
				pages += tracePage(nz, z, 2, ser, lab,
				          "BPM trace : beam width 2*sigma", "w[m]");
			}
			if ((cx != NULL) && (cy != NULL)) {
				const double *ser[2] = {cx, cy};
				const char *lab[2] = {"centroid_x", "centroid_y"};
				pages += tracePage(nz, z, 2, ser, lab,
				          "BPM trace : intensity centroid", "c[m]");
			}

			/* モード結合率 (nModes x nz) : modes 指定時のみ存在する。
			   先頭 4 モードまでを 1 ページに重ねる (単位は共通の占有率)。 */
			hsize_t ovdims[2];
			double *ov = read2d(file, "/trace/overlap", ovdims);
			if ((ov != NULL) && ((int)ovdims[1] == nz)) {
				const int nm = ((int)ovdims[0] < 4) ? (int)ovdims[0] : 4;
				const double *ser[4];
				const char *lab[4];
				char labbuf[4][32];
				for (int m = 0; m < nm; m++) {
					ser[m] = &ov[(size_t)m * nz];
					sprintf(labbuf[m], "mode %d", m + 1);
					lab[m] = labbuf[m];
				}
				pages += tracePage(nz, z, nm, ser, lab,
				          "BPM trace : mode coupling ratio", "eta");
				printf("BPM: trace graphs (%d modes in overlap)\n", (int)ovdims[0]);
			}
			free(ov);

			/* 各モードが運ぶ電力 (/trace/power と同じ単位) */
			hsize_t mpdims[2];
			double *mp = read2d(file, "/trace/modal_power", mpdims);
			if ((mp != NULL) && ((int)mpdims[1] == nz)) {
				const int nm = ((int)mpdims[0] < 4) ? (int)mpdims[0] : 4;
				const double *ser[4];
				const char *lab[4] = {"mode 1", "mode 2", "mode 3", "mode 4"};
				for (int m = 0; m < nm; m++) ser[m] = &mp[(size_t)m * nz];
				pages += tracePage(nz, z, nm, ser, lab,
				          "BPM trace : power in each mode", "P");
			}
			free(mp);

			printf("BPM: propagation traces %d points, z = %.6e .. %.6e [m]\n",
			       nz, z[0], z[nz - 1]);
			free(power); free(peak);
			free(wx); free(wy); free(cx); free(cy);
		}
		free(z);
	}

	H5Fclose(file);
	return pages;
}
