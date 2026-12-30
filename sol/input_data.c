/*
input_data.c

input data
*/

#include <stdarg.h>
#include <float.h>
#include "obpm.h"
#include "obpm_prototype.h"

#define MAXTOKEN (LINESIZE / 2 + 1)   // 1 行に入り得る語数の上限 (途中で切り捨てない)


// 警告を画面に出し、ログ用にも残す (ログはまだ開いていない。main が InputWarn を書き出す)
static void input_warning(const char *fmt, ...)
{
	char msg[512];
	va_list ap;
	va_start(ap, fmt);
	vsnprintf(msg, sizeof(msg), fmt, ap);
	va_end(ap);
	printf("*** warning : %s\n", msg);
	const size_t len = strlen(InputWarn);
	snprintf(InputWarn + len, sizeof(InputWarn) - len, "*** warning : %s\n", msg);
}


// 入力キーワードと値の型 (token[2] から順に d : 実数, i : 整数, s : 文字列)。
// 型を書いていない後続の値は検査しない。mesh は個別に検査する。
// nmax は値の最大個数 (BPM のキーワードだけ。0 = 検査しない)
static const struct { const char *key, *type; int nmax; } Keyword[] = {
	{"title", ""}, {"name", ""},
	{"xmesh", ""}, {"ymesh", ""}, {"zmesh", ""},
	{"material", ""}, {"geometry", "iidddddddd"},
	{"feed", "sdddddd"}, {"planewave", "ddi"}, {"point", "sddds"}, {"load", "sdddsd"}, {"rfeed", "d"},
	{"abc", "iidd"}, {"pbc", "iii"},
	{"frequency", "ddi"}, {"frequency1", "ddi"}, {"frequency2", "ddi"},
	{"solver", "iid"}, {"timestep", "d"}, {"pulsewidth", "d"}, {"plot3dgeom", "i"},
	// BPM
	{"beam", "ddd", 3}, {"refindex", "d", 1}, {"bend", "ddd", 3}, {"polarization", "", 2}, {"wideangle", "", 1},
	{"evdamp", "", 1}, {"smooth", "i", 1}, {"yee", "i", 1}, {"beamtilt", "dd", 2}, {"frames", "is", 2}, {"taper", "d", 1}, {"twist", "d", 1},
	{"ripfile", "", 1}, {"pml", "dd", 2}, {"symmetry", "", 2}, {"modes", "is", 2}, {"launch", ""},
	{"wlsweep", "i", 1}, {"tpa", "id", 2}, {"powersweep", "ddi", 4},
	// 後処理用 (obpm_post が読む)
	{"matchingloss", ""}, {"freqdiv", ""}, {"plotiter", ""}, {"plotfeed", ""}, {"plotpoint", ""},
	{"plotsmith", ""}, {"plotzin", ""}, {"plotyin", ""}, {"plotref", ""}, {"plotspara", ""}, {"plotcoupling", ""},
	{"plotfar0d", ""}, {"plotfar1d", ""}, {"plotfar2d", ""}, {"plotnear1d", ""}, {"plotnear2d", ""},
	{"far1dcomponent", ""}, {"far1ddb", ""}, {"far1dnorm", ""}, {"far1dscale", ""}, {"far1dstyle", ""},
	{"far2dcomponent", ""}, {"far2ddb", ""}, {"far2dobj", ""}, {"far2dscale", ""},
	{"near1ddb", ""}, {"near1dnoinc", ""}, {"near1dscale", ""},
	{"near2dcontour", ""}, {"near2ddb", ""}, {"near2ddim", ""}, {"near2dframe", ""}, {"near2dnoinc", ""},
	{"near2dobj", ""}, {"near2dscale", ""}, {"near2dzoom", ""},
	{"window2d", ""}, {"window2dwidth", ""}, {"window2dheight", ""}, {"window2dfont", ""},
};


// 数値として最後まで読めるか ("2um" や "1e2" (整数) を黙って読み違えないため)
static int is_number(const char *s, char type)
{
	char *endp = NULL;
	const double v = strtod(s, &endp);
	if ((endp == s) || (*endp != '\0') || !(fabs(v) <= DBL_MAX)) return 0;
	return (type != 'i') || ((double)atoi(s) == v);
}


// token[2] 以降の型を検査する。戻り値 : 0 = 正常, 1 = 不正な値, -1 = 知らないキーワード
static int check_tokens(char *token[], int ntoken, const char *prog, int version)
{
	const char *type = NULL;
	int nmax = 0;
	for (size_t n = 0; n < sizeof(Keyword) / sizeof(Keyword[0]); n++) {
		if (!strcmp(token[0], Keyword[n].key)) {
			type = Keyword[n].type;
			nmax = Keyword[n].nmax;
		}
	}
	if (type == NULL) return -1;
	if (!strcmp(token[0], "polarization") && (ntoken > 2) && strcmp(token[2], "full")) nmax = 1;
	if (!strcmp(token[0], "launch")       && (ntoken > 2) && strcmp(token[2], "mode")) nmax = 1;
	if ((nmax > 0) && (ntoken - 2 > nmax)) {
		input_warning("%s : extra value \"%.40s\" is ignored (at most %d).", token[0], token[2 + nmax], nmax);
	}
	if (!strcmp(token[0], "material")) {
		type = (!strcmp(prog, "OpenBPM") && (version < 22)) ? "dddd" : "idddd";
	}
	if (!strcmp(token[0], "xmesh") || !strcmp(token[0], "ymesh") || !strcmp(token[0], "zmesh")) {
		for (int n = 2; n < ntoken; n++) {
			if (!is_number(token[n], (n % 2) ? 'i' : 'd')) return 1;
		}
	}
	for (int n = 2; (n < ntoken) && (type[n - 2] != '\0'); n++) {
		if ((type[n - 2] != 's') && !is_number(token[n], type[n - 2])) return 1;
	}
	return 0;
}


int input_data(FILE *fp)
{
	int    ntoken, ngeom, nline;
	int    version = 0;
	int    nxr = 0, nyr = 0, nzr = 0;
	int    *dxr = NULL, *dyr = NULL, *dzr = NULL;
	double *xr = NULL, *yr = NULL, *zr = NULL;
	double *xfeed = NULL, *yfeed = NULL, *zfeed = NULL;
	double *xpoint = NULL, *ypoint = NULL, *zpoint = NULL;
	int    nload = 0;
	double *xload = NULL, *yload = NULL, *zload = NULL, *pload = NULL;
	char   *dload = NULL, *cload = NULL;
	char   prog[BUFSIZ];
	char   strline[LINESIZE], strkey[LINESIZE], strsave[LINESIZE];
	char   strprop[LINESIZE];
	char   *token[MAXTOKEN];
	const int array_inc = 10000;		// reduce malloc times
	const char sep[] = " \t";			// separator
	const char errfmt1[] = "*** too many %s data #%d\n";
	const char errfmt2[] = "*** invalid %s data\n";
	const char errfmt3[] = "*** invalid %s data #%d\n";

	// initialize

	InputWarn[0] = '\0';

	NMaterial = 2;  // air + PEC
	Material = (material_t *)malloc(NMaterial * sizeof(material_t));
	for (int64_t m = 0; m < NMaterial; m++) {
		Material[m].type = 1;
		Material[m].epsr = 1;
		Material[m].esgm = 0;
		Material[m].amur = 1;
		Material[m].msgm = 0;
	}

	NGeometry = 0;

	NFeed = 0;
	rFeed = 0;

	IPlanewave = 0;

	NPoint = 0;

	NInductor = 0;

	iABC = 0;  // Mur-1st
	PBCx = PBCy = PBCz = 0;

	Dt = 0;
	Tw = 0;

	Solver.maxiter = 3000;
	Solver.nout = 50;
	Solver.converg = 1e-3;

	BPM.w0 = 0;       // 0 = auto
	BPM.x0 = BPM.y0 = 0;
	BPM.center = 0;
	BPM.n0 = 0;       // 0 = auto
	BPM.RoC = 0;      // 0 = straight
	BPM.bendDir = 0;
	BPM.rho_e = 0;
	BPM.pol = 0;      // scalar
	BPM.polAngle = 0; // full-vector の入射偏波角 [deg] (0 = x 偏波)
	BPM.wideangle = 0;
	BPM.evdamp = 0;     // エバネッセント成分の減衰 (0 = なし)
	BPM.smooth = 0;     // 境界のセルの平均化 (0 = なし)
	BPM.yee = 0;        // 完全ベクトルの Yee 格子 (0 = 使わない)
	BPM.tiltx = BPM.tilty = 0;
	BPM.frames = 0;   // 0 = スナップショット記録なし
	BPM.framesComplex = 0;
	BPM.nmodes = 0;   // 0 = モード解析なし
	BPM.modeExcite = 0;
	BPM.taper = 1;    // 1 = テーパなし (出口/入口の横方向スケール比)
	BPM.twist = 0;    // 0 = ツイストなし [deg/m]
	BPM.symx = 0;     // 0 = 対称境界なし
	BPM.symy = 0;
	BPM.launchMode = -1;  // -1 = ガウシアン励振 (既定)
	BPM.ripfile[0] = '\0';   // "" = geometry から屈折率を構築 (従来動作)
	BPM.pmlw = 0;       // 0 = PML 無効 (従来の端部吸収体を使用)
	BPM.pmlR0 = 1e-20;  // PML の目標往復振幅反射率 (かすめ入射 kx = k0*n0 基準)
	BPM.launchNModes = 0; // 0 = ガウシアン励振
	BPM.wlsweep = 0;      // 0 = 先頭波長のみ (既定)

	// 非線形吸収 (TPA) と入力パワー掃引 (省略時は従来動作 = 線形単発)
	NTpaB = 0;
	TpaB = NULL;
	PowerSweep.npoints = 0;   // 0 = 掃引なし
	PowerSweep.pmin = PowerSweep.pmax = 0;
	PowerSweep.logscale = 0;

	NFreq1 =
	NFreq2 = 0;

	Freq1 = Freq2 = NULL;

	Plot3dGeom = 0;

	// read

	nline = 0;
	while (fgets(strline, sizeof(strline), fp) != NULL) {
		// 長すぎる行 : 残りを別の行として読まないように止める (コメントなら読み飛ばす)
		if ((strlen(strline) == sizeof(strline) - 1) && (strline[sizeof(strline) - 2] != '\n')) {
			int c;
			while (((c = fgetc(fp)) != EOF) && (c != '\n')) {}
			if (strline[0] == '#') continue;
			printf("*** too long line (> %d bytes) : \"%.40s...\"\n", LINESIZE - 2, strline);
			return 1;
		}

		// BOM (UTF-8) を読み飛ばす
		if ((nline == 0) && !strncmp(strline, "\xEF\xBB\xBF", 3)) {
			memmove(strline, strline + 3, strlen(strline + 3) + 1);
		}

		// skip a empty line
		if (strlen(strline) <= 1) continue;

		// skip a comment line
		if (strline[0] == '#') continue;

		// delete "\n"
		//printf("%zd\n", strlen(strline));
		if (strstr(strline, "\r\n") != NULL) {
			strline[strlen(strline) - 2] = '\0';
		}
		else if ((strstr(strline, "\r") != NULL) || (strstr(strline, "\n") != NULL)) {
			strline[strlen(strline) - 1] = '\0';
		}
		//printf("%zd\n", strlen(strline));

		// "end" -> break
		if (!strncmp(strline, "end", 3)) break;

		// save "strline"
		strcpy(strsave, strline);

		// token ("strline" is destroyed)
		ntoken = tokenize(strline, sep, token, MAXTOKEN);
		//for (int i = 0; i < ntoken; i++) printf("%d %s\n", i, token[i]);

		if ((ntoken == 0) || (token[0][0] == '#')) continue;

		// check number of data and "=" (exclude header)
		if ((nline > 0) && ((ntoken < 3) || strcmp(token[1], "="))) {
			if (strcmp(token[0], "title") && strcmp(token[0], "name")) {
				input_warning("\"%.80s\" is ignored (expected \"<keyword> = <value>\" with spaces around \"=\").", strsave);
			}
			continue;
		}

		// keyword
		strcpy(strkey, token[0]);

		// 行末のコメント (# で始まる語以降) を除き、値の型を検査する
		if ((nline > 0) && strcmp(strkey, "title") && strcmp(strkey, "name")) {
			for (int n = 2; n < ntoken; n++) {
				if (token[n][0] == '#') ntoken = n;
			}
			const int chk = check_tokens(token, ntoken, prog, version);
			if (chk < 0) {
				input_warning("unknown keyword \"%.40s\" is ignored.", strkey);
				continue;
			}
			if ((chk > 0) || (ntoken < 3)) {
				printf(errfmt2, strkey);
				printf("*** line : %s\n", strsave);
				return 1;
			}
		}

		// input
		if      (nline == 0) {
			strcpy(prog, strkey);
			// 1 行目のプログラム名。OpenFDTD-X (GUI) が書き出す .ofd は
			// "OpenFDTD" ヘッダだが入力形式は同一なので受け付ける。
			// 弾く場合は実際に読んだ名前を出す (GUI 連携時の切り分け用)。
			if (strcmp(prog, "OpenBPM") && strcmp(prog, "OpenFDTD") && strcmp(prog, "OpenTHFD")) {
				printf("*** not OpenBPM data : 1st line = \"%s\""
				       " (expected OpenBPM / OpenFDTD / OpenTHFD)\n", prog);
				return 1;
			}
			if (ntoken < 3) {
				printf("%s\n", "*** no version data");
				return 1;
			}
			version = (10 * atoi(token[1])) + atoi(token[2]);
			nline++;
		}
		else if (!strcmp(strkey, "title")) {
			snprintf(Title, sizeof(Title), "%s", strchr(strsave, '=') + 2);
		}
		else if (!strcmp(strkey, "xmesh")) {
			if ((ntoken < 5) || (ntoken % 2 == 0)) {
				printf(errfmt2, strkey);
				return 1;
			}
			nxr = (ntoken - 3) / 2;
			free(xr);
			free(dxr);
			xr = (double *)malloc((nxr + 1) * sizeof(double));
			dxr = (int *)malloc(nxr * sizeof(int));
			sscanf(token[2], "%lf", &xr[0]);
			for (int i = 0; i < nxr; i++) {
				sscanf(token[2 * i + 3], "%d", &dxr[i]);
				sscanf(token[2 * i + 4], "%lf", &xr[i + 1]);
			}
		}
		else if (!strcmp(strkey, "ymesh")) {
			if ((ntoken < 5) || (ntoken % 2 == 0)) {
				printf(errfmt2, strkey);
				return 1;
			}
			nyr = (ntoken - 3) / 2;
			free(yr);
			free(dyr);
			yr = (double *)malloc((nyr + 1) * sizeof(double));
			dyr = (int *)malloc(nyr * sizeof(int));
			sscanf(token[2], "%lf", &yr[0]);
			for (int j = 0; j < nyr; j++) {
				sscanf(token[2 * j + 3], "%d", &dyr[j]);
				sscanf(token[2 * j + 4], "%lf", &yr[j + 1]);
			}
		}
		else if (!strcmp(strkey, "zmesh")) {
			if ((ntoken < 5) || (ntoken % 2 == 0)) {
				printf(errfmt2, strkey);
				return 1;
			}
			nzr = (ntoken - 3) / 2;
			free(zr);
			free(dzr);
			zr = (double *)malloc((nzr + 1) * sizeof(double));
			dzr = (int *)malloc(nzr * sizeof(int));
			sscanf(token[2], "%lf", &zr[0]);
			for (int k = 0; k < nzr; k++) {
				sscanf(token[2 * k + 3], "%d", &dzr[k]);
				sscanf(token[2 * k + 4], "%lf", &zr[k + 1]);
			}
		}
		else if (!strcmp(strkey, "material")) {
			if (ntoken < 7) {
				printf(errfmt3, strkey, (int)NMaterial - 1);
				return 1;
			}
			if (NMaterial % array_inc == 2) {   // 2 : initial set (air + PEC)
				Material = (material_t *)realloc(Material, (NMaterial + array_inc) * sizeof(material_t));
			}

			if (NMaterial >= MAXMATERIAL) {
				printf(errfmt1, strkey, (int)NMaterial - 1);
				return 1;
			}

			int type = 1;
			double epsr = 1, esgm = 0, amur = 1, msgm = 0;
			double einf = 0, ae = 0, be = 0, ce = 0;
			if (!strcmp(prog, "OpenBPM") && (version < 22)) {
				type = 1;
				epsr = atof(token[2]);
				esgm = atof(token[3]);
				amur = atof(token[4]);
				msgm = atof(token[5]);
			}
			else if (!strcmp(token[2], "1")) {
				type = 1;
				epsr = atof(token[3]);
				esgm = atof(token[4]);
				amur = atof(token[5]);
				msgm = atof(token[6]);
			}
			else if (!strcmp(token[2], "2")) {
				type = 2;
				einf = atof(token[3]);
				ae   = atof(token[4]);
				be   = atof(token[5]);
				ce   = atof(token[6]);
				epsr = 1;
				esgm = 0;
				amur = 1;
				msgm = 0;
			}
			else {
				printf(errfmt3, strkey, (int)NMaterial - 1);
				return 1;
			}
			if ((type == 1) && ((epsr <= 0) || (esgm < 0) || (amur <= 0) || (msgm < 0))) {
				printf(errfmt3, strkey, (int)NMaterial - 1);
				return 1;
			}
			else if ((type == 2) && (einf <= 0)) {
				printf(errfmt3, strkey, (int)NMaterial - 1);
				return 1;
			}
			Material[NMaterial].type = type;
			Material[NMaterial].epsr = epsr;
			Material[NMaterial].esgm = esgm;
			Material[NMaterial].amur = amur;
			Material[NMaterial].msgm = msgm;
			Material[NMaterial].einf = einf;
			Material[NMaterial].ae   = ae;
			Material[NMaterial].be   = be;
			Material[NMaterial].ce   = ce;
			NMaterial++;
			//printf("%d\n", NMaterial);
		}
		else if (!strcmp(strkey, "geometry")) {
			if (ntoken < 4) {
				printf(errfmt3, strkey, (int)NGeometry + 1);
				return 1;
			}
			if (NGeometry % array_inc == 0) {
				Geometry = (geometry_t *)realloc(Geometry, (NGeometry + array_inc) * sizeof(geometry_t));
			}
			if ((atoi(token[2]) < 0) || ((int)(id_t)atoi(token[2]) != atoi(token[2]))) {   // id_t の範囲外
				printf(errfmt3, strkey, (int)NGeometry + 1);
				return 1;
			}
			Geometry[NGeometry].m     = (id_t)atoi(token[2]);
			Geometry[NGeometry].shape = atoi(token[3]);
			switch (Geometry[NGeometry].shape) {
				case 1:
				case 2:
				case 11:
				case 12:
				case 13:
					ngeom = 6;
					break;
				case 31:
				case 32:
				case 33:
				case 41:
				case 42:
				case 43:
				case 51:
				case 52:
				case 53:
					ngeom = 8;
					break;
				default:
					ngeom = 0;
					break;
			}
			if ((ngeom == 0) || (ntoken < 4 + ngeom)) {
				printf(errfmt3, strkey, (int)NGeometry + 1);
				return 1;
			}
			for (int n = 0; n < ngeom; n++) {
				Geometry[NGeometry].g[n] = atof(token[4 + n]);
			}
			NGeometry++;
		}
		else if (!strcmp(strkey, "name")) {
			;
		}
		else if (!strcmp(strkey, "feed")) {
			if (ntoken > 8) {
				Feed  = (feed_t *)realloc(Feed,  (NFeed + 1) * sizeof(feed_t));
				xfeed = (double *)realloc(xfeed, (NFeed + 1) * sizeof(double));
				yfeed = (double *)realloc(yfeed, (NFeed + 1) * sizeof(double));
				zfeed = (double *)realloc(zfeed, (NFeed + 1) * sizeof(double));
				Feed[NFeed].dir   = (char)toupper((int)token[2][0]);
				xfeed[NFeed]      = atof(token[3]);
				yfeed[NFeed]      = atof(token[4]);
				zfeed[NFeed]      = atof(token[5]);
				if (NFeed == 0) {
					BPM.feedx = xfeed[0];
					BPM.feedy = yfeed[0];
				}
				Feed[NFeed].volt  = atof(token[6]);
				Feed[NFeed].delay = atof(token[7]);
				Feed[NFeed].z0    = atof(token[8]);
				NFeed++;
			}
			else {
				printf(errfmt3, strkey, NFeed + 1);
				return 1;
			}
		}
		else if (!strcmp(strkey, "planewave")) {
			if (ntoken < 5) {
				printf(errfmt2, strkey);
				return 1;
			}
			IPlanewave = 1;
			Planewave.theta = atof(token[2]);
			Planewave.phi   = atof(token[3]);
			Planewave.pol   = atoi(token[4]);
		}
		else if (!strcmp(strkey, "point")) {
			//if (((NPoint == 0) && (ntoken < 7)) || (ntoken < 6)) {
			if (ntoken < 6) {
				printf(errfmt3, strkey, NPoint + 1);
				return 1;
			}
			Point  = (point_t *)realloc(Point,  (NPoint + 1) * sizeof(point_t));
			xpoint = (double *) realloc(xpoint, (NPoint + 1) * sizeof(double));
			ypoint = (double *) realloc(ypoint, (NPoint + 1) * sizeof(double));
			zpoint = (double *) realloc(zpoint, (NPoint + 1) * sizeof(double));
			Point[NPoint].dir = (char)toupper((int)token[2][0]);
			xpoint[NPoint]    = atof(token[3]);
			ypoint[NPoint]    = atof(token[4]);
			zpoint[NPoint]    = atof(token[5]);
			if (NPoint == 0) {
				// propagation on port #1
				if (ntoken > 6) {
					strcpy(strprop, token[6]);
				}
				else {
					strcpy(strprop, "+X");
				}
			}
			NPoint++;
		}
		else if (!strcmp(strkey, "load")) {
			if (ntoken < 8) {
				printf(errfmt3, strkey, nload + 1);
				return 1;
			}
			dload = (char   *)realloc(dload, (nload + 1) * sizeof(char));
			xload = (double *)realloc(xload, (nload + 1) * sizeof(double));
			yload = (double *)realloc(yload, (nload + 1) * sizeof(double));
			zload = (double *)realloc(zload, (nload + 1) * sizeof(double));
			cload = (char   *)realloc(cload, (nload + 1) * sizeof(char));
			pload = (double *)realloc(pload, (nload + 1) * sizeof(double));
			dload[nload] = (char)toupper((int)token[2][0]);
			xload[nload] = atof(token[3]);
			yload[nload] = atof(token[4]);
			zload[nload] = atof(token[5]);
			cload[nload] = (char)toupper((int)token[6][0]);
			pload[nload] = atof(token[7]);
			nload++;
		}
		else if (!strcmp(strkey, "rfeed")) {
			rFeed = atof(token[2]);
		}
		else if (!strcmp(strkey, "abc")) {
			if      ((ntoken >= 3) && !strncmp(token[2], "0", 1)) {
				iABC = 0;
			}
			else if ((ntoken >= 6) && !strncmp(token[2], "1", 1)) {
				iABC = 1;
				cPML.l = atoi(token[3]);
				cPML.m = atof(token[4]);
				cPML.r0 = atof(token[5]);
			}
			else {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "pbc")) {
			if      (ntoken >= 5) {
				PBCx = atoi(token[2]);
				PBCy = atoi(token[3]);
				PBCz = atoi(token[4]);
			}
			else {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "frequency1")) {
			if (ntoken < 5) {
				printf(errfmt2, strkey);
				return 1;
			}
			if (ntoken > 4) {
				double f0 = atof(token[2]);
				double f1 = atof(token[3]);
				int fdiv = atoi(token[4]);
				if (fdiv < 0) {
					printf(errfmt2, strkey);
					return 1;
				}
				double df = (fdiv > 0) ? (f1 - f0) / fdiv : 0;
				NFreq1 = fdiv + 1;
				free(Freq1);
				Freq1 = (double *)malloc(NFreq1 * sizeof(double));
				for (int n = 0; n < NFreq1; n++) {
					Freq1[n] = f0 + (n * df);
				}
			}
		}
		else if (!strcmp(strkey, "frequency2")) {
			if (ntoken < 5) {
				printf(errfmt2, strkey);
				return 1;
			}
			if (ntoken > 4) {
				double f0 = atof(token[2]);
				double f1 = atof(token[3]);
				int fdiv = atoi(token[4]);
				if (fdiv < 0) {
					printf(errfmt2, strkey);
					return 1;
				}
				double df = (fdiv > 0) ? (f1 - f0) / fdiv : 0;
				NFreq2 = fdiv + 1;
				free(Freq2);
				Freq2 = (double *)malloc(NFreq2 * sizeof(double));
				for (int n = 0; n < NFreq2; n++) {
					Freq2[n] = f0 + (n * df);
				}
			}
		}
		else if (!strcmp(prog, "OpenTHFD") && !strcmp(strkey, "frequency")) {
			if (ntoken < 5) {
				printf(errfmt2, strkey);
				return 1;
			}
			if (ntoken > 4) {
				double f0 = atof(token[2]);
				double f1 = atof(token[3]);
				int fdiv = atoi(token[4]);
				if (fdiv < 0) {
					printf(errfmt2, strkey);
					return 1;
				}
				double df = (fdiv > 0) ? (f1 - f0) / fdiv : 0;
				NFreq1 = NFreq2 = fdiv + 1;
				free(Freq1);
				Freq1 = (double *)malloc(NFreq1 * sizeof(double));
				free(Freq2);
				Freq2 = (double *)malloc(NFreq2 * sizeof(double));
				for (int n = 0; n < NFreq1; n++) {
					Freq1[n] = Freq2[n] = f0 + (n * df);
				}
			}
		}
		else if (!strcmp(strkey, "solver")) {
			if (ntoken > 4) {
				Solver.maxiter = atoi(token[2]);
				Solver.nout    = atoi(token[3]);
				Solver.converg = atof(token[4]);
				if ((Solver.nout > 0) && (Solver.maxiter % Solver.nout != 0)) {
					Solver.maxiter = (Solver.maxiter / Solver.nout + 1) * Solver.nout;
				}
			}
		}
		else if (!strcmp(strkey, "timestep")) {
			Dt = atof(token[2]);
		}
		else if (!strcmp(strkey, "pulsewidth")) {
			Tw = atof(token[2]);
		}
		else if (!strcmp(strkey, "plot3dgeom")) {
			Plot3dGeom = atoi(token[2]);
		}
		else if (!strcmp(strkey, "beam")) {
			// beam = <w0[m]> [<x0[m]> <y0[m]>]
			BPM.w0 = atof(token[2]);
			if (BPM.w0 <= 0) {
				printf(errfmt2, strkey);
				return 1;
			}
			if (ntoken == 4) {   // y0 が無い
				printf(errfmt2, strkey);
				return 1;
			}
			if (ntoken > 4) {
				BPM.x0 = atof(token[3]);
				BPM.y0 = atof(token[4]);
				BPM.center = 1;
			}
		}
		else if (!strcmp(strkey, "refindex")) {
			// refindex = <n0> : BPM reference refractive index
			BPM.n0 = atof(token[2]);
			if (BPM.n0 <= 0) {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "bend")) {
			// bend = <RoC[m]> [<direction[deg]> [<rho_e>]] : 曲げ半径 (等価屈折率法)
			BPM.RoC = atof(token[2]);
			if (BPM.RoC <= 0) {
				printf(errfmt2, strkey);
				return 1;
			}
			if (ntoken > 3) BPM.bendDir = atof(token[3]);
			if (ntoken > 4) BPM.rho_e = atof(token[4]);
		}
		else if (!strcmp(strkey, "polarization")) {
			// polarization = <scalar|x|y> : 半ベクトル BPM の偏波方向
			// polarization = full [<angle[deg]>] : 完全ベクトル BPM (Ex/Ey を交差項で結合)。
			//   angle は入射の偏波角 (0 = x, 90 = y)。Ex = cos, Ey = sin で分配する
			if      (!strcmp(token[2], "x")) BPM.pol = 1;
			else if (!strcmp(token[2], "y")) BPM.pol = 2;
			else if (!strcmp(token[2], "full")) {
				BPM.pol = 3;
				if (ntoken > 3) {
					char *endp = NULL;
					BPM.polAngle = strtod(token[3], &endp);
					if ((endp == token[3]) || (*endp != '\0') || !(fabs(BPM.polAngle) <= 360)) {   // nan / inf も弾く
						printf(errfmt2, strkey);
						return 1;
					}
				}
			}
			else if (!strcmp(token[2], "scalar") || !strcmp(token[2], "0")) BPM.pol = 0;
			else {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "wideangle")) {
			// wideangle = <0|1|2> : 広角 BPM (Pade(1,1))
			//   1 = ADI 分離 (高速。斜め方向の伝搬に分離誤差が残る)
			//   2 = 分離せずに解く (反復法。x, y 両方向に傾く波も正確)
			if (strcmp(token[2], "0") && strcmp(token[2], "1") && strcmp(token[2], "2")) {
				printf(errfmt2, strkey);
				return 1;
			}
			BPM.wideangle = atoi(token[2]);
		}
		else if (!strcmp(strkey, "evdamp")) {
			// evdamp = <beta> : エバネッセント成分の減衰係数 (無次元, 0 = なし)。
			//   高コントラストの半ベクトル / 完全ベクトルで偽の成長モードを止める (目安 0.05)
			char *endp = NULL;
			BPM.evdamp = strtod(token[2], &endp);
			if ((endp == token[2]) || (*endp != '\0') || !(BPM.evdamp >= 0) || (BPM.evdamp > 1)) {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "smooth")) {
			// smooth = <n> : 境界のセルの比誘電率を n x n 点で面積平均する (0, 1 = なし, 最大 64)
			char *endp = NULL;
			const long v = strtol(token[2], &endp, 10);
			if ((endp == token[2]) || (*endp != '\0') || (v < 0) || (v > 64)) {
				printf(errfmt2, strkey);
				return 1;
			}
			BPM.smooth = (int)v;
		}
		else if (!strcmp(strkey, "yee")) {
			// yee = <0|1> : 完全ベクトルの Ex, Ey を半セルずらした格子 (Yee 格子) に置く
			if (strcmp(token[2], "0") && strcmp(token[2], "1")) {
				printf(errfmt2, strkey);
				return 1;
			}
			BPM.yee = atoi(token[2]);
		}
		else if (!strcmp(strkey, "beamtilt")) {
			// beamtilt = <theta_x[deg]> [<theta_y[deg]>] : 入射ビームの傾き
			BPM.tiltx = atof(token[2]);
			if (ntoken > 3) BPM.tilty = atof(token[3]);
		}
		else if (!strcmp(strkey, "frames")) {
			// frames = <interval> [complex] : |E(x,y)|^2 スナップショットの記録間隔
			// [z ステップ] (0 = 記録なし。/field/frames へ出力)。
			// complex 指定時は複素電界も /field/frames_r, /field/frames_i へ出力する
			// (位相分布の表示用。記憶容量は 3 倍になる)
			BPM.frames = atoi(token[2]);
			BPM.framesComplex = ((ntoken > 3) && !strcmp(token[3], "complex")) ? 1 : 0;
			if ((BPM.frames < 0) || ((ntoken > 3) && !BPM.framesComplex)) {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "taper")) {
			// taper = <ratio> : 出口での横方向スケール比 (入口 = 1)。
			// 屈折率分布を z に沿って相似縮小/拡大する (座標変換, 近軸パス由来)
			BPM.taper = atof(token[2]);
		}
		else if (!strcmp(strkey, "twist")) {
			// twist = <rate[deg/m]> : 導波路のツイスト率 (座標系を z に沿って回転)
			BPM.twist = atof(token[2]);
		}
		else if (!strcmp(strkey, "ripfile")) {
			// ripfile = <path> : 屈折率分布の直接入力 (geometry の代わりに使用)。
			//   .csv          : 2D (Ny 行 x Nx 列, 実数 n)。全スライス共通 (z 不変)
			//   .h5 / .hdf5   : データセット /rip/n。2D (Ny x Nx) または
			//                   3D (Nz x Ny x Nx) の実数 n
			// 相対パスは入力 .ofd のディレクトリ基準でも解決される。
			// 読み込みと寸法検証はソルバー側 (solve_bpm) で行う。
			if (strlen(token[2]) >= sizeof(BPM.ripfile)) {
				printf(errfmt2, strkey);
				return 1;
			}
			strcpy(BPM.ripfile, token[2]);
		}
		else if (!strcmp(strkey, "pml")) {
			// pml = <width[m]> [<R0>] : 横方向境界の PML (複素座標伸長)
			//   width : PML 層の厚さ [m] (領域の内側に確保する。4 辺に適用)
			//   R0    : 目標往復振幅反射率 (既定 1e-20)。かすめ入射
			//           (横方向波数 kx = k0*n0) を基準に減衰係数を決める:
			//             sigma_max = -(m+1)*ln(R0) / (2*k0*n0*width),  m = 3
			// 指定時は従来の端部吸収体 (multiplier) を無効化する。
			BPM.pmlw = atof(token[2]);
			if (ntoken > 3) BPM.pmlR0 = atof(token[3]);
			if ((BPM.pmlw <= 0) || (BPM.pmlR0 <= 0) || (BPM.pmlR0 >= 1)) {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "symmetry")) {
			// symmetry = <x|y|xy> [sym|anti] : 対称境界 (計算領域を 1/2〜1/4 に削減)
			// 鏡像面は指定軸のメッシュ始端 (x = xmesh の始点 / y = ymesh の始点)。
			// メッシュには半領域のみを与えること (出力も半領域になる)
			const int t = ((ntoken > 3) && !strcmp(token[3], "anti")) ? 2 : 1;
			if (strchr(token[2], 'x') != NULL) BPM.symx = t;
			if (strchr(token[2], 'y') != NULL) BPM.symy = t;
			if ((strspn(token[2], "xy") != strlen(token[2])) ||
			    ((ntoken > 3) && strcmp(token[3], "sym") && strcmp(token[3], "anti"))) {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "modes")) {
			// modes = <nModes> [excite] : 入力断面のモード解析 (bpm/vmodes.cpp)。
			// neff を obpm.log へ、モード形状を /modes へ出力する。
			// excite 指定で入射ビームを基本モードに置き換える (モード整合励振)
			BPM.nmodes = atoi(token[2]);
			BPM.modeExcite = ((ntoken > 3) && !strcmp(token[3], "excite")) ? 1 : 0;
			if ((BPM.nmodes < 0) || ((ntoken > 3) && !BPM.modeExcite)) {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "launch")) {
			// launch = gauss | mode [<m>[:<coef>] ...] : 励振方法 (既定 gauss)
			// mode 指定時は先頭スライスの屈折率分布から導波モードを
			// 求めて励振する (m 省略時は基本モード 0)。複数指定すると重ね合わせ、
			// <m>:<coef> で係数を与える (省略時 1)。入力電力は feed 電圧^2 に
			// 正規化されるため、係数は分岐比のみを決める
			if      (!strcmp(token[2], "mode")) {
				BPM.launchNModes = 0;
				for (int n = 3; n < ntoken; n++) {
					if (BPM.launchNModes >= BPM_MAX_LAUNCH_MODES) {
						printf(errfmt2, strkey);
						return 1;
					}
					// "<m>" または "<m>:<coef>"
					char *sep = strchr(token[n], ':');
					double coef = 1;
					if (sep != NULL) {
						*sep = '\0';
						if (!is_number(sep + 1, 'd')) {
							printf(errfmt2, strkey);
							return 1;
						}
						coef = atof(sep + 1);
					}
					if (!is_number(token[n], 'i')) {
						printf(errfmt2, strkey);
						return 1;
					}
					const int idx = atoi(token[n]);
					if ((idx < 0) || (coef == 0)) {
						printf(errfmt2, strkey);
						return 1;
					}
					BPM.launchIdx[BPM.launchNModes] = idx;
					BPM.launchCoef[BPM.launchNModes] = coef;
					BPM.launchNModes++;
				}
				if (BPM.launchNModes == 0) {
					// 引数省略時は基本モード
					BPM.launchIdx[0] = 0;
					BPM.launchCoef[0] = 1;
					BPM.launchNModes = 1;
				}
				// 同じモードの係数が打ち消し合うと、励振する界が 0 になる
				double cmax = 0, smax = 0;
				for (int n = 0; n < BPM.launchNModes; n++) {
					double sum = 0;
					for (int k = 0; k < BPM.launchNModes; k++) {
						if (BPM.launchIdx[k] == BPM.launchIdx[n]) sum += BPM.launchCoef[k];
					}
					cmax = MAX(cmax, fabs(BPM.launchCoef[n]));
					smax = MAX(smax, fabs(sum));
				}
				if (smax < 1e-9 * cmax) {
					printf(errfmt2, strkey);
					return 1;
				}
				BPM.launchMode = BPM.launchIdx[0];
			}
			else if (!strcmp(token[2], "gauss")) {
				BPM.launchMode = -1;
				BPM.launchNModes = 0;
			}
			else {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "wlsweep")) {
			// wlsweep = <0|1> : 波長掃引 (frequency2 の全点を順に計算する)
			// 省略時 (0) は先頭周波数のみ = 従来動作
			BPM.wlsweep = atoi(token[2]);
			if ((BPM.wlsweep != 0) && (BPM.wlsweep != 1)) {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "tpa")) {
			// tpa = <material id> <beta[cm/GW]> : 二光子吸収 (TPA) 係数
			// (メタマテリアル装荷 Si 導波路の実測例 : beta = 424 cm/GW,
			//  Honda, Shoji, Amemiya, Opt. Lett. 49, 5811 (2024))
			if (ntoken < 4) {
				printf(errfmt2, strkey);
				return 1;
			}
			TpaB = (tpab_t *)realloc(TpaB, (NTpaB + 1) * sizeof(tpab_t));
			TpaB[NTpaB].m    = (id_t)atoi(token[2]);
			TpaB[NTpaB].beta = atof(token[3]);
			if ((TpaB[NTpaB].beta <= 0) || (atoi(token[2]) < 0) || ((int)(id_t)atoi(token[2]) != atoi(token[2]))) {
				printf(errfmt2, strkey);
				return 1;
			}
			NTpaB++;
		}
		else if (!strcmp(strkey, "powersweep")) {
			// powersweep = <Pmin[W]> <Pmax[W]> <npoints> [log|lin] : 入力パワー掃引
			// (光活性化関数曲線 P_out(P_in) の抽出用。省略時は従来の単発計算)
			if (ntoken < 5) {
				printf(errfmt2, strkey);
				return 1;
			}
			PowerSweep.pmin    = atof(token[2]);
			PowerSweep.pmax    = atof(token[3]);
			PowerSweep.npoints = atoi(token[4]);
			PowerSweep.logscale = 0;  // 既定 lin
			if (ntoken > 5) {
				if      (!strcmp(token[5], "log")) PowerSweep.logscale = 1;
				else if (!strcmp(token[5], "lin")) PowerSweep.logscale = 0;
				else {
					printf(errfmt2, strkey);
					return 1;
				}
			}
			if ((PowerSweep.pmin <= 0) || (PowerSweep.pmax < PowerSweep.pmin) ||
			    (PowerSweep.npoints < 1)) {
				printf(errfmt2, strkey);
				return 1;
			}
			if ((PowerSweep.npoints == 1) && (PowerSweep.pmax > PowerSweep.pmin)) {
				input_warning("powersweep : only Pmin = %g [W] is computed (npoints = 1).", PowerSweep.pmin);
			}
		}
	}
/*
	// debug
	//printf("title = %s\n", Title);
	//printf("xmesh = %e", xr[0]); for (int i = 0; i < nxr; i++) printf(" %d %e", dxr[i], xr[i + 1]); printf("\n");
	//printf("ymesh = %e", yr[0]); for (int j = 0; j < nyr; j++) printf(" %d %e", dyr[j], yr[j + 1]); printf("\n");
	//printf("zmesh = %e", zr[0]); for (int k = 0; k < nzr; k++) printf(" %d %e", dzr[k], zr[k + 1]); printf("\n");
	//for (int n = 0; n < NMaterial; n++) if (Material[n].type == 1) printf("material = %d %.3e %.3e %.3e %.3e\n", Material[n].epsr, Material[n].esgm, Material[n].amur, Material[n].msgm);
	//for (int n = 0; n < NMaterial; n++) if (Material[n].type == 2) printf("material = %.3e %.3e %.3e %.3e\n", Material[n].einf, Material[n].ae, Material[n].be, Material[n].ce);
	//for (int n = 0; n < NGeometry; n++) printf("geometry = %d %.3e %.3e %.3e %.3e %.3e %.3e\n", Geometry[n].m, Geometry[n].g[0], Geometry[n].g[1], Geometry[n].g[2], Geometry[n].g[3], Geometry[n].g[4], Geometry[n].g[5]);
	//for (int n = 0; n < NFeed; n++) printf("feed = %c %e %e %e %e\n", Feed[n].dir, xfeed[n], yfeed[n], zfeed[n], Feed[n].volt);
	//for (int n = 0; n < NFreq1; n++) printf("frequency1 = %e\n", Freq1[n]);
	//for (int n = 0; n < NFreq2; n++) printf("frequency2 = %e\n", Freq2[n]);
	//printf("%d %d %e %e\n", iABC, cPML.l, cPML.m, cPML.r0);
	//printf("solver = %d %d %e\n", Solver.maxiter, Solver.nout, Solver.converg);
*/
	// error check

	if (nxr <= 0) {
		printf("%s\n", "*** no xmesh data");
		return 1;
	}
	if (nyr <= 0) {
		printf("%s\n", "*** no ymesh data");
		return 1;
	}
	if (nzr <= 0) {
		printf("%s\n", "*** no zmesh data");
		return 1;
	}
	for (int i = 0; i < nxr; i++) {
		if ((xr[i] >= xr[i + 1]) || (dxr[i] <= 0)) {
			printf("%s\n", "*** invalid xmesh data");
			return 1;
		}
	}
	for (int j = 0; j < nyr; j++) {
		if ((yr[j] >= yr[j + 1]) || (dyr[j] <= 0)) {
			printf("%s\n", "*** invalid ymesh data");
			return 1;
		}
	}
	for (int k = 0; k < nzr; k++) {
		if ((zr[k] >= zr[k + 1]) || (dzr[k] <= 0)) {
			printf("%s\n", "*** invalid zmesh data");
			return 1;
		}
	}
	if (!NFeed && !IPlanewave) {
		printf("%s\n", "*** no source");
		return 1;
	}
	if (NFeed && IPlanewave) {
		printf("%s\n", "*** feed and planewave");
		return 1;
	}
	if ((Solver.maxiter <= 0) || (Solver.nout <= 0)) {
		printf("%s\n", "*** invalid solver data");
		return 1;
	}

	for (int64_t n = 0; n < NGeometry; n++) {
		if (Geometry[n].m >= NMaterial) {
			printf("*** invalid material id of geometry data #%zd\n", n + 1);
			return 1;
		}
	}
	for (int n = 0; n < NTpaB; n++) {
		if (TpaB[n].m >= NMaterial) {
			printf("*** invalid material id of tpa data #%d\n", n + 1);
			return 1;
		}
	}
	for (int n = 0; n < NFeed; n++) {
		if ((Feed[n].dir != 'X') && (Feed[n].dir != 'Y') && (Feed[n].dir != 'Z')) {
			printf("%s #%d\n", "*** invalid feed direction", n + 1);
			return 1;
		}
	}
	for (int n = 0; n < NPoint; n++) {
		if ((Point[n].dir != 'X') && (Point[n].dir != 'Y') && (Point[n].dir != 'Z')) {
			printf("%s #%d\n", "*** invalid point direction", n + 1);
			return 1;
		}
	}
	for (int n = 0; n < nload; n++) {
		if (((dload[n] != 'X') && (dload[n] != 'Y') && (dload[n] != 'Z')) ||
		    ((cload[n] != 'R') && (cload[n] != 'C') && (cload[n] != 'L'))) {
			printf("*** invalid load parameter #%d\n", n + 1);
			return 1;
		}
	}

	// warnings
/*
	if ((NFreq1 <= 0) && (NFreq2 <= 0)) {
		printf("%s\n", "*** no frequency data");
	}
*/
	// PBC -> Mur-1st
	if ((iABC == 1) && (PBCx || PBCy || PBCz)) {
		printf("%s\n", "*** warning : PBC -> Mur-1st");
		iABC = 0;
	}

	// number of cells
	setup_cells(nxr, nyr, nzr, dxr, dyr, dzr);

	// node
	setup_node(nxr, nyr, nzr, xr, yr, zr, dxr, dyr, dzr);
	if (UniformMesh) {
		setup_uniform_mesh();
	}

	// cell center
	setup_center();

	// BPM で使わない・解釈が変わる入力の確認 (UniformMesh = 1 は obpm / obpm_cuda)
	if (UniformMesh) {
		const double *freq = (NFreq2 > 0) ? Freq2 : Freq1;
		const int nfreq = (NFreq2 > 0) ? NFreq2 : NFreq1;
		for (int n = 0; n < (BPM.wlsweep ? nfreq : MIN(nfreq, 1)); n++) {
			if (freq[n] <= 0) {
				printf("*** invalid frequency data : %g [Hz]\n", freq[n]);
				return 1;
			}
		}
		if (nfreq == 0) {
			input_warning("no frequency data. The wavelength is set to 1.55e-6 [m].");
		}
		else if (SPEED_OF_LIGHT / freq[0] > 10 * MAX(Xn[Nx] - Xn[0], Yn[Ny] - Yn[0])) {
			input_warning("the wavelength %.3e [m] is much larger than the cross section. Is the frequency given in [Hz]?",
			              SPEED_OF_LIGHT / freq[0]);
		}
		if ((NFeed > 0) && (Feed[0].volt == 0)) {
			printf("*** invalid feed data : voltage is 0 (no input beam)\n");
			return 1;
		}
		if (NFeed > 1) {
			input_warning("only the first of %d feeds is used by the BPM solver.", NFeed);
		}
		if ((NFeed > 0) && (nearest(zfeed[0], 0, Nz, Zn) != 0)) {
			input_warning("the z position of the feed is ignored. The beam is launched at the first z node.");
		}
		// ビーム中心 (beam の x0 y0、無ければ給電点) が計算領域の外
		const double bx = BPM.center ? BPM.x0 : (NFeed > 0) ? xfeed[0] : Xn[0];
		const double by = BPM.center ? BPM.y0 : (NFeed > 0) ? yfeed[0] : Yn[0];
		const double beps = EPS * ((Xn[Nx] - Xn[0]) + (Yn[Ny] - Yn[0]));
		if ((bx < Xn[0] - beps) || (bx > Xn[Nx] + beps) || (by < Yn[0] - beps) || (by > Yn[Ny] + beps)) {
			input_warning("the beam center (%g, %g) is outside of the mesh.", bx, by);
		}
		// 鏡像面に対して対称にならない構造 (半領域では表せない)
		if ((BPM.symx || BPM.symy) && (BPM.twist != 0)) {
			input_warning("twist is not symmetric about the mirror plane. Use the full domain instead of 'symmetry'.");
		}
		if ((BPM.RoC > 0) && ((BPM.symx && (fabs(cos(BPM.bendDir * DTOR)) > 1e-6)) ||
		                      (BPM.symy && (fabs(sin(BPM.bendDir * DTOR)) > 1e-6)))) {
			input_warning("the bend direction is not parallel to the mirror plane. Use the full domain instead of 'symmetry'.");
		}
		if ((BPM.symx && (BPM.tiltx != 0)) || (BPM.symy && (BPM.tilty != 0))) {
			input_warning("the tilted beam is not symmetric about the mirror plane (its mirror image is launched too)."
			              " Use the full domain instead of 'symmetry'.");
		}
		int pec = 0;
		for (int64_t n = 0; n < NGeometry; n++) {
			if (Geometry[n].m == 1) pec = 1;
		}
		if (pec && (BPM.ripfile[0] == '\0')) {
			input_warning("PEC geometry (material id = 1) is treated as vacuum by the BPM solver.");
		}
		for (int64_t m = 2; m < NMaterial; m++) {
			if ((Material[m].amur != 1) || (Material[m].msgm != 0)) {
				input_warning("magnetic parameters (amur, msgm) of material #%d are ignored by the BPM solver.", (int)m);
			}
		}
	}

	// feed
	if (NFeed) {
		setup_feed(xfeed, yfeed, zfeed);
	}

	// plane wave
	if (IPlanewave) {
		if (NFreq2 <= 0) {   // 波形の周波数に使う
			printf("%s\n", "*** no frequency2 data (planewave)");
			return 1;
		}
		setup_planewave();
	}

	// point
	if (NPoint) {
		setup_point(xpoint, ypoint, zpoint, strprop);
	}

	// load
	// (BPM では使わないので、材料と形状に変換しない)
	NLoad = nload;
	if (nload && !UniformMesh) {
		setup_load(nload, dload, xload, yload, zload, cload, pload, array_inc);
	}

	// fit geometry without thickness
	if (NGeometry) {
		fitgeometry();
	}

	// 完全ベクトル BPM の対称境界では Ex と Ey が逆のパリティになる (bpm/wabpm.cpp 参照) ので、
	// 両成分を含む斜めの偏波は半領域で表せない。偏波角は 0 / 90 度 (の整数倍) だけを許す
	if ((BPM.pol == 3) && (BPM.symx || BPM.symy) && (fabs(remainder(BPM.polAngle, 90)) > 1e-9)) {
		printf("*** invalid polarization data : 'polarization = full <angle>' with 'symmetry' requires an angle of 0 or 90\n");
		return 1;
	}

	// 減衰付きの係数を ADI 分離の広角 (wideangle = 1) に使うと、分離誤差で導波モードまで
	// 減衰する。近軸 (増分形) か分離しない広角 (wideangle = 2) だけを許す
	if ((BPM.evdamp > 0) && (BPM.wideangle == 1)) {
		printf("*** invalid evdamp data : 'evdamp' cannot be combined with 'wideangle = 1' (use 0 or 2)\n");
		return 1;
	}

	// setup geometry lines (plot)
	if (NGeometry) {
		setup_geomline3d();
	}

	// free
	free(xr);
	free(yr);
	free(zr);
	free(dxr);
	free(dyr);
	free(dzr);
	if (NFeed) {
		free(xfeed);
		free(yfeed);
		free(zfeed);
	}
	if (NPoint) {
		free(xpoint);
		free(ypoint);
		free(zpoint);
	}

	return 0;
}
