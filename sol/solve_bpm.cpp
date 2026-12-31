#include "obpm.h"
#include "user_define_complex.h"
#include "obpm_prototype.h"
#include "ev.h"

#include "hdf5.h"
#define FILE_NAME "time_series_data.h5"

// 光活性化関数曲線 (powersweep 指定時に出力)
#define FN_activation "activation_curve.csv"
// 波長スペクトル (wlsweep 指定時に出力)
#define FN_spectrum   "spectrum.csv"

#include "bpm/bpm_prototype.h"
#include "bpm/wabpm.h"
#include "bpm/yee.h"

#include <complex>
#include <cmath>
#include <vector>



// ============================================================
// HDF5 の自己記述用ヘルパ (GUI・汎用ビューア向け)
//   BPM は定常解法で時間軸を持たない。行進 (marching) 軸は z であり、
//   FDTD の時間軸に相当するのは z である。この対応を読み手が推測せずに
//   済むよう、軸名・単位・座標データセットの所在を属性として書き出す。
//   参考 : 上流の BPM-Matlab も P.z / P.xzSlice / P.modeOverlaps のように
//          z を独立変数として保持する (時間軸には見せない)。
// ============================================================
static void h5AttrStr(hid_t obj, const char *name, const char *value)
{
    hid_t t = H5Tcopy(H5T_C_S1);
    H5Tset_size(t, strlen(value) + 1);
    H5Tset_strpad(t, H5T_STR_NULLTERM);
    hid_t s = H5Screate(H5S_SCALAR);
    hid_t a = H5Acreate(obj, name, t, s, H5P_DEFAULT, H5P_DEFAULT);
    H5Awrite(a, t, value);
    H5Aclose(a);
    H5Sclose(s);
    H5Tclose(t);
}

static void h5AttrLong(hid_t obj, const char *name, long value)
{
    hid_t s = H5Screate(H5S_SCALAR);
    hid_t a = H5Acreate(obj, name, H5T_NATIVE_LONG, s, H5P_DEFAULT, H5P_DEFAULT);
    H5Awrite(a, H5T_NATIVE_LONG, &value);
    H5Aclose(a);
    H5Sclose(s);
}

// データセットへ「何を・どの軸で・どの単位で」を付ける。
//   dims        : 軸名をカンマ区切りで並べたもの (先頭が最も外側の軸)
//   coordinates : 各軸の座標データセットのパス (空白区切り、dims と同順)
static void h5Annotate(hid_t obj, const char *long_name, const char *units,
                       const char *dims, const char *coordinates)
{
    h5AttrStr(obj, "long_name", long_name);
    h5AttrStr(obj, "units", units);
    if (dims)        h5AttrStr(obj, "dims", dims);
    if (coordinates) h5AttrStr(obj, "coordinates", coordinates);
}

// z 断面の統計量 (GUI 表示用の /trace) を計算する。
// getI(ix, iy) は |E|^2 を返す呼び出し可能オブジェクト。
//   power  : 断面の総パワー (面積要素 dA を掛ける。物理スケーリング時は [W])
//   peak   : |E|^2 の最大値
//   cx, cy : 強度重心 [m]
//   wx, wy : 強度の 2 次モーメント幅 2*sigma [m]
// 各モードとの重なり (スカラーではパワー占有率) eta_m = |<phi_m, E>|^2 / (||phi_m||^2 * ||E||^2) を求める。
// getE(i) は格子点 i の複素電界を返す呼び出し可能オブジェクト。
// 結果は out[m*stride] に格納する (m = モード番号)。
template <typename F>
static void computeOverlap(int nModes, long N, const std::complex<double> *modes,
                           F getE, double *out, long stride,
                           const std::complex<double> *left, double dA, double *mp)
{
    double pe = 0;
    for (long i = 0; i < N; i++) pe += std::norm(getE(i));
    for (int m = 0; m < nModes; m++) {
        const std::complex<double> *phi = &modes[(size_t)m * N];
        std::complex<double> ip = 0;
        double pm = 0;
        for (long i = 0; i < N; i++) {
            ip += std::conj(phi[i]) * getE(i);
            pm += std::norm(phi[i]);
        }
        out[(size_t)m * stride] = ((pe > 0) && (pm > 0)) ? (std::norm(ip) / (pm * pe)) : 0.0;
        // モード m が運ぶ電力 (|E|^2 の面積分)。直交しないモード (スカラー以外) では左固有ベクトルで振幅を求める
        if (left != NULL) {
            const std::complex<double> *L = &left[(size_t)m * N];
            ip = 0;
            for (long i = 0; i < N; i++) ip += L[i] * getE(i);
            mp[(size_t)m * stride] = std::norm(ip) * pm * dA;
        }
        else {
            mp[(size_t)m * stride] = (pm > 0) ? (std::norm(ip) / pm * dA) : 0.0;
        }
    }
}

template <typename F>
static void computeTrace(int Nx, int Ny, const double *xc, const double *yc,
                         double dA, F getI,
                         double *power, double *peak,
                         double *cx, double *cy, double *wx, double *wy)
{
    double s = 0, sx = 0, sy = 0, sxx = 0, syy = 0, pk = 0;
    for (int iy = 0; iy < Ny; iy++) {
        for (int ix = 0; ix < Nx; ix++) {
            const double iv = getI(ix, iy);   // I は虚数単位マクロのため別名にする
            s   += iv;
            sx  += xc[ix] * iv;
            sy  += yc[iy] * iv;
            sxx += xc[ix] * xc[ix] * iv;
            syy += yc[iy] * yc[iy] * iv;
            if (iv > pk) pk = iv;
        }
    }
    *power = s * dA;
    *peak  = pk;
    if (s > 0) {
        // 対称境界では鏡像を含めたビーム全体の値にする (重心は鏡像面の上)
        const double mx = BPM.symx ? Xn[0] : (sx / s), my = BPM.symy ? Yn[0] : (sy / s);
        const double vx = (sxx / s) - (mx * mx);
        const double vy = (syy / s) - (my * my);
        *cx = mx;
        *cy = my;
        *wx = 2 * sqrt(vx > 0 ? vx : 0);
        *wy = 2 * sqrt(vy > 0 ? vy : 0);
    }
    else {
        *cx = *cy = *wx = *wy = 0;
    }
}

// ============================================================
// BPM 用のセル中心材料 ID
//   FDTD の iEx 等の材料 ID は Yee 千鳥格子でサンプリングされる
//   (Ex は (Xc, Yn, Zn) : y と z が節点)。これを BPM の屈折率分布に流用すると、
//   界の座標 (Xc, Yc) に対して材料分布だけが y に半セルずれる
//   (円形コアが上下非対称になる : 実測で非対称セル 48、コア重心 +dy/2)。
//   setupId() と同じ描画順 (後の geometry が上書き)・同じ既定値 (id 0)・
//   同じ eps を使い、セル中心 (Xc, Yc, Zc) に対して直接ラスタライズする。
// ============================================================
static id_t bpmIdPoint(double x, double y, double z)
{
    const double geps = EPS * sqrt(
        ((Xn[Nx] - Xn[0]) * (Xn[Nx] - Xn[0])) +
        ((Yn[Ny] - Yn[0]) * (Yn[Ny] - Yn[0])) +
        ((Zn[Nz] - Zn[0]) * (Zn[Nz] - Zn[0])));
    id_t id = 0;
    for (int64_t n = 0; n < NGeometry; n++) {
        if (ingeometry(x, y, z, Geometry[n].shape, Geometry[n].g, geps)) {
            id = Geometry[n].m;
        }
    }
    return id;
}

// スライス iz のセル中心材料 ID を ids[ix + Nx*iy] へ格納する
static void bpmIdSlice(id_t *ids, int64_t iz)
{
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int iy = 0; iy < Ny; iy++) {
        for (int ix = 0; ix < Nx; ix++) {
            ids[ix + ((long)iy * Nx)] = bpmIdPoint(Xc[ix], Yc[iy], Zc[iz]);
        }
    }
}

// ============================================================
// 屈折率分布の直接入力 (ripfile = <path>)
//   geometry プリミティブの代わりに、任意の屈折率分布を与える。
//   上流 BPM-Matlab の「RIP を行列で与える」使い方に対応するもの。
//   - .csv        : 2D (Ny 行 x Nx 列, 実数 n)。全スライス共通 (z 不変)
//   - .h5 / .hdf5 : データセット /rip/n。2D (Ny x Nx) または 3D (Nz x Ny x Nx)
//   格納は行優先 (行 iy = 0 が y 最小)。寸法はメッシュと一致すること。
//   ripfile は屈折率のみを置き換える。TPA の β は従来どおり geometry の
//   材料 ID から決まる (両者は併用できる)。
// ============================================================
static float *ripN  = NULL;   // 実数 n。2D: Nx*Ny、3D: Nx*Ny*Nz (行優先)
static int    ripNz = 0;      // 0 = 未使用, 1 = 2D (z 不変), >1 = 3D のスライス数

// 入力 .ofd のディレクトリ基準でも解決して開く
static FILE *ripOpen(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if ((fp == NULL) && (path[0] != '/') && (InputPath[0] != '\0')) {
        char buf[PATHSIZE + sizeof(BPM.ripfile)];
        strcpy(buf, InputPath);
        char *sl = strrchr(buf, '/');
        char *bs = strrchr(buf, '\\');
        char *cut = (bs > sl) ? bs : sl;
        if (cut != NULL) {
            cut[1] = '\0';
            strcat(buf, path);
            fp = fopen(buf, "rb");
        }
    }
    return fp;
}

// BPM.ripfile を読み込む (未指定なら何もしない)。失敗時はメッセージを出して終了
static void ripLoad(void)
{
    if (BPM.ripfile[0] == '\0') return;
    const char *path = BPM.ripfile;
    const char *ext = strrchr(path, '.');
    const long NN2 = (long)Nx * Ny;

    if ((ext != NULL) && ((strcmp(ext, ".h5") == 0) || (strcmp(ext, ".hdf5") == 0))) {
        // HDF5 : /rip/n (2D Ny x Nx または 3D Nz x Ny x Nx)
        hid_t file = H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT);
        if ((file < 0) && (path[0] != '/') && (InputPath[0] != '\0')) {
            char buf[PATHSIZE + sizeof(BPM.ripfile)];
            strcpy(buf, InputPath);
            char *sl = strrchr(buf, '/');
            char *bs = strrchr(buf, '\\');
            char *cut = (bs > sl) ? bs : sl;
            if (cut != NULL) {
                cut[1] = '\0';
                strcat(buf, path);
                file = H5Fopen(buf, H5F_ACC_RDONLY, H5P_DEFAULT);
            }
        }
        if (file < 0) {
            fprintf(stderr, "*** ripfile : cannot open \"%s\"\n", path);
            exit(1);
        }
        hid_t dset = H5Dopen(file, "/rip/n", H5P_DEFAULT);
        if (dset < 0) {
            fprintf(stderr, "*** ripfile : dataset /rip/n not found in \"%s\"\n", path);
            exit(1);
        }
        hid_t space = H5Dget_space(dset);
        const int nd = H5Sget_simple_extent_ndims(space);
        hsize_t dims[3] = {0, 0, 0};
        if ((nd == 2) || (nd == 3)) H5Sget_simple_extent_dims(space, dims, NULL);
        if (nd == 2) {
            if (((int)dims[0] != Ny) || ((int)dims[1] != Nx)) {
                fprintf(stderr, "*** ripfile : /rip/n is %dx%d, expected Ny x Nx = %dx%d\n",
                        (int)dims[0], (int)dims[1], Ny, Nx);
                exit(1);
            }
            ripNz = 1;
        }
        else if (nd == 3) {
            if (((int)dims[0] != Nz) || ((int)dims[1] != Ny) || ((int)dims[2] != Nx)) {
                fprintf(stderr, "*** ripfile : /rip/n is %dx%dx%d, expected Nz x Ny x Nx = %dx%dx%d\n",
                        (int)dims[0], (int)dims[1], (int)dims[2], Nz, Ny, Nx);
                exit(1);
            }
            ripNz = Nz;
        }
        else {
            fprintf(stderr, "*** ripfile : /rip/n must be 2D or 3D (got %dD)\n", nd);
            exit(1);
        }
        ripN = (float *)malloc((size_t)NN2 * ripNz * sizeof(float));
        if (H5Dread(dset, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, ripN) < 0) {
            fprintf(stderr, "*** ripfile : read error \"%s\"\n", path);
            exit(1);
        }
        H5Sclose(space);
        H5Dclose(dset);
        H5Fclose(file);
    }
    else {
        // CSV : Ny 行 x Nx 列 (区切りはカンマ / 空白 / タブ)。要素数の厳密一致を要求
        FILE *fp = ripOpen(path);
        if (fp == NULL) {
            fprintf(stderr, "*** ripfile : cannot open \"%s\"\n", path);
            exit(1);
        }
        ripN = (float *)malloc((size_t)NN2 * sizeof(float));
        long cnt = 0, row = 0;
        // 1 行に Nx 個の値が並ぶ。途中で分割すると値が 2 つに割れるので、セル数に応じて確保する
        const int nline = 65536 + (64 * Nx);
        char *line = (char *)malloc((size_t)nline);
        while (fgets(line, nline, fp) != NULL) {
            if (line[0] == '#') continue;
            char *q = line;
            char *qe;
            long col = 0;
            for (;;) {
                while ((*q == ',') || (*q == ' ') || (*q == '\t')) q++;
                const double v = strtod(q, &qe);
                if (qe == q) break;
                if (cnt >= NN2) {
                    fprintf(stderr, "*** ripfile : too many values in \"%s\" (expected %ld = Nx x Ny)\n",
                            path, NN2);
                    exit(1);
                }
                ripN[cnt++] = (float)v;
                col++;
                q = qe;
            }
            if (col == 0) continue;   // 空行
            row++;
            // 総数だけを見ると、Nx と Ny を取り違えた (転置した) ファイルを崩れたまま読んでしまう
            if (col != Nx) {
                fprintf(stderr, "*** ripfile : row %ld of \"%s\" has %ld values, expected Ny rows x Nx columns = %d x %d\n",
                        row, path, col, Ny, Nx);
                exit(1);
            }
        }
        free(line);
        fclose(fp);
        if (cnt != NN2) {
            fprintf(stderr, "*** ripfile : %ld values in \"%s\", expected %ld (Nx x Ny = %d x %d)\n",
                    cnt, path, NN2, Nx, Ny);
            exit(1);
        }
        ripNz = 1;
    }
    // 屈折率として使えない値 (0 以下・NaN・無限大) は、伝搬結果が NaN になる前に止める
    for (size_t i = 0; i < (size_t)NN2 * ripNz; i++) {
        if (!(ripN[i] > 0) || !(ripN[i] < 1e3f)) {
            fprintf(stderr, "*** ripfile : invalid refractive index %g at element %zu in \"%s\"\n", ripN[i], i, path);
            exit(1);
        }
    }
}

// セル中心の複素屈折率 : ripfile があればそれを、無ければ材料 ID から返す
// (n_mat は損失を +imag で保持する規約。rip は実数 n のみ = 無損失)
static floatcomplex bpmNPoint(const floatcomplex *n_mat, int ix, int iy, int64_t iz)
{
    if (ripN != NULL) {
        const size_t off = (ripNz > 1) ? ((size_t)iz * Nx * Ny) : 0;
        floatcomplex v = {ripN[off + ix + ((size_t)iy * Nx)], 0.0f};
        return v;
    }
    return n_mat[bpmIdPoint(Xc[ix], Yc[iy], Zc[iz])];
}

// 領域の端のセルの |E| x 辺のセル数 / |E| の最大値 (4 辺の最大)。端の外側を E = 0 とみたときの傾き x 領域幅
static double bpmEdgeSlope(const floatcomplex *E, const floatcomplex *Ey)
{
    double emax = 0, edge = 0;
    for (int iy = 0; iy < Ny; iy++) {
        for (int ix = 0; ix < Nx; ix++) {
            const floatcomplex v = E[(long)Nx * iy + ix];
            const double b = (Ey == NULL) ? 0 : hypot(CREALF(Ey[(long)Nx * iy + ix]), CIMAGF(Ey[(long)Nx * iy + ix]));
            const double a = hypot(hypot(CREALF(v), CIMAGF(v)), b);
            emax = MAX(emax, a);
            if ((Nx > 1) && (((ix == 0) && !BPM.symx) || (ix == Nx - 1))) edge = MAX(edge, a * Nx);
            if ((Ny > 1) && (((iy == 0) && !BPM.symy) || (iy == Ny - 1))) edge = MAX(edge, a * Ny);
        }
    }
    return (emax > 0) ? (edge / emax) : 0;
}

// 数値的な電力の増加の検出。利得の無い構造では、スカラーの |E|^2 の和は増えない。半ベクトル・完全ベクトルでは
// 保存量が |E|^2 の和ではないので、無損失でも構造の比誘電率の比 (最大 / 最小) 程度までは増減する。
// それを超える増加は偽の成長モードか発散なので、伝搬の後に警告する
static struct {
    double excess;      // 電力 / (入射電力 x 許容する比) の最大値
    double ratio;       // そのときの 電力 / 入射電力
    double lo, hi;      // これまでのスライスの |比誘電率| の範囲
} bpmGrow;

static void bpmGrowReset(void)
{
    bpmGrow.excess = bpmGrow.ratio = bpmGrow.lo = bpmGrow.hi = 0;
}

// 使っている材料に利得 (n_mat の虚部が負。分散性材料の係数で作れる) があるか
static int bpmHasGain(const floatcomplex *n_mat)
{
    for (int64_t n = 0; (n < NGeometry) && (ripN == NULL); n++) {
        if ((Geometry[n].m != PEC) && (CIMAGF(n_mat[Geometry[n].m]) < 0)) return 1;
    }
    return 0;
}

// n : 現在のスライスの屈折率 (スカラーでは NULL。ただし wideangle = 1 はスカラーでも屈折率差が大きいと
// 電力を保存せず、専用の警告があるので、比誘電率の比まで許容する)
static void bpmGrowCheck(double power, double pin, const floatcomplex *n)
{
    double allow = 1.05;
    if (n != NULL) {
        for (long i = 0; i < (long)Nx * Ny; i++) {
            const double e = ((double)CREALF(n[i]) * CREALF(n[i])) + ((double)CIMAGF(n[i]) * CIMAGF(n[i]));
            if ((bpmGrow.hi == 0) || (e < bpmGrow.lo)) bpmGrow.lo = e;
            if (e > bpmGrow.hi) bpmGrow.hi = e;
        }
        allow = (bpmGrow.lo > 0) ? (1.5 * bpmGrow.hi / bpmGrow.lo) : HUGE_VAL;
    }
    const double r = (pin > 0) ? (power / pin) : 0;
    if (r / allow > bpmGrow.excess) {
        bpmGrow.excess = r / allow;
        bpmGrow.ratio = r;
    }
}

// 境界のセルの平均化 (smooth = <n>) : セルを n x n 点に分け、比誘電率を面積で平均する。
// 曲面や斜めの境界の階段の影響と、境界が格子線に載っていないときの構造の大きさの誤差を減らす。
// 金属 (比誘電率の実部が 0 以下) や PEC を含むセルは、平均すると 0 に近い値になり共鳴するので中心の値のままにする
// tpa_mat を渡すと、同じセルの TPA 係数の面積平均を beta へ返す (NULL なら求めない)
static floatcomplex bpmNSmooth(const floatcomplex *n_mat, const double *tpa_mat, int ix, int iy, int64_t iz, double *beta)
{
    const int ns = BPM.smooth;
    const id_t c = bpmIdPoint(Xc[ix], Yc[iy], Zc[iz]);
    const double dx = Xn[ix + 1] - Xn[ix];
    const double dy = Yn[iy + 1] - Yn[iy];
    double er = 0, ei = 0, b = 0;
    int same = 1;
    if (tpa_mat != NULL) *beta = tpa_mat[c];
    for (int j = 0; j < ns; j++) {
        for (int i = 0; i < ns; i++) {
            const id_t id = bpmIdPoint(Xn[ix] + ((i + 0.5) * dx / ns), Yn[iy] + ((j + 0.5) * dy / ns), Zc[iz]);
            const double nr = CREALF(n_mat[id]);
            const double ni = CIMAGF(n_mat[id]);
            const double e = (nr * nr) - (ni * ni);
            if ((id == PEC) || !(e > 0)) return n_mat[c];
            if (id != c) same = 0;
            if (tpa_mat != NULL) b += tpa_mat[id];
            er += e;
            ei += 2 * nr * ni;
        }
    }
    if (same) return n_mat[c];
    if (tpa_mat != NULL) *beta = b / ((double)ns * ns);
    er /= (double)ns * ns;
    ei /= (double)ns * ns;
    // n = sqrt(er + i ei) (n_mat と同じく損失は +imag)
    const double nr = sqrt((hypot(er, ei) + er) / 2);
    floatcomplex v = {(float)nr, (float)(ei / (2 * nr))};
    return v;
}

// スライス iz の断面が z に依らない形状だけでできているか。そうなら、どの形状が現れるかを key に書く
// (同じ key のスライスは断面が同じなので、平均化をやり直さない)
static int bpmSliceKey(std::vector<char> &key, int64_t iz)
{
    const double z = Zc[iz];
    const double geps2 = EPS * EPS * (((Xn[Nx] - Xn[0]) * (Xn[Nx] - Xn[0])) + ((Yn[Ny] - Yn[0]) * (Yn[Ny] - Yn[0]))
                                     + ((Zn[Nz] - Zn[0]) * (Zn[Nz] - Zn[0])));   // bpmIdPoint と同じ許容幅
    key.assign((size_t)NGeometry, 0);
    for (int64_t n = 0; n < NGeometry; n++) {
        const double *g = Geometry[n].g;
        const int shape = Geometry[n].shape;
        if      ((shape == 1) || (shape == 13)) key[n] = ((z - g[4]) * (z - g[5]) <= geps2);
        else if (shape == 33)                   key[n] = ((z - g[0]) * (z - g[1]) <= geps2);
        else return 0;
    }
    return 1;
}

// スライス iz のセル中心複素屈折率を dst[ix + Nx*iy] へ格納する
static void bpmNSlice(floatcomplex *dst, const floatcomplex *n_mat, int64_t iz)
{
    if (ripN != NULL) {
        const size_t off = (ripNz > 1) ? ((size_t)iz * Nx * Ny) : 0;
        for (long i = 0; i < (long)Nx * Ny; i++) {
            floatcomplex v = {ripN[off + i], 0.0f};
            dst[i] = v;
        }
        return;
    }
    if (BPM.smooth > 1) {
        static std::vector<char> last;                // 前回の断面 (key) とその時の屈折率・結果
        static std::vector<floatcomplex> lastMat, lastN;
        std::vector<char> key;
        const size_t nn = (size_t)Nx * Ny;
        const int fixed = bpmSliceKey(key, iz);
        if (fixed && (lastN.size() == nn) && (key == last)
         && !memcmp(&lastMat[0], n_mat, NMaterial * sizeof(floatcomplex))) {
            memcpy(dst, &lastN[0], nn * sizeof(floatcomplex));
            return;
        }
#ifdef _OPENMP
#pragma omp parallel for
#endif
        for (int iy = 0; iy < Ny; iy++) {
            for (int ix = 0; ix < Nx; ix++) {
                dst[ix + ((long)iy * Nx)] = bpmNSmooth(n_mat, NULL, ix, iy, iz, NULL);
            }
        }
        if (fixed) {
            last = key;
            lastMat.assign(n_mat, n_mat + NMaterial);
            lastN.assign(dst, dst + nn);
        }
        return;
    }
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int iy = 0; iy < Ny; iy++) {
        for (int ix = 0; ix < Nx; ix++) {
            dst[ix + ((long)iy * Nx)] = n_mat[bpmIdPoint(Xc[ix], Yc[iy], Zc[iz])];
        }
    }
}

// ============================================================
// PML (複素座標伸長) の係数構築
//
// 横方向の微分を ∂/∂x -> (1/s(x)) ∂/∂x に置き換える (s は複素数)。
// 位相規約が exp(-i k z) のため s(x) = 1 - i*sigma(x) とすると、
// 外向きの横方向波 (横方向波数 kx) は PML 層内で
//   |E| ~ exp(-|kx| * ∫sigma dx)
// で減衰する。層の外側端で全反射しても往復で 2 倍減衰するので、
// 領域内へ戻る反射波は exp(-2|kx|∫sigma dx) に抑えられる。
//
// sigma(d) = smax * (d/W)^m  (m = 3, d = PML 内での深さ, W = 層厚)
// smax は「かすめ入射 (kx = k0*n0) での往復振幅反射率が R0」から決める:
//   R0 = exp(-2*k0*n0*smax*W/(m+1))  ->  smax = -(m+1)*ln(R0)/(2*k0*n0*W)
// 入射角 theta (kx = k0*n0*sin theta) では往復反射率が R0^sin(theta) になる。
//
// 離散化は面 (節点) と中心の両方で s を評価する:
//   gm[i] = 1/(s(cent[i]) * s(node[i]))    (i-1 側の面)
//   gp[i] = 1/(s(cent[i]) * s(node[i+1]))  (i+1 側の面)
// これを横方向ラプラシアンの各面の項に掛ける。
// 対称境界 (symLow) 側は物理境界ではない (鏡像面) ので PML を置かない。
// ============================================================
static double bpmPmlSigma(double u, double lo, double hi, double Wpml, double smax, int symLow)
{
    const double m = 3.0;
    double d = 0;
    if (!symLow && (u < lo)) d = lo - u;
    else if (u > hi)         d = u - hi;
    if (d <= 0) return 0;
    if (d > Wpml) d = Wpml;
    return smax * pow(d / Wpml, m);
}

static void bpmPmlAxis(const double *node, const double *cent, int N,
                       double Wpml, double smax, int symLow,
                       std::complex<double> *gm, std::complex<double> *gp)
{
    const double lo = node[0] + Wpml;
    const double hi = node[N] - Wpml;
    for (int i = 0; i < N; i++) {
        const std::complex<double> sc(1.0, -bpmPmlSigma(cent[i],     lo, hi, Wpml, smax, symLow));
        const std::complex<double> sm(1.0, -bpmPmlSigma(node[i],     lo, hi, Wpml, smax, symLow));
        const std::complex<double> sp(1.0, -bpmPmlSigma(node[i + 1], lo, hi, Wpml, smax, symLow));
        gm[i] = 1.0 / (sc * sm);
        gp[i] = 1.0 / (sc * sp);
    }
}

// ============================================================
// テーパ / ツイストの座標変換
//   z ステップでの格子点 (ix, iy) が参照する、入力断面上のセル (i0, j0) と双一次補間の
//   重み (tx, ty) を求める (相似縮小 + 回転)。近軸カーネル (bpm/FDBPMpropagator) と同じ変換で、
//   原点は領域中心、対称境界がある軸では鏡像面 (セル 0 の外側の面) とする。
// ============================================================
typedef struct {
    double scale, c, s;     // 縮小率の逆数, 回転角の cos / sin
    double x0, y0;          // 座標原点のセル番号
} bpm_xform_t;

// 構造の中心のセル番号。伝搬マップの断面と、既定の参照屈折率に使う。
// 対称境界がある軸では鏡像面に接するセル 0 で、全領域のセル n / 2 と同じ位置になる
static int bpmCenter(long n, int sym)
{
    return sym ? 0 : (int)(n / 2);
}

static double bpmOrigin(int n, int sym)
{
    return sym ? -0.5 : ((n - 1) / 2.0);
}

static bpm_xform_t bpmXform(const struct parameters *P, long izr)
{
    bpm_xform_t X;
    X.scale = 1.0 / (1.0 - (double)P->taperPerStep * izr);
    X.c = cos(-(double)P->twistPerStep * izr);
    X.s = sin(-(double)P->twistPerStep * izr);
    X.x0 = bpmOrigin((int)P->Nx, BPM.symx);
    X.y0 = bpmOrigin((int)P->Ny, BPM.symy);
    return X;
}

static void bpmXformSource(const bpm_xform_t *X, const struct parameters *P, int ix, int iy,
                           int *i0, int *j0, int *di, long *dj, double *tx, double *ty)
{
    const double x = P->dx * (ix - X->x0);
    const double y = P->dy * (iy - X->y0);
    const double xs = X->scale * ((X->c * x) - (X->s * y));
    const double ys = X->scale * ((X->s * x) + (X->c * y));
    double fx = (xs / P->dx) + X->x0;
    double fy = (ys / P->dy) + X->y0;
    fx = MIN(MAX(0.0, fx), (P->Nx - 1) * (1.0 - 1e-7));
    fy = MIN(MAX(0.0, fy), (P->Ny - 1) * (1.0 - 1e-7));
    *i0 = (int)floor(fx);
    *j0 = (int)floor(fy);
    // 隣の列・行までの添字の差 (1 セルしかない軸では 0 : 配列の外を読まない)
    *di = (*i0 + 1 < P->Nx) ? 1 : 0;
    *dj = (*j0 + 1 < P->Ny) ? P->Nx : 0;
    *tx = fx - *i0;
    *ty = fy - *j0;
}

// スライス iz のセルごとの TPA 係数 β [m/W] を dst[ix + Nx*iy] へ格納する (ids は作業配列)。
// smooth では屈折率と同じセルを同じ規則で平均する (金属を含むセルは中心の材料)
static void bpmBetaCells(double *dst, id_t *ids, const floatcomplex *n_mat, const double *tpa_mat, int64_t iz)
{
    const long nn = (long)Nx * Ny;
    if ((BPM.smooth <= 1) || (ripN != NULL)) {
        bpmIdSlice(ids, iz);
        for (long i = 0; i < nn; i++) dst[i] = tpa_mat[ids[i]];
        return;
    }
    static std::vector<char> last;                // 前回の断面 (bpmNSlice と同じ。n_mat は金属の判定に影響する)
    static std::vector<floatcomplex> lastMat;
    static std::vector<double> lastB;             // tpa_mat は計算の途中で変わらない
    std::vector<char> key;
    const int fixed = bpmSliceKey(key, iz);
    if (fixed && (lastB.size() == (size_t)nn) && (key == last)
     && !memcmp(&lastMat[0], n_mat, NMaterial * sizeof(floatcomplex))) {
        memcpy(dst, &lastB[0], (size_t)nn * sizeof(double));
        return;
    }
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int iy = 0; iy < Ny; iy++) {
        for (int ix = 0; ix < Nx; ix++) {
            bpmNSmooth(n_mat, tpa_mat, ix, iy, iz, &dst[ix + ((long)iy * Nx)]);
        }
    }
    if (fixed) {
        last = key;
        lastMat.assign(n_mat, n_mat + NMaterial);
        lastB.assign(dst, dst + nn);
    }
}

// スライス iz の β を beta へ格納する (cell, ids は作業配列)。
// テーパ / ツイストでは屈折率と同じ座標変換で入力断面を参照する
static void bpmBetaSlice(double *beta, double *cell, id_t *ids, const floatcomplex *n_mat, const double *tpa_mat,
                         const struct parameters *P, int64_t iz)
{
    const int xform = (P->taperPerStep != 0.0f) || (P->twistPerStep != 0.0f);
    bpmBetaCells(cell, ids, n_mat, tpa_mat, xform ? P->iz_start : iz);
    const bpm_xform_t X = bpmXform(P, (long)(iz - P->iz_start));
    for (int iy = 0; iy < Ny; iy++) {
        for (int ix = 0; ix < Nx; ix++) {
            const long index = ((long)Nx * iy) + ix;
            if (!xform) {
                beta[index] = (double)cell[index];
                continue;
            }
            int i0, j0, di;
            long dj;
            double tx, ty;
            bpmXformSource(&X, P, ix, iy, &i0, &j0, &di, &dj, &tx, &ty);
            const double *q = &cell[i0 + ((long)j0 * Nx)];
            beta[index] = (double)(((1 - ty) * (((1 - tx) * q[0])  + (tx * q[di])))
                                 + (ty * (((1 - tx) * q[dj]) + (tx * q[dj + di]))));
        }
    }
}

void solve_bpm(int io, double *tdft, FILE *fp) {
    // HDF5ファイルの作成
    // 関数から?(fp の入替え?)
    hid_t file_id;
    // local
    hid_t dataset_id, dataspace_id;
    herr_t status;

    char str[2048];   // ripfile (最大 1023 文字) を含む行も入る大きさ

    // セルの幅（空間ステップ）を計算 (Xn/Yn/Zn は節点座標で要素数は Nx+1/Ny+1/Nz+1)
    double Dx = (Xn[Nx] - Xn[0]) / Nx;
    double Dy = (Yn[Ny] - Yn[0]) / Ny;
    double Dz = (Zn[Nz] - Zn[0]) / Nz;
    sprintf(str, "cell step : %.6e %.6e %.6e", Dx, Dy, Dz);
    if (io) fprintf(fp, "%s\n", str);
    fprintf(stdout, "%s\n", str);

    // 不均一メッシュ : カーネルは等間隔格子を仮定するため、入力の読み込み時に等間隔へ
    // 置き直してある (sol/input2.c の setup_uniform_mesh)。セル幅が変わるので警告する
    {
        const char *axisname[] = {"x", "y", "z"};
        const int ncell[] = {Nx, Ny, Nz};
        const double dcell[] = {Dx, Dy, Dz};
        for (int a = 0; a < 3; a++) {
            if (MeshRange[a][1] > 0) {
                sprintf(str, "*** warning : %smesh is not uniform (min=%.6e, max=%.6e). BPM uses %d uniform cells of %.6e [m]%s.",
                        axisname[a], MeshRange[a][0], MeshRange[a][1], ncell[a], dcell[a],
                        (BPM.ripfile[0] != '\0') ? " (ripfile values are placed on the uniform cells)" : "");
                if (io) fprintf(fp, "%s\n", str);
                fprintf(stdout, "%s\n", str);
            }
        }
    }

    // 波長 : OpenFDTD の周波数データ (frequency2 優先) から決定する
    double lambda;
    if      (NFreq2 > 0) lambda = SPEED_OF_LIGHT / Freq2[0];
    else if (NFreq1 > 0) lambda = SPEED_OF_LIGHT / Freq1[0];
    else                 lambda = 1.55e-6;  // 周波数未指定時の既定値
    double k0 = (2 * PI) / lambda;

    // BPM で無効な入力キーワードの警告 (パースはされるが伝搬には反映されない)
    {
        struct { int cond; const char *name; } ignored[] = {
            {IPlanewave != 0,          "planewave"},
            {NPoint > 0,               "point (S パラメータ出力はゼロになる)"},
            {NLoad > 0,                "load"},
            {rFeed != 0,               "rfeed"},
            {iABC == 1,                "abc = 1 (PML; BPM は独自の端部吸収体を使用)"},
            {PBCx || PBCy || PBCz,     "pbc"},
            {(BPM.smooth > 1) && (BPM.ripfile[0] != '\0'), "smooth (ripfile には使えない)"},
            {BPM.yee && ((BPM.pol != 3) || (Nx < 2) || (Ny < 2)), "yee (polarization = full で、x と y が 2 セル以上のときだけ使う)"},
        };
        for (size_t n = 0; n < sizeof(ignored) / sizeof(ignored[0]); n++) {
            if (ignored[n].cond) {
                sprintf(str, "*** warning : keyword '%s' is ignored by the BPM solver.", ignored[n].name);
                if (io) fprintf(fp, "%s\n", str);
                fprintf(stdout, "%s\n", str);
            }
        }
        // 波長掃引 (wlsweep) 未指定時は先頭周波数のみ使用する
        if (!BPM.wlsweep && ((NFreq2 > 1) || ((NFreq2 == 0) && (NFreq1 > 1)))) {
            sprintf(str, "*** warning : multiple frequencies are not swept by the BPM solver (only the first is used).");
            if (io) fprintf(fp, "%s\n", str);
            fprintf(stdout, "%s\n", str);
        }
    }


    // 材料毎の複素屈折率テーブル : n = sqrt(epsr - i*sigma/(omega*eps0))
    // 損失を imag(n) > 0 として格納する (applyMultiplier の exp(d*imag(n)), d < 0 の規約)
    floatcomplex *n_mat = (floatcomplex *)malloc(NMaterial * sizeof(floatcomplex));

    // セル中心のスライスバッファ
    //   bpmNIn  : 入力断面 (iz_start) の複素屈折率。テーパ/ツイストの座標変換の参照元
    //   bpmNZ   : 現在のスライスの複素屈折率 (拡張パス・n_out などで使用)
    //   bpmIdZ  : 現在のスライスの材料 ID (TPA の β 参照用。ripfile とは独立)
    floatcomplex *bpmNIn = (floatcomplex *)malloc((size_t)Nx * Ny * sizeof(floatcomplex));
    floatcomplex *bpmNZ  = (floatcomplex *)malloc((size_t)Nx * Ny * sizeof(floatcomplex));
    id_t *bpmIdZ  = (id_t *)malloc((size_t)Nx * Ny * sizeof(id_t));

    // ripfile = <path> 指定時 : 屈折率分布を読み込む (寸法はメッシュと厳密一致)
    ripLoad();
    if (ripN != NULL) {
        sprintf(str, "ripfile : %s (%s)", BPM.ripfile,
                (ripNz > 1) ? "3D, z-varying" : "2D, z-invariant");
        if (io) fprintf(fp, "%s\n", str);
        fprintf(stdout, "%s\n", str);
    }
    else if (BPM.smooth > 1) {
        sprintf(str, "smooth = %d : permittivity averaged over %d x %d points per cell", BPM.smooth, BPM.smooth, BPM.smooth);
        if (io) fprintf(fp, "%s\n", str);
        fprintf(stdout, "%s\n", str);
    }
    {
        const double omega = 2 * PI * SPEED_OF_LIGHT / lambda;
        for (int64_t m = 0; m < NMaterial; m++) {
            double nr, ni;
            bpm_material_index(m, omega, &nr, &ni);   // 導電率・分散を含む (sol/setup.c)
            floatcomplex v = {(float)nr, (float)ni};
            n_mat[m] = v;
        }
    }

    // 材料毎の二光子吸収 (TPA) 係数テーブル [m/W]
    // 入力 (tpa = <material id> <beta[cm/GW]>) から単位変換して格納する
    //   1 cm/GW = 1e-2 m / 1e9 W = 1e-11 m/W (例 : 424 cm/GW = 4.24e-9 m/W)
    // 出典 : Honda, Shoji, Amemiya, Opt. Lett. 49, 5811 (2024)
    //        (メタマテリアル装荷 Si 導波路の TPA による光活性化関数)
    double *tpa_mat = (double *)malloc(NMaterial * sizeof(double));
    for (int64_t m = 0; m < NMaterial; m++) {
        tpa_mat[m] = 0;
    }
    for (int n = 0; n < NTpaB; n++) {
        tpa_mat[TpaB[n].m] = TpaB[n].beta * 1e-11;
    }
    const int haveTpa = (NTpaB > 0);
    std::vector<double> betaCellV(haveTpa ? ((size_t)Nx * Ny) : 0);   // 座標変換前の β (作業配列)
    double *betaCell = betaCellV.data();
    double *betaSlice = haveTpa ? (double *)malloc((size_t)Nx * Ny * sizeof(double)) : NULL;   // 現在のスライスの β

    // BPM パラメータ (BPM-MATLAB の FDBPM に対応)
    struct parameters P_var;
    struct parameters *P = &P_var;
    P->Nx = Nx;
    P->Ny = Ny;
    P->dx = (float)Dx; // x軸の区切りデータの1step幅
    P->dy = (float)Dy; // y軸の区切りデータの1step幅
    P->dz = (float)Dz; // z軸の区切りデータの1step幅
    P->iz_start = 0; // z軸の区切りデータ先頭(index)
    P->iz_end = Nz; // z軸の区切りデータ末尾(index)
    //enum symmetry : unsignate char
    //  enumeration
    //    NoSymmetry   (0)
    //    Symmetry     (1)
    //    AntiSymmetry (2)
    //  end
    //end
    // 対称境界 (symmetry = <x|y|xy> [sym|anti]) :
    // 鏡像面は指定軸のメッシュ始端。カーネルの命名は「対称面の軸」基準のため、
    // x 方向の鏡像 (x = xmin) は ySymmetry、y 方向の鏡像 (y = ymin) は xSymmetry。
    P->ySymmetry = (unsigned char)BPM.symx;   // x = xmin の鏡像面
    P->xSymmetry = (unsigned char)BPM.symy;   // y = ymin の鏡像面

    // 参照屈折率 : 入力 (refindex =) を優先し、
    // 未指定なら計算領域中心 (z=先頭スライス) の材料から取得する
    if (BPM.n0 > 0) {
        P->n_0 = (float)BPM.n0;
    }
    else {
        P->n_0 = CREALF(bpmNPoint(n_mat, bpmCenter(Nx, BPM.symx), bpmCenter(Ny, BPM.symy), 0));
    }

    bpm_check_reference(io ? fp : NULL, k0, P->n_0, (BPM.n0 > 0) ? 0 : CIMAGF(bpmNPoint(n_mat, bpmCenter(Nx, BPM.symx), bpmCenter(Ny, BPM.symy), 0)));
    bpm_check_scheme(io ? fp : NULL, k0, ripN, (size_t)Nx * Ny * ripNz);

    // 位相・損失係数 d = -dz*k0
    P->d = (float)(-P->dz * k0);

	// input refractive index(Array) : zスライス毎に材料 ID から更新する
    P->n_in = (floatcomplex *)malloc((P->Nx * P->Ny)*sizeof(floatcomplex));
    // 屈折率分布はスライス毎の 2D 配列として与える
    P->Nx_n = Nx;
    P->Ny_n = Ny;
    P->Nz_n = 1;
    P->dz_n = P->dz;
    // テーパ (taper = 出口/入口の横方向スケール比) とツイスト (twist = [deg/m]) :
    // 屈折率分布を座標変換 (相似縮小 + 回転) で z に沿って変化させる。
    //   カーネル規約 : スケール係数 = 1 - taperPerStep*iz、回転角 = twistPerStep*iz [rad]
    // 変換時の屈折率分布は**入力断面 (iz_start) の 2D 分布**を参照する
    // (geometry 自体の z 変化とは併用しない)。
    const long nzstep = P->iz_end - P->iz_start;
    if (BPM.taper <= 0) {
        sprintf(str, "*** warning : taper must be > 0 (given %g), ignored.", BPM.taper);
        if (io) fprintf(fp, "%s\n", str);
        fprintf(stdout, "%s\n", str);
        BPM.taper = 1;
    }
    P->taperPerStep = (nzstep > 0) ? (float)((1.0 - BPM.taper) / nzstep) : 0.0f;
    P->twistPerStep = (float)(BPM.twist * DTOR * P->dz);
    const int xform = (P->taperPerStep != 0.0f) || (P->twistPerStep != 0.0f);
    if (xform) {
        sprintf(str, "taper : ratio = %.4f (per step %.6e), twist : %.4f [deg/m] (total %.2f [deg])",
                BPM.taper, P->taperPerStep, BPM.twist, BPM.twist * (Zn[Nz] - Zn[0]));
        if (io) fprintf(fp, "%s\n", str);
        fprintf(stdout, "%s\n", str);
    }
    // 曲げ : 入力 (bend = RoC [dir] [rho_e]) があれば等価屈折率法で反映する
    if (BPM.RoC > 0) {
        P->rho_e = (float)BPM.rho_e;
        P->RoC = (float)BPM.RoC;
        P->sinBendDirection = (float)sin(BPM.bendDir * DTOR);
        P->cosBendDirection = (float)cos(BPM.bendDir * DTOR);
    }
    else {
        P->rho_e = 0.0;
        P->RoC = INFINITY;  // 直線導波路 (曲げ半径無限大)
        P->sinBendDirection = 0.0;
        P->cosBendDirection = 0.0;
    }

    // ADI 法の係数 ax = dz/(4i*dx^2*k0*n0), ay = dz/(4i*dy^2*k0*n0)
    // 1 セルしかない方向は一様とみなし、微分を 0 にする (bpm/wabpm と同じ)
    P->ax = -I * (float)((Nx > 1) ? (P->dz / (4 * P->dx * P->dx * k0 * P->n_0)) : 0.0);
    P->ay = -I * (float)((Ny > 1) ? (P->dz / (4 * P->dy * P->dy * k0 * P->n_0)) : 0.0);

    // 電界バッファ
	P->E1 = (floatcomplex *)malloc((P->Nx * P->Ny)*sizeof(floatcomplex));
	P->E2 = (floatcomplex *)malloc((P->Nx * P->Ny)*sizeof(floatcomplex));
    P->Efinal = (floatcomplex *)malloc((P->Nx * P->Ny)*sizeof(floatcomplex)); // Output E field(Array)
    P->n_out = (floatcomplex *)malloc((P->Nx * P->Ny)*sizeof(floatcomplex)); //Output refractive index(Array)
	P->multiplier = (float *)malloc((P->Nx * P->Ny)*sizeof(float));

    #ifdef _OPENMP
    const long numThreads = omp_get_max_threads();   // -n の値 (main が omp_set_num_threads で設定する)
    #else
    const long numThreads = 1;
    #endif
    P->b = (floatcomplex *)malloc(numThreads*MAX(P->Nx,P->Ny)*sizeof(floatcomplex));

    // PML (pml = <width> [<R0>]) : 指定時のみ係数配列を確保する。
    // 未指定なら全ポインタが NULL のままで、カーネルは従来の ax/ay を使う
    // (数値はビット一致)。係数は k0 に依存するため波長掃引では毎波長作り直す。
    const int usePml = (BPM.pmlw > 0);
    P->pmlxm = P->pmlxp = P->pmlym = P->pmlyp = NULL;
    P->pmlxw = P->pmlxr = P->pmlyw = P->pmlyr = NULL;
    std::complex<double> *pmlgxm = NULL, *pmlgxp = NULL, *pmlgym = NULL, *pmlgyp = NULL;
    if (usePml) {
        pmlgxm = new std::complex<double>[Nx];
        pmlgxp = new std::complex<double>[Nx];
        pmlgym = new std::complex<double>[Ny];
        pmlgyp = new std::complex<double>[Ny];
        P->pmlxm = (floatcomplex *)malloc((size_t)Nx * sizeof(floatcomplex));
        P->pmlxp = (floatcomplex *)malloc((size_t)Nx * sizeof(floatcomplex));
        P->pmlym = (floatcomplex *)malloc((size_t)Ny * sizeof(floatcomplex));
        P->pmlyp = (floatcomplex *)malloc((size_t)Ny * sizeof(floatcomplex));
        P->pmlxw = (double *)malloc((size_t)Nx * 2 * sizeof(double));
        P->pmlxr = (double *)malloc((size_t)Nx * 2 * sizeof(double));
        P->pmlyw = (double *)malloc((size_t)Ny * 2 * sizeof(double));
        P->pmlyr = (double *)malloc((size_t)Ny * 2 * sizeof(double));
    }

    // 解放時の二重 free 防止用 (swapEPointers でポインタが入れ替わるため)
    floatcomplex *E_in = P->E1;
    floatcomplex *E_buf = P->E2;

    // 伝搬の可視化用 : 中心行 (y = Ny/2) の強度 |E(x, z)|^2 を全ステップ記録する
    float *Ixz = (float *)malloc((size_t)P->Nx * (P->iz_end - P->iz_start) * sizeof(float));

    // 伝搬の可視化用 (追加) : 中心列 (x = Nx/2) の強度 |E(y, z)|^2 と、
    // z ごとのスカラー推移 (GUI でのグラフ表示用, /trace へ出力)
    const long ntr = P->iz_end - P->iz_start;
    float  *Iyz = (float *)malloc((size_t)P->Ny * ntr * sizeof(float));
    double *trZ      = (double *)malloc((size_t)ntr * sizeof(double));
    double *trPower  = (double *)malloc((size_t)ntr * sizeof(double));
    double *trPeak   = (double *)malloc((size_t)ntr * sizeof(double));
    double *trCx     = (double *)malloc((size_t)ntr * sizeof(double));
    double *trCy     = (double *)malloc((size_t)ntr * sizeof(double));
    double *trWx     = (double *)malloc((size_t)ntr * sizeof(double));
    double *trWy     = (double *)malloc((size_t)ntr * sizeof(double));
    // モード結合率 (modes 指定時のみ) : eta_m(z) = |<phi_m, E>|^2 / (||phi_m||^2 ||E||^2)
    // 各モードとの重なり (スカラーではパワー占有率で、Σ_m eta_m <= 1)
    // 格納は行優先 [m*ntr + t] (HDF5 では nModesFound x ntr の 2 次元配列)。
    // 収束モード数は波長で変わりうるので、確保は上限 (BPM.nmodes) で行う。
    double *trOverlap = (BPM.nmodes > 0)
        ? (double *)malloc((size_t)BPM.nmodes * ntr * sizeof(double)) : NULL;
    // 各モードが運ぶ電力 (trOverlap と同じ並び。単位は trPower と同じ)
    double *trModal = (trOverlap != NULL)
        ? (double *)malloc((size_t)BPM.nmodes * ntr * sizeof(double)) : NULL;

    // モード解析 (modes = <n>) の結果。波長掃引では最終波長の結果が HDF5 に出る
    // ため、ループの外で保持して各波長の先頭で作り直す。
    int nModesFound = 0;
    std::complex<double> *modeFields = NULL;
    std::complex<double> *modeLeft = NULL;     // 左固有ベクトル (スカラーは不要で NULL)
    double *modeNeff = NULL;
    const int ncomp = (BPM.pol == 3) ? 2 : 1;   // モード 1 本あたりの電界成分数 (Ex / Ex, Ey)

    // |E(x,y)|^2 スナップショット (frames = interval 指定時のみ, /field/frames へ出力)
    const int  frameInterval = BPM.frames;
    const long nframes = (frameInterval > 0)
        ? ((P->iz_end - P->iz_start - 1) / frameInterval + 1) : 0;
    float *Frames = (nframes > 0)
        ? (float *)malloc((size_t)nframes * P->Nx * P->Ny * sizeof(float)) : NULL;
    // 複素電界のスナップショット (frames = <interval> complex 指定時のみ。位相表示用)
    const int framesCplx = (nframes > 0) && BPM.framesComplex;
    float *FramesR = framesCplx ? (float *)malloc((size_t)nframes * P->Nx * P->Ny * sizeof(float)) : NULL;
    float *FramesI = framesCplx ? (float *)malloc((size_t)nframes * P->Nx * P->Ny * sizeof(float)) : NULL;
    if (nframes > 0) {
        sprintf(str, "frames : interval = %d steps, count = %ld%s", frameInterval, nframes,
                BPM.framesComplex ? " (complex field also recorded)" : "");
        if (io) fprintf(fp, "%s\n", str);
        fprintf(stdout, "%s\n", str);
    }

    // 掃引・物理スケーリングの設定 (波長に依らない)
    const int    sweep    = (PowerSweep.npoints > 0);
    const int    nsweep   = sweep ? PowerSweep.npoints : 1;
    const int    physcale = (sweep || haveTpa);   // 物理スケーリングの有無
    // 物理スケーリング (tpa / powersweep) 時は |E|^2 が強度 [W/m^2]、断面の積分が [W] になる
    const char *unitE = physcale ? "sqrt(W)/m" : "arb. unit";
    const char *unitI = physcale ? "W/m^2" : "arb. unit";
    const char *unitP = physcale ? "W" : "arb. unit";
    double        E0rawpow = 0;
    floatcomplex *E0 = NULL;                      // 初期界の保存 (掃引毎の再初期化用)
    // 完全ベクトル (polarization = full) の Ey 成分。Ex は従来どおり P->E1 / P->Efinal。
    // 未指定時は確保しない (NULL) ので従来の経路には一切影響しない
    const int fullvec = (BPM.pol == 3);
    // Yee 格子 (yee = 1) : 伝搬とモードの計算では Ex を x = Xn、Ey を y = Yn の面に置く (bpm/yee.h)。
    // 出力はセル中心の値に直す
    const int yee = fullvec && BPM.yee && (Nx > 1) && (Ny > 1);
    const double *XcEx = yee ? Xn : Xc;   // Ex の x 座標
    const double *YcEy = yee ? Yn : Yc;   // Ey の y 座標
    if (yee) {
        sprintf(str, "yee : Ex and Ey are staggered by half a cell (Yee grid)");
        if (io) fprintf(fp, "%s\n", str);
        fprintf(stdout, "%s\n", str);
    }
    // 完全ベクトルの対称境界 : 入力の sym / anti は入射偏波の成分 (0 度なら Ex, 90 度なら Ey) の
    // 対称性。演算子には Ex のパリティを渡す (Ey は逆のパリティになる, bpm/wabpm.cpp)
    const int hasSym = (BPM.symx || BPM.symy);
    const int semivec = (BPM.pol == 1) || (BPM.pol == 2);
    const int polY = fullvec && (fabs(sin(BPM.polAngle * DTOR)) > 0.5);
    const int symxE = polY ? wabpm_flip_sym(BPM.symx) : BPM.symx;
    const int symyE = polY ? wabpm_flip_sym(BPM.symy) : BPM.symy;
    floatcomplex *E1y = NULL, *E0y = NULL, *EfinalY = NULL;
    if (fullvec) {
        E1y     = (floatcomplex *)calloc((size_t)Nx * Ny, sizeof(floatcomplex));
        E0y     = (floatcomplex *)calloc((size_t)Nx * Ny, sizeof(floatcomplex));
        EfinalY = (floatcomplex *)calloc((size_t)Nx * Ny, sizeof(floatcomplex));
    }
    int fvLaunched = 0;     // 完全ベクトルの基本モードで励振したか (E1y を設定済み)
    double launchAngle = BPM.polAngle;   // 励振した界の偏波角 [度] (ログ用)
    int modeLaunched = 0;   // 導波モードで励振したか
    double *sweepPin = NULL, *sweepPout = NULL;
    double w0 = 0, xc0 = 0, yc0 = 0;              // ビーム諸元 (HDF5 メタデータ用)
    double mode_neff = 0;   // HDF5 /metadata/mode_neff (モード励振時のみ > 0)
    double pinRaw = 0;      // 伝搬開始時の生の |E|^2 和 (透過率算出用)
    bpmGrowReset();

    // ============================================================
    // 波長掃引ループ (wlsweep = 1 指定時のみ frequency2 の全点を計算する)
    // 各波長で複素屈折率・ADI 係数・励振界を組み直して伝搬する。
    // /field 出力 (Ixz/Efinal/frames) と HDF5 メタデータは最終波長の結果。
    // 波長ごとの透過率は spectrum.csv に出力する。
    // ============================================================
    const int nwl = (BPM.wlsweep && (NFreq2 > 0)) ? NFreq2
                  : ((BPM.wlsweep && (NFreq1 > 0)) ? NFreq1 : 1);
    double *wlLambda = (double *)malloc(nwl * sizeof(double));
    double *wlTrans  = (double *)malloc(nwl * sizeof(double));
    if (nwl > 1) {
        sprintf(str, "wlsweep : %d wavelengths", nwl);
        if (io) fprintf(fp, "%s\n", str);
        fprintf(stdout, "%s\n", str);
    }

    for (int iwl = 0; iwl < nwl; iwl++) {

    // --- この波長に依存する量を組み直す ---
    if (nwl > 1) {
        lambda = SPEED_OF_LIGHT / ((NFreq2 > 0) ? Freq2[iwl] : Freq1[iwl]);
        k0 = (2 * PI) / lambda;
        // 複素屈折率 (導電率による吸収は omega 依存)
        const double omega_w = 2 * PI * SPEED_OF_LIGHT / lambda;
        for (int64_t m = 0; m < NMaterial; m++) {
            double nr, ni;
            bpm_material_index(m, omega_w, &nr, &ni);
            floatcomplex vw = {(float)nr, (float)ni};
            n_mat[m] = vw;
        }
        if (BPM.n0 <= 0) {
            P->n_0 = CREALF(bpmNPoint(n_mat, bpmCenter(Nx, BPM.symx), bpmCenter(Ny, BPM.symy), 0));
        }
        P->d  = (float)(-P->dz * k0);
        P->ax = -I * (float)((Nx > 1) ? (P->dz / (4 * P->dx * P->dx * k0 * P->n_0)) : 0.0);
        P->ay = -I * (float)((Ny > 1) ? (P->dz / (4 * P->dy * P->dy * k0 * P->n_0)) : 0.0);
        sprintf(str, "wlsweep %d / %d : lambda = %.6e [m]", iwl + 1, nwl, lambda);
        if (io) fprintf(fp, "%s\n", str);
        fprintf(stdout, "%s\n", str);
    }
    wlLambda[iwl] = lambda;
    // 完全ベクトルのモードが求まらない波長では励振をスカラー経路へ戻すため、
    // 前の波長の状態 (E1y が設定済みという印) を持ち越さない
    fvLaunched = 0;
    launchAngle = BPM.polAngle;
    modeLaunched = 0;

    // --- PML 係数の構築 (この波長の k0 を使う) ---
    if (usePml) {
        const double m_grade = 3.0;
        const double Lx_dom = Xn[Nx] - Xn[0];
        const double Ly_dom = Yn[Ny] - Yn[0];
        if (((Nx > 1) && (2 * BPM.pmlw >= Lx_dom)) || ((Ny > 1) && (2 * BPM.pmlw >= Ly_dom))) {   // 1 セルの方向には PML を置かない
            sprintf(str, "*** warning : pml width %.3e [m] is too large for the domain"
                         " (%.3e x %.3e [m]).", BPM.pmlw, Lx_dom, Ly_dom);
            if (io) fprintf(fp, "%s\n", str);
            fprintf(stdout, "%s\n", str);
        }
        const double smax = -(m_grade + 1) * log(BPM.pmlR0)
                          / (2 * k0 * P->n_0 * BPM.pmlw);
        bpmPmlAxis(Xn, Xc, Nx, BPM.pmlw, smax, BPM.symx, pmlgxm, pmlgxp);
        bpmPmlAxis(Yn, Yc, Ny, BPM.pmlw, smax, BPM.symy, pmlgym, pmlgyp);
        for (int ix = 0; ix < Nx; ix++) {
            floatcomplex vm = {(float)pmlgxm[ix].real(), (float)pmlgxm[ix].imag()};
            floatcomplex vp = {(float)pmlgxp[ix].real(), (float)pmlgxp[ix].imag()};
            P->pmlxm[ix] = vm;
            P->pmlxp[ix] = vp;
        }
        for (int iy = 0; iy < Ny; iy++) {
            floatcomplex vm = {(float)pmlgym[iy].real(), (float)pmlgym[iy].imag()};
            floatcomplex vp = {(float)pmlgyp[iy].real(), (float)pmlgyp[iy].imag()};
            P->pmlym[iy] = vm;
            P->pmlyp[iy] = vp;
        }
        bpm_pml_pivots(P->ax, P->pmlxm, P->pmlxp, Nx, P->ySymmetry == 2, P->pmlxw, P->pmlxr);
        bpm_pml_pivots(P->ay, P->pmlym, P->pmlyp, Ny, P->xSymmetry == 2, P->pmlyw, P->pmlyr);
        if (iwl == 0) {
            const int ncx = (Nx > 1) ? (int)(BPM.pmlw / P->dx + 0.5) : 0;
            const int ncy = (Ny > 1) ? (int)(BPM.pmlw / P->dy + 0.5) : 0;
            sprintf(str, "pml : width = %.3e [m] (%d x %d cells), R0 = %.1e,"
                         " sigma_max = %.3f (legacy absorber disabled)",
                    BPM.pmlw, ncx, ncy, BPM.pmlR0, smax);
            if (io) fprintf(fp, "%s\n", str);
            fprintf(stdout, "%s\n", str);
        }
    }

    // 初期電界 (ガウシアンビーム) と端部吸収体 (multiplier) の設定
    // - ビームウェスト : 入力 (beam =) を優先し、未指定なら領域幅の 1/4
    // - ビーム中心    : 入力 (beam = w0 x0 y0) > 給電点 (feed) > 領域中心
    // - 振幅          : 給電点の電圧 (未指定なら 1)
    {
        const double Lx = Xn[Nx] - Xn[0];
        const double Ly = Yn[Ny] - Yn[0];
        // ビームウェスト (対称境界がある軸は全領域の幅で決める)
        w0 = (BPM.w0 > 0) ? BPM.w0 : 0.25 * MIN(BPM.symx ? (2 * Lx) : Lx, BPM.symy ? (2 * Ly) : Ly);
        if (BPM.center) {
            xc0 = BPM.x0;
            yc0 = BPM.y0;
        }
        else if (NFeed > 0) {
            xc0 = BPM.feedx;   // 入力した座標 (Feed[0].i, j は FDTD の格子点に丸められている)
            yc0 = BPM.feedy;
        }
        else {
            // 対称境界がある軸は鏡像面 (メッシュ始端) を既定の中心にする
            xc0 = BPM.symx ? Xn[0] : 0.5 * (Xn[0] + Xn[Nx]);
            yc0 = BPM.symy ? Yn[0] : 0.5 * (Yn[0] + Yn[Ny]);
        }
        const double volt = (NFeed > 0) ? Feed[0].volt : 1;
        const double xEdge = BPM.symx ? (0.90 * Lx) : (0.45 * Lx);           // 吸収体開始位置 (領域中心からの距離)
        const double yEdge = BPM.symy ? (0.90 * Ly) : (0.45 * Ly);
        const double xmid = BPM.symx ? Xn[0] : 0.5 * (Xn[0] + Xn[Nx]);
        const double ymid = BPM.symy ? Yn[0] : 0.5 * (Yn[0] + Yn[Ny]);
        const double alpha = 3.0e14;              // 吸収係数 [1/m^3] (BPM-MATLAB 既定値)
        // 入射ビームの傾き (beamtilt =) : 横方向波数の位相ランプ
        const double ktx = k0 * P->n_0 * sin(BPM.tiltx * DTOR);
        const double kty = k0 * P->n_0 * sin(BPM.tilty * DTOR);
        double power = 0;
        for (int iy = 0; iy < P->Ny; iy++) {
            for (int ix = 0; ix < P->Nx; ix++) {
                long i = ix + (long)iy * P->Nx;
                double xd = Xc[ix] - xc0;
                double yd = Yc[iy] - yc0;
                float amp = (float)(volt * exp(-(xd * xd + yd * yd) / (w0 * w0)));
                double ph = -(ktx * xd) - (kty * yd);
                floatcomplex e = {(float)(amp * cos(ph)), (float)(amp * sin(ph))};
                P->E1[i] = e;
                power += (double)amp * amp;
                // PML 使用時は振幅吸収体を掛けない (境界吸収は PML が担当する)
                double dist = MAX(0.0, MAX(fabs(Xc[ix] - xmid) - xEdge, fabs(Yc[iy] - ymid) - yEdge));
                P->multiplier[i] = usePml ? 1.0f : (float)exp(-P->dz * dist * dist * alpha);
            }
        }
        P->precisePower = power;
    }

    // モード励振 (launch = mode <m>) : 先頭スライスの屈折率分布から導波モードを
    // 求め (bpm/vmodes.cpp)、ガウシアンの代わりに励振する。
    // 振幅は feed 電圧 (モードは L2 正規化済みのため入力電力 = volt^2)。
    // beamtilt 指定時はガウシアンと同じ位相ランプをモード界にも掛ける。
    mode_neff = 0;
    if (BPM.launchMode >= 0) {
        const long Nm = (long)Nx * Ny;
        std::complex<double> *n2m = new std::complex<double>[Nm];
        bpmNSlice(bpmNZ, n_mat, 0);
        for (int iy = 0; iy < Ny; iy++) {
            for (int ix = 0; ix < Nx; ix++) {
                const floatcomplex nmv = bpmNZ[(long)Nx * iy + ix];
                std::complex<double> nn(CREALF(nmv), -CIMAGF(nmv));
                n2m[(long)Nx * iy + ix] = nn * nn;
            }
        }
        int launched = 0;
        int mLaunch = 0;       // 必要なモードの最大番号
        int nLaunch = 0;       // 求まったモードの数
        for (int n = 0; n < BPM.launchNModes; n++) mLaunch = MAX(mLaunch, BPM.launchIdx[n]);
        wabpm_params Wm;
        Wm.Nx = Nx;
        Wm.Ny = Ny;
        Wm.dx = Dx;
        Wm.dy = Dy;
        Wm.k0 = k0;
        Wm.n0 = P->n_0;
        Wm.wideangle = 0;
        // 完全ベクトル (pol = 3) の基本モード単独では、まずスカラーのモードを求めてから
        // 完全ベクトルの解に置き換える (下)
        Wm.pol = fullvec ? 0 : BPM.pol;
        Wm.yee = yee;
        Wm.symx = BPM.symx;   // 対称境界はモード解析にも適用する (未設定だと未初期化)
        Wm.symy = BPM.symy;
        // 完全ベクトル (polarization = full) の高次モード・重ね合わせ :
        // 番号は完全ベクトルのモードの neff 降順 (0, 1 = HE11 の x / y 偏波, 2 = TE01 など。
        // /modes/mode<i> の i - 1 と同じ)。基本モード単独 (mode 0) は偏波角に対応する下の経路
        const int fvHigh = fullvec && ((BPM.launchNModes > 1) || (BPM.launchIdx[0] > 0));
        if (fvHigh) {
            const int m = mLaunch;
            std::complex<double> *modes = new std::complex<double>[(size_t)(m + 1) * 2 * Nm];
            double *neff = new double[m + 1];
            Wm.symx = symxE;
            Wm.symy = symyE;
            const int nFound = wabpm_fv_find_modes(&Wm, n2m, m + 1, 500, 1e-9, modes, neff);
            nLaunch = nFound;
            if (nFound >= m + 1) {
                const double volt = (NFeed > 0) ? Feed[0].volt : 1;
                const double ktx = k0 * P->n_0 * sin(BPM.tiltx * DTOR);
                const double kty = k0 * P->n_0 * sin(BPM.tilty * DTOR);
                // Ex, Ey を続けた 2N 要素で重ね合わせ、全体を volt^2 に正規化する
                std::complex<double> *sup = new std::complex<double>[2 * Nm];
                for (long i = 0; i < 2 * Nm; i++) sup[i] = 0.0;
                for (int n = 0; n < BPM.launchNModes; n++) {
                    const std::complex<double> *src = &modes[(size_t)BPM.launchIdx[n] * 2 * Nm];
                    for (long i = 0; i < 2 * Nm; i++) sup[i] += BPM.launchCoef[n] * src[i];
                }
                double nrm2 = 0;
                for (long i = 0; i < 2 * Nm; i++) nrm2 += std::norm(sup[i]);
                if (yee) nrm2 = yee_power(Nx, Ny, [&](long i) { return std::norm(sup[i]); }, [&](long i) { return std::norm(sup[Nm + i]); });
                const double scale = (nrm2 > 0) ? (volt / sqrt(nrm2)) : 0;
                double power = 0;
                for (long i = 0; i < Nm; i++) {
                    const long ix = i % Nx;
                    const long iy = i / Nx;
                    const double ph = -(ktx * (Xc[ix] - xc0)) - (kty * (Yc[iy] - yc0));
                    const std::complex<double> r = scale * std::complex<double>(cos(ph), sin(ph));
                    const double phx = -(ktx * (XcEx[ix] - xc0)) - (kty * (Yc[iy] - yc0)), phy = -(ktx * (Xc[ix] - xc0)) - (kty * (YcEy[iy] - yc0));
                    const std::complex<double> rx = yee ? (scale * std::complex<double>(cos(phx), sin(phx))) : r;
                    const std::complex<double> ry = yee ? (scale * std::complex<double>(cos(phy), sin(phy))) : r;
                    const std::complex<double> ex = rx * sup[i];
                    const std::complex<double> ey = ry * sup[Nm + i];
                    floatcomplex vx = {(float)ex.real(), (float)ex.imag()};
                    floatcomplex vy = {(float)ey.real(), (float)ey.imag()};
                    P->E1[i] = vx;
                    E1y[i] = vy;
                    power += std::norm(ex) + std::norm(ey);
                }
                delete[] sup;
                P->precisePower = power;
                mode_neff = neff[BPM.launchIdx[0]];   /* 代表値 : 先頭に指定したモード */
                fvLaunched = 1;
                launched = 1;
                int len = sprintf(str, "launch : full-vector mode(s) :");
                for (int n = 0; n < BPM.launchNModes; n++) {
                    len += sprintf(str + len, " %d(c=%g, neff=%.6f)",
                                   BPM.launchIdx[n], BPM.launchCoef[n], neff[BPM.launchIdx[n]]);
                }
                if (io) fprintf(fp, "%s\n", str);
                fprintf(stdout, "%s\n", str);
                if ((BPM.polAngle != 0) && !hasSym) {
                    sprintf(str, "*** warning : polarization angle is ignored by launch = mode with"
                                 " full-vector modes other than mode 0 (each mode has its own polarization).");
                    if (io) fprintf(fp, "%s\n", str);
                    fprintf(stdout, "%s\n", str);
                }
                if ((BPM.tiltx != 0) || (BPM.tilty != 0)) {
                    sprintf(str, "launch : beamtilt (%.3f, %.3f) [deg] applied to the mode field",
                            BPM.tiltx, BPM.tilty);
                    if (io) fprintf(fp, "%s\n", str);
                    fprintf(stdout, "%s\n", str);
                }
            }
            delete[] modes;
            delete[] neff;
        }
        else {
            /* 重ね合わせる最大モード番号まで求める */
            const int m = mLaunch;
            Wm.dz = P->dz;   // モードソルバでは使わない
            std::complex<double> *modes = new std::complex<double>[(size_t)(m + 1) * Nm];
            double *neff = new double[m + 1];
            const int nFound = wabpm_sv_find_modes(&Wm, n2m, m + 1, 500, 1e-9, modes, neff);
            nLaunch = nFound;
            if (nFound >= m + 1) {
                const double volt = (NFeed > 0) ? Feed[0].volt : 1;
                // 入射ビームの傾き (beamtilt =) : ガウシアンと同じ横方向波数の
                // 位相ランプをモード界にも適用する (位相基準はビーム中心)
                const double ktx = k0 * P->n_0 * sin(BPM.tiltx * DTOR);
                const double kty = k0 * P->n_0 * sin(BPM.tilty * DTOR);
                // モードの重ね合わせ s = sum_k coef_k * mode_{idx_k} を作り、
                // L2 ノルムで正規化してから feed 電圧を掛ける。これにより
                // モード数や係数に依らず入力電力は volt^2 に保たれる
                // (係数は分岐比のみを決める)。
                std::complex<double> *sup = new std::complex<double>[Nm];
                for (long i = 0; i < Nm; i++) sup[i] = 0.0;
                for (int n = 0; n < BPM.launchNModes; n++) {
                    const std::complex<double> *src = &modes[(size_t)BPM.launchIdx[n] * Nm];
                    const double c = BPM.launchCoef[n];
                    for (long i = 0; i < Nm; i++) sup[i] += c * src[i];
                }
                double nrm2 = 0;
                for (long i = 0; i < Nm; i++) nrm2 += std::norm(sup[i]);
                const double scale = (nrm2 > 0) ? (volt / sqrt(nrm2)) : 0;

                double power = 0;
                for (long i = 0; i < Nm; i++) {
                    const long ix = i % Nx;
                    const long iy = i / Nx;
                    const double ph = -(ktx * (Xc[ix] - xc0)) - (kty * (Yc[iy] - yc0));
                    const std::complex<double> em = scale * sup[i]
                                                  * std::complex<double>(cos(ph), sin(ph));
                    floatcomplex e = {(float)em.real(), (float)em.imag()};
                    P->E1[i] = e;
                    power += std::norm(em);
                }
                delete[] sup;
                P->precisePower = power;
                mode_neff = neff[BPM.launchIdx[0]];   /* 代表値 : 先頭に指定したモード */
                if (BPM.launchNModes == 1) {
                    sprintf(str, "launch : mode %d, neff = %.6f (found %d)",
                            BPM.launchIdx[0], neff[BPM.launchIdx[0]], nFound);
                    if (io) fprintf(fp, "%s\n", str);
                    fprintf(stdout, "%s\n", str);
                }
                else {
                    int len = sprintf(str, "launch : superposition of %d modes (found %d) :",
                                      BPM.launchNModes, nFound);
                    for (int n = 0; n < BPM.launchNModes; n++) {
                        len += sprintf(str + len, " %d(c=%g, neff=%.6f)",
                                       BPM.launchIdx[n], BPM.launchCoef[n],
                                       neff[BPM.launchIdx[n]]);
                    }
                    if (io) fprintf(fp, "%s\n", str);
                    fprintf(stdout, "%s\n", str);
                }
                if ((BPM.tiltx != 0) || (BPM.tilty != 0)) {
                    sprintf(str, "launch : beamtilt (%.3f, %.3f) [deg] applied to the mode field",
                            BPM.tiltx, BPM.tilty);
                    if (io) fprintf(fp, "%s\n", str);
                    fprintf(stdout, "%s\n", str);
                }
                launched = 1;
            }

            // 完全ベクトル : 基本モード単独の励振は完全ベクトルの HE11 型モード
            // (Ex 主成分 + 交差偏波 Ey) で置き換える。偏波角 theta に対し
            // E = cos(theta) * (x 偏波の基本モード) + sin(theta) * (y 偏波の基本モード)。
            if (fullvec && (BPM.launchNModes == 1) && (BPM.launchIdx[0] == 0)) {
                std::complex<double> *fx = new std::complex<double>[Nm];
                std::complex<double> *fy = new std::complex<double>[Nm];
                wabpm_params Wv = Wm;
                Wv.symx = symxE;
                Wv.symy = symyE;
                wabpm_fv_mode fm;
                char why[256];
                if (wabpm_fv_find_mode(&Wv, n2m, BPM.polAngle * DTOR, 500, 1e-9, fx, fy, &fm) > 0) {
                    const double volt = (NFeed > 0) ? Feed[0].volt : 1;
                    const double ktx = k0 * P->n_0 * sin(BPM.tiltx * DTOR);
                    const double kty = k0 * P->n_0 * sin(BPM.tilty * DTOR);
                    double nrm2 = 0;
                    for (long i = 0; i < Nm; i++) nrm2 += std::norm(fx[i]) + std::norm(fy[i]);
                    if (yee) nrm2 = yee_power(Nx, Ny, [&](long i) { return std::norm(fx[i]); }, [&](long i) { return std::norm(fy[i]); });
                    const double scale = (nrm2 > 0) ? (volt / sqrt(nrm2)) : 0;
                    double power = 0;
                    for (long i = 0; i < Nm; i++) {
                        const long ix = i % Nx;
                        const long iy = i / Nx;
                        const double ph = -(ktx * (Xc[ix] - xc0)) - (kty * (Yc[iy] - yc0));
                        const std::complex<double> r = scale * std::complex<double>(cos(ph), sin(ph));
                        const double phx = -(ktx * (XcEx[ix] - xc0)) - (kty * (Yc[iy] - yc0)), phy = -(ktx * (Xc[ix] - xc0)) - (kty * (YcEy[iy] - yc0));
                        const std::complex<double> rx = yee ? (scale * std::complex<double>(cos(phx), sin(phx))) : r;
                        const std::complex<double> ry = yee ? (scale * std::complex<double>(cos(phy), sin(phy))) : r;
                        const std::complex<double> ex = rx * fx[i];
                        const std::complex<double> ey = ry * fy[i];
                        floatcomplex vx = {(float)ex.real(), (float)ex.imag()};
                        floatcomplex vy = {(float)ey.real(), (float)ey.imag()};
                        P->E1[i] = vx;
                        E1y[i] = vy;
                        power += std::norm(ex) + std::norm(ey);
                    }
                    P->precisePower = power;
                    mode_neff = (fm.frac[1] > fm.frac[0] + 1e-3) ? fm.neff[1] : fm.neff[0];   // 割合の大きい方 (同じなら neff の大きい方)
                    launchAngle = fm.angle;
                    fvLaunched = launched = 1;
                    nLaunch = 1;
                    int len = sprintf(str, "launch : full-vector fundamental mode, ");
                    len += wabpm_fv_describe(&fm, k0, str + len);
                    if (nFound > 0) len += sprintf(str + len, " (scalar mode 0 : %.6f)", neff[0]);
                    len += sprintf(str + len, ", polarization angle = %.1f [deg]", launchAngle);
                    if (wabpm_fv_warning(&fm, BPM.polAngle, why)) sprintf(str + len, "\n*** warning : %s", why);
                }
                else {
                    wabpm_fv_warning(&fm, BPM.polAngle, why);
                    sprintf(str, "*** warning : launch = mode 0 : %s%s", why,
                            launched ? " Using the scalar mode split by the polarization angle." : "");
                }
                if (io) fprintf(fp, "%s\n", str);
                fprintf(stdout, "%s\n", str);
                delete[] fx; delete[] fy;
            }
            delete[] modes;
            delete[] neff;
        }
        modeLaunched = launched;
        if (!launched) {
            sprintf(str, "*** warning : launch = mode %d: mode not found (%d guided mode(s) found; no guided structure or not converged). Falling back to Gaussian.", mLaunch, nLaunch);
            if (io) fprintf(fp, "%s\n", str);
            fprintf(stdout, "%s\n", str);
        }
        delete[] n2m;
    }

    // ============================================================
    // モード解析 (modes = <nModes> [excite])
    //   入力断面 (iz_start) の屈折率分布から部分空間法 (bpm/vmodes.cpp) で
    //   導波モードを求め、neff をログへ、モード形状を HDF5 (/modes) へ出力する。
    //   excite 指定時は入射ビームを基本モードで置き換える (モード整合励振)。
    //   曲げ (bend) は反映しない (直線導波路の入力断面のモード)。
    //   半ベクトル (polarization = x | y) は伝搬と同じ Stern 差分の演算子で解く (bpm/vmodes.cpp)。
    //   完全ベクトル (polarization = full) では Ex / Ey を結合した演算子のモードを
    //   求める。modeFields は 1 モードあたり Ex, Ey の順に 2 成分。
    //   launch = mode と併用した場合、励振は launch (重ね合わせ可) を優先し
    //   excite は無視する (解析と /modes・/trace/overlap 出力は行う)。
    // ============================================================
    if (BPM.nmodes > 0) {
        const long NN2 = (long)P->Nx * P->Ny;
        // 波長掃引の 2 回目以降 : 前の波長の結果を破棄してから解き直す
        if (modeFields) { delete[] modeFields; modeFields = NULL; }
        if (modeLeft) { delete[] modeLeft; modeLeft = NULL; }
        if (modeNeff)   { delete[] modeNeff;   modeNeff = NULL; }
        nModesFound = 0;
        wabpm_params Wm;
        Wm.Nx = Nx;
        Wm.Ny = Ny;
        Wm.dx = P->dx;
        Wm.dy = P->dy;
        Wm.k0 = k0;
        Wm.n0 = P->n_0;
        Wm.wideangle = 0;
        Wm.pol = semivec ? BPM.pol : 0;
        Wm.yee = yee;
        Wm.symx = symxE;
        Wm.symy = symyE;

        // 入力断面の比誘電率 (実部のみ : モードは無損失断面で定義する)
        std::complex<double> *n2m = new std::complex<double>[NN2];
        bpmNSlice(bpmNZ, n_mat, P->iz_start);
        for (long i = 0; i < NN2; i++) {
            const double nr = CREALF(bpmNZ[i]);
            const double ni = CIMAGF(bpmNZ[i]);
            n2m[i] = (nr * nr) - (ni * ni);
        }
        Wm.dz = P->dx;   // 部分空間法では使わない

        modeFields = new std::complex<double>[(size_t)BPM.nmodes * NN2 * ncomp];
        modeNeff = new double[BPM.nmodes];
        wabpm_mode_info info;
        nModesFound = fullvec
            ? wabpm_fv_find_modes(&Wm, n2m, BPM.nmodes, 500, 1e-9, modeFields, modeNeff, &info)
            : wabpm_sv_find_modes(&Wm, n2m, BPM.nmodes, 500, 1e-9, modeFields, modeNeff, &info);

        // 電力の計算用。スカラーのモードは直交するので要らない
        if (BPM.pol && (nModesFound > 0)) {
            modeLeft = new std::complex<double>[(size_t)nModesFound * NN2 * ncomp];
            if (wabpm_left_modes(&Wm, n2m, ncomp, nModesFound, modeFields, modeNeff, modeLeft) != 0) {
                delete[] modeLeft;
                modeLeft = NULL;
                sprintf(str, "*** warning : /trace/modal_power is approximate (the adjoint modes were not found).");
                if (io) fprintf(fp, "%s\n", str);
                fprintf(stdout, "%s\n", str);
            }
        }

        sprintf(str, "modes : %d / %d converged (%s)", nModesFound, BPM.nmodes,
                fullvec ? "block Davidson, full-vector" : semivec ? "block Davidson, semi-vector" : "block Davidson, scalar");
        if (io) fprintf(fp, "%s\n", str);
        fprintf(stdout, "%s\n", str);
        if (info.unconverged > 0) {
            sprintf(str, "*** warning : modes : %d guided mode(s) did not converge. The missing modes are not cut off.", info.unconverged);
            if (io) fprintf(fp, "%s\n", str);
            fprintf(stdout, "%s\n", str);
        }
        if (info.complex_pairs > 0) {
            sprintf(str, "modes : %d pair(s) of complex eigenvalues in the guided range are excluded.", info.complex_pairs);
            if (io) fprintf(fp, "%s\n", str);
            fprintf(stdout, "%s\n", str);
        }
        if (info.unphysical > 0) {
            sprintf(str, "modes : %d or more spurious state(s) at stair-cased corners (neff too large for a guided mode) are excluded.", info.unphysical);
            if (io) fprintf(fp, "%s\n", str);
            fprintf(stdout, "%s\n", str);
        }
        for (int m = 0; m < nModesFound; m++) {
            sprintf(str, "mode %d : neff = %.6f", m + 1, modeNeff[m]);
            if (io) fprintf(fp, "%s\n", str);
            fprintf(stdout, "%s\n", str);
            if (fullvec) {
                double py = 0;   // 和 (|Ex|^2 + |Ey|^2) は 1 に正規化済み
                for (long i = 0; i < NN2; i++) {
                    py += std::norm(modeFields[(((size_t)m * 2) + 1) * NN2 + i]);
                    }
                    if (yee) {
                        const std::complex<double> *mx = &modeFields[(size_t)m * 2 * NN2], *my = mx + NN2;
                        auto ny = [&](long i) { return std::norm(my[i]); };
                        py = yee_power(Nx, Ny, [](long) { return 0.0; }, ny) / yee_power(Nx, Ny, [&](long i) { return std::norm(mx[i]); }, ny);
                    }
                sprintf(str, "mode %d : Ey power fraction = %.6e", m + 1, py);
                if (io) fprintf(fp, "%s\n", str);
                fprintf(stdout, "%s\n", str);
            }
        }

        // モード整合励振 : 入射ビームを基本モードで置き換える。
        // 振幅はガウシアン励振と同じ規約 (ピーク振幅 = 給電電圧)、
        // beamtilt の位相ランプは維持する。
        if (BPM.modeExcite && (BPM.launchMode >= 0)) {
            sprintf(str, "*** warning : modes = ... excite is ignored because launch = mode is specified.");
            if (io) fprintf(fp, "%s\n", str);
            fprintf(stdout, "%s\n", str);
        }
        if (BPM.modeExcite && (BPM.launchMode < 0) && (nModesFound > 0)) {
            const double volt = (NFeed > 0) ? Feed[0].volt : 1;
            const double ktx = k0 * P->n_0 * sin(BPM.tiltx * DTOR);
            const double kty = k0 * P->n_0 * sin(BPM.tilty * DTOR);
            // 完全ベクトル : launch = mode 0 と同じく、偏波角の基本モードを選ぶ (番号の順では選ばない)。
            // 指定した偏波の基本モードが無ければモード 1 を使う
            const std::complex<double> *mf = modeFields;
            std::complex<double> *sup = NULL;
            char desc[256] = "mode 1";
            if (fullvec) {
                wabpm_fv_mode fm;
                char why[256];
                sup = new std::complex<double>[2 * NN2];
                if (wabpm_fv_find_mode(&Wm, n2m, BPM.polAngle * DTOR, 500, 1e-9, sup, sup + NN2, &fm,
                                       BPM.nmodes, nModesFound, modeFields, modeNeff) > 0) {
                    mf = sup;
                    int len = sprintf(desc, "the fundamental mode, ");
                    len += wabpm_fv_describe(&fm, k0, desc + len);
                    launchAngle = fm.angle;
                    sprintf(desc + len, ", polarization angle = %.1f [deg]", launchAngle);
                    }
                    if (wabpm_fv_warning(&fm, BPM.polAngle, why)) {
                        int len = sprintf(str, "*** warning : modes = ... excite : %s", why);
                        if (mf != sup) {
                            launchAngle = wabpm_fv_angle(modeFields, modeFields + NN2, NN2);
                            sprintf(str + len, " Mode 1 is launched instead (polarized at %.1f [deg]).", launchAngle);
                        }
                        if (io) fprintf(fp, "%s\n", str);
                    fprintf(stdout, "%s\n", str);
                }
            }
            double mmax = 0;
            for (long i = 0; i < NN2; i++) {
                mmax = MAX(mmax, fullvec ? sqrt(std::norm(mf[i]) + std::norm(mf[NN2 + i]))
                                         : std::abs(mf[i]));
            }
            if (yee) {   // Ex と Ey の位置が違うので、セルの強度のピークを使う
                mmax = 0;
                for (long i = 0; i < NN2; i++) {
                    mmax = MAX(mmax, sqrt(yee_intensity(Nx, Ny, i % Nx, i / Nx, [&](long k) { return std::norm(mf[k]); },
                                                        [&](long k) { return std::norm(mf[NN2 + k]); })));
                }
            }
            const double scale = (mmax > 0) ? (volt / mmax) : 1;
            double power = 0;
            for (int iy = 0; iy < P->Ny; iy++) {
                for (int ix = 0; ix < P->Nx; ix++) {
                    const long i = ix + (long)iy * P->Nx;
                    const std::complex<double> a = scale * mf[i];
                    const double ph = -(ktx * (XcEx[ix] - xc0)) - (kty * (Yc[iy] - yc0));
                    const std::complex<double> e =
                        a * std::complex<double>(cos(ph), sin(ph));
                    floatcomplex ef = {(float)e.real(), (float)e.imag()};
                    P->E1[i] = ef;
                    power += std::norm(e);
                    if (fullvec) {
                        const std::complex<double> ey =
                            (scale * mf[NN2 + i]) * (yee ? std::polar(1.0, -(ktx * (Xc[ix] - xc0)) - (kty * (YcEy[iy] - yc0)))
                                                         : std::complex<double>(cos(ph), sin(ph)));
                        floatcomplex eyf = {(float)ey.real(), (float)ey.imag()};
                        E1y[i] = eyf;
                        power += std::norm(ey);
                    }
                }
            }
            P->precisePower = power;
            modeLaunched = 1;
            if (fullvec) fvLaunched = 1;   // Ey は設定済み (偏波角で分配し直さない)
            delete[] sup;
            sprintf(str, "modes : mode-matched excitation with %s (peak amp = %g)", desc, volt);
            if (io) fprintf(fp, "%s\n", str);
            fprintf(stdout, "%s\n", str);
        }
        if (BPM.modeExcite && (BPM.launchMode < 0) && (nModesFound == 0)) {
            sprintf(str, "*** warning : modes = ... excite: mode not found (no guided structure or not converged). Falling back to Gaussian.");
            if (io) fprintf(fp, "%s\n", str);
            fprintf(stdout, "%s\n", str);
        }
        if (yee && hasSym) {
            // 鏡像面の上の点は電力への重みが半分 (/trace/overlap の内積用。出力の前に戻す)
            for (int m = 0; m < nModesFound; m++) {
                for (long i = 0; i < 2 * NN2; i++) {
                    const double w = yee_weight(Nx, Ny, i, symxE, symyE);
                    modeFields[(size_t)m * 2 * NN2 + i] *= w;
                    if (modeLeft != NULL) modeLeft[(size_t)m * 2 * NN2 + i] /= w;   // 界にも重みが掛かるので打ち消す
                }
            }
        }
        delete[] n2m;
    }

    // ============================================================
    // 非線形吸収 (TPA) / 入力パワー掃引 (ONN 光活性化関数) の準備
    //   - 物理スケーリング : 初期界を ∫∫|E|^2 dA = P_in [W] になるよう正規化し、
    //     |E|^2 がそのまま強度 I [W/m^2] になるようにする (面積要素 dA = Dx*Dy)。
    //     tpa / powersweep 未指定時は従来通り無次元の界のまま計算する (後方互換)。
    //   - 実効断面積 A_eff = (∫|E|^2 dA)^2 / ∫|E|^4 dA を初期界から実計算する
    //     (平面波近似の解析解 T = 1/(1 + beta*(P_in/A_eff)*L) との比較用)
    // ============================================================
    // 完全ベクトル : 入射界を偏波角で Ex / Ey に分配する (Ex = cos, Ey = sin)。
    // 完全ベクトルのモードで励振済みなら E1y は設定済み。電力は Ex + Ey の和
    if (fullvec) {
        if (!fvLaunched) {
            const float ca = (float)cos(BPM.polAngle * DTOR);
            const float sa = (float)sin(BPM.polAngle * DTOR);
            for (long i = 0; i < (long)P->Nx * P->Ny; i++) {
                const floatcomplex e = P->E1[i];
                E1y[i] = e * sa;
                P->E1[i] = e * ca;
                }
                if (yee && modeLaunched) {   // スカラーのモードで代用したとき
                    yee_from_cells(Nx, Ny, 1, symxE, P->E1);
                    yee_from_cells(Nx, Ny, Nx, wabpm_flip_sym(symyE), E1y);
                }
                else if (yee) {
                    // ガウシアンは面の座標で計算し直す (セルの値を平均すると幅が広がる)
                    const double volt = (NFeed > 0) ? Feed[0].volt : 1;
                    const double ktx = k0 * P->n_0 * sin(BPM.tiltx * DTOR), kty = k0 * P->n_0 * sin(BPM.tilty * DTOR);
                    auto gauss = [&](double x, double y, double c) {
                        const double xd = x - xc0, yd = y - yc0;
                        const double a = c * volt * exp(-(xd * xd + yd * yd) / (w0 * w0)), ph = -(ktx * xd) - (kty * yd);
                        floatcomplex e = {(float)(a * cos(ph)), (float)(a * sin(ph))};
                        return e;
                    };
                    for (int iy = 0; iy < Ny; iy++) {
                        for (int ix = 0; ix < Nx; ix++) {
                            const long i = ((long)Nx * iy) + ix;   // 領域の端の面では 0 (対称な鏡像面のときを除く)
                            P->E1[i] = gauss(Xn[ix], Yc[iy], ((ix > 0) || (symxE == 1)) ? ca : 0);
                            E1y[i]   = gauss(Xc[ix], Yn[iy], ((iy > 0) || (symyE == 2)) ? sa : 0);
                        }
                    }
                }
        }
        double power = 0;
        for (long i = 0; i < (long)P->Nx * P->Ny; i++) {
            const floatcomplex ex = P->E1[i];
            const floatcomplex ey = E1y[i];
            power += ((double)CREALF(ex) * CREALF(ex)) + ((double)CIMAGF(ex) * CIMAGF(ex))
                   + ((double)CREALF(ey) * CREALF(ey)) + ((double)CIMAGF(ey) * CIMAGF(ey));
        }
        if (yee) {
            auto a2 = [](floatcomplex v) { return ((double)CREALF(v) * CREALF(v)) + ((double)CIMAGF(v) * CIMAGF(v)); };
            power = yee_power(Nx, Ny, [&](long i) { return a2(P->E1[i]); }, [&](long i) { return a2(E1y[i]); });
        }
        P->precisePower = power;
    }

    // 既定の近軸は領域の端で勾配 0、モード解析は端で E = 0 とする。界が端に届くモードは近軸の固有モードでは
    // なくなり、伝搬中に崩れるので警告する (端のセルの傾き x 領域幅 : y に一様なスラブで pi、閉じたモードでほぼ 0)
    const double edgeSlope = modeLaunched ? bpmEdgeSlope(P->E1, fullvec ? E1y : NULL) : 0;
    if ((BPM.pmlw > 0) && (edgeSlope > 0.2)) {
        // pml の中と外側の壁に届いた裾は、無損失でも電力を増減させる (傾き 0.2 で 1 mm あたり 1% 程度)
        sprintf(str, "*** warning : the launched mode reaches the pml. Its power will drift (grow or decay) even without loss."
                     " Enlarge the domain.");
        if (io) fprintf(fp, "%s\n", str);
        fprintf(stdout, "%s\n", str);
    }
    if (!BPM.pol && !BPM.wideangle && !(BPM.evdamp > 0) && !(BPM.pmlw > 0) && (edgeSlope > 0.5)) {
        sprintf(str, "*** warning : the launched mode reaches the edge of the domain, where the default paraxial scheme"
                     " (zero gradient) and the mode solver (E = 0) use different boundary conditions. The mode will not be"
                     " preserved. Use wideangle = 2, or enlarge the domain unless the core itself touches the edge.");
        if (io) fprintf(fp, "%s\n", str);
        fprintf(stdout, "%s\n", str);
    }

    E0rawpow = P->precisePower;                   // 初期界の生の |E|^2 和 (面積要素なし)
    if (physcale) {
        if (E0 == NULL) {   // 確保は 1 回だけ (波長掃引でも再確保しない)
            E0 = (floatcomplex *)malloc((P->Nx * P->Ny) * sizeof(floatcomplex));
            sweepPin  = (double *)malloc(nsweep * sizeof(double));
            sweepPout = (double *)malloc(nsweep * sizeof(double));
        }
        memcpy(E0, P->E1, (P->Nx * P->Ny) * sizeof(floatcomplex));
        if (fullvec) memcpy(E0y, E1y, (P->Nx * P->Ny) * sizeof(floatcomplex));
        for (int n = 0; n < nsweep; n++) {
            if (!sweep) {
                sweepPin[n] = 1;  // tpa のみ指定時の既定入力パワー [W]
            }
            else if (nsweep == 1) {
                sweepPin[n] = PowerSweep.pmin;
            }
            else if (PowerSweep.logscale) {
                sweepPin[n] = PowerSweep.pmin *
                    pow(PowerSweep.pmax / PowerSweep.pmin, (double)n / (nsweep - 1));
            }
            else {
                sweepPin[n] = PowerSweep.pmin +
                    ((PowerSweep.pmax - PowerSweep.pmin) * n) / (nsweep - 1);
            }
            sweepPout[n] = 0;
        }
        // 実効断面積 (初期界から実計算。ガウシアンでは A_eff = pi*w0^2 に一致)
        double sumI2 = 0;
        for (long i = 0; i < (long)P->Nx * P->Ny; i++) {
            const floatcomplex e = E0[i];
            double i2 = ((double)CREALF(e) * CREALF(e)) + ((double)CIMAGF(e) * CIMAGF(e));
            if (fullvec) {
                const floatcomplex ey = E0y[i];
                i2 += ((double)CREALF(ey) * CREALF(ey)) + ((double)CIMAGF(ey) * CIMAGF(ey));
            }
            if (yee) {
                auto a2 = [](floatcomplex v) { return ((double)CREALF(v) * CREALF(v)) + ((double)CIMAGF(v) * CIMAGF(v)); };
                i2 = yee_intensity(Nx, Ny, i % Nx, i / Nx, [&](long k) { return a2(E0[k]); }, [&](long k) { return a2(E0y[k]); });
            }
            sumI2 += i2 * i2;
        }
        const double Aeff = (sumI2 > 0) ? (E0rawpow * E0rawpow / sumI2) * (Dx * Dy) : 0;
        sprintf(str, "ONN: A_eff = %.6e [m^2] (from input field), L = %.6e [m]",
                Aeff, Zn[Nz] - Zn[0]);
        if (io) fprintf(fp, "%s\n", str);
        fprintf(stdout, "%s\n", str);
    }
    if (haveTpa) {
        if (hasSym) {
            sprintf(str, "*** note : P_in is the power inside the computed domain."
                         " With symmetry it is 1/%d of the total beam power.",
                    (BPM.symx && BPM.symy) ? 4 : 2);
            if (io) fprintf(fp, "%s\n", str);
            fprintf(stdout, "%s\n", str);
        }
        for (int n = 0; n < NTpaB; n++) {
            sprintf(str, "ONN: TPA material id = %d, beta = %g [cm/GW] = %g [m/W]",
                    (int)TpaB[n].m, TpaB[n].beta, tpa_mat[TpaB[n].m]);
            if (io) fprintf(fp, "%s\n", str);
            fprintf(stdout, "%s\n", str);
        }
        if (!sweep) {
            sprintf(str, "ONN: no powersweep -> single run with P_in = %g [W]", sweepPin[0]);
            if (io) fprintf(fp, "%s\n", str);
            fprintf(stdout, "%s\n", str);
        }
    }

    P->EfieldPower = 0;
    P->powerBefore = 0;
    P->powerAfter = 0;
    sprintf(str, "lambda : %.6e [m], n_0 : %.4f", lambda, P->n_0);
    if (io) fprintf(fp, "%s\n", str);
    fprintf(stdout, "%s\n", str);
    sprintf(str, "beam : w0 = %.6e [m], center = (%.6e, %.6e) [m]", w0, xc0, yc0);
    if (io) fprintf(fp, "%s\n", str);
    fprintf(stdout, "%s\n", str);
    if (BPM.RoC > 0) {
        sprintf(str, "bend : RoC = %.6e [m], direction = %.1f [deg]", BPM.RoC, BPM.bendDir);
        if (io) fprintf(fp, "%s\n", str);
        fprintf(stdout, "%s\n", str);
    }

    // ============================================================
    // 入力パワー掃引ループ (powersweep 未指定時は 1 回のみ実行)
    // 各回 : 初期界を P_in [W] に正規化 -> z 伝搬 -> P_out を記録する。
    // /field 出力 (Ixz/Efinal/frames) は最終掃引点の結果になる。
    // ============================================================
    for (int isweep = 0; isweep < nsweep; isweep++) {

    // 物理スケーリング時 : 初期界を ∫∫|E|^2 dA = P_in になるよう再設定する
    // (掃引 2 回目以降のポインタ・電力簿記のリセットを兼ねる)
    if (physcale) {
        const double Pin = sweepPin[isweep];
        const float s = (float)sqrt(Pin / (E0rawpow * Dx * Dy));
        P->E1 = E_in;
        P->E2 = E_buf;
        for (long i = 0; i < (long)P->Nx * P->Ny; i++) {
            P->E1[i] = E0[i] * s;
            if (fullvec) E1y[i] = E0y[i] * s;
        }
        P->precisePower = E0rawpow * (double)s * s;
        P->EfieldPower = 0;
        P->powerBefore = 0;
        P->powerAfter = 0;
        sprintf(str, "sweep %d / %d : P_in = %g [W]", isweep + 1, nsweep, Pin);
        fprintf(stdout, "%s\n", str);
    }
    pinRaw = P->precisePower;   // 伝搬開始時の生の |E|^2 和 (透過率の分母)

    if (BPM.pol || BPM.wideangle || (BPM.evdamp > 0)) {
        // ============================================================
        // 拡張パス : 広角 BPM (Pade(1,1)) / 半ベクトル BPM (倍精度)
        // 屈折率項を演算子の内部に含めるため、位相 multiplier ではなく
        // 一般化 ADI (bpm/wabpm.cpp) で伝搬する。曲げは等価屈折率法で
        // n2 スライスへ反映する (近軸パスと同じ変換、実部のみ)。
        // ============================================================
        sprintf(str, "mode : %s, polarization = %s",
                (BPM.wideangle == 2 ? "wide-angle Pade(1,1), unsplit"
                 : (BPM.wideangle ? "wide-angle Pade(1,1)" : "paraxial")),
                (BPM.pol == 1 ? "x (semivectorial)" : (BPM.pol == 2 ? "y (semivectorial)"
                 : (BPM.pol == 3 ? "full-vector (Ex, Ey coupled)" : "scalar"))));
        if (io) fprintf(fp, "%s\n", str);
        fprintf(stdout, "%s\n", str);
        if (fullvec) {
            sprintf(str, "full-vector : input polarization angle = %.1f [deg]%s", launchAngle,
                    fvLaunched ? " (mode launch)" : " (Ex = cos, Ey = sin)");
            if (io) fprintf(fp, "%s\n", str);
            fprintf(stdout, "%s\n", str);
        }

        if (BPM.evdamp > 0) {
            sprintf(str, "evdamp : evanescent-wave damping coefficient = %g", BPM.evdamp);
            if (io) fprintf(fp, "%s\n", str);
            fprintf(stdout, "%s\n", str);
        }

        wabpm_params W;
        W.Nx = Nx;
        W.Ny = Ny;
        W.dx = P->dx;
        W.dy = P->dy;
        W.dz = P->dz;
        W.k0 = k0;
        W.n0 = P->n_0;
        W.wideangle = BPM.wideangle;
        W.pol = BPM.pol;
        W.damp = BPM.evdamp;
        W.yee = yee;
        W.symx = symxE;
        W.symy = symyE;
        // PML (複素座標伸長) : 近軸パスと同じ係数を拡張パスにも渡す
        W.gxm = pmlgxm;
        W.gxp = pmlgxp;
        W.gym = pmlgym;
        W.gyp = pmlgyp;

        std::complex<double> *Ed = new std::complex<double>[(size_t)Nx * Ny];
        std::complex<double> *n2 = new std::complex<double>[(size_t)Nx * Ny];

        // 曲げ (等価屈折率法) : n_bend = n*(1 - n^2*xb*rho_e/(2*RoC))*exp(xb/RoC)
        // (xb = x*cos(dir) + y*sin(dir), 吸収 = 虚部は変換しない)
        const int  bend = (BPM.RoC > 0);
        const double cosB = bend ? cos(BPM.bendDir * DTOR) : 1.0;
        const double sinB = bend ? sin(BPM.bendDir * DTOR) : 0.0;

        // 初期電界 (チルト位相込みの E1) を倍精度へ
        for (long i = 0; i < (long)Nx * Ny; i++) {
            Ed[i] = std::complex<double>(CREALF(P->E1[i]), CIMAGF(P->E1[i]));
        }
        // 完全ベクトル : Ey 成分 (未指定時は NULL のまま)
        std::complex<double> *Ey = NULL;
        if (fullvec) {
            Ey = new std::complex<double>[(size_t)Nx * Ny];
            for (long i = 0; i < (long)Nx * Ny; i++) {
                Ey[i] = std::complex<double>(CREALF(E1y[i]), CIMAGF(E1y[i]));
            }
        }
        long fvNonConv = 0;      // 交差項の不動点反復が収束しなかったステップ数
        int  fvMaxIter = 0;      // 不動点反復の最大回数
        const int unsplit = (BPM.wideangle == 2);   // 分離しない Pade (反復法)
        long waNonConv = 0;      // その反復法が収束しなかったステップ数
        int  waMaxIter = 0;      // その反復法の最大反復回数
        // 強度 |E|^2 (完全ベクトルでは |Ex|^2 + |Ey|^2)
        auto inten = [&](long i) {
            if (yee) {
                return yee_intensity(Nx, Ny, i % Nx, i / Nx, [&](long k) { return std::norm(Ed[k]); },
                                     [&](long k) { return std::norm(Ey[k]); });
            }
            return std::norm(Ed[i]) + ((Ey != NULL) ? std::norm(Ey[i]) : 0.0);
        };

        // テーパ/ツイスト : 座標変換の参照元となる入力断面の屈折率を確定する
        if (xform) {
            bpmNSlice(bpmNIn, n_mat, P->iz_start);
        }

        for (long iz = P->iz_start; iz < P->iz_end; iz++) {
            sprintf(str, "step iz : %ld / %ld", iz + 1, (long)Nz);
            fprintf(stdout, "%s\n", str);

            const double t0 = cputime();

            // このスライスの複素比誘電率 (n_mat は損失を +imag で保持 -> 物理符号 n = nr - i*ni に戻す)
            // テーパ/ツイスト指定時は入力断面を座標変換 (相似縮小 + 回転) して参照する
            // (近軸カーネル bpm/FDBPMpropagator.c と同一の変換式)
            const bpm_xform_t X = bpmXform(P, iz - P->iz_start);
            bpmNSlice(bpmNZ, n_mat, iz);            // 現スライスの屈折率 (n2 が参照)
            if (haveTpa) bpmBetaSlice(betaSlice, betaCell, bpmIdZ, n_mat, tpa_mat, P, iz);
            for (int iy = 0; iy < P->Ny; iy++) {
                for (int ix = 0; ix < P->Nx; ix++) {
                    long index = (long)(P->Nx * iy) + ix;
                    double nr, nimag;
                    if (xform) {
                        // 出力格子点に対応する入力断面上の位置を双一次補間で取得
                        int i0, j0, di;
                        long dj;
                        double tx, ty;
                        bpmXformSource(&X, P, ix, iy, &i0, &j0, &di, &dj, &tx, &ty);
                        const floatcomplex *q = &bpmNIn[i0 + ((long)j0 * P->Nx)];
                        const floatcomplex n00 = q[0];
                        const floatcomplex n10 = q[di];
                        const floatcomplex n01 = q[dj];
                        const floatcomplex n11 = q[dj + di];
                        nr    = ((1 - tx) * (1 - ty) * CREALF(n00)) + (tx * (1 - ty) * CREALF(n10))
                              + ((1 - tx) * ty * CREALF(n01))       + (tx * ty * CREALF(n11));
                        nimag = ((1 - tx) * (1 - ty) * CIMAGF(n00)) + (tx * (1 - ty) * CIMAGF(n10))
                              + ((1 - tx) * ty * CIMAGF(n01))       + (tx * ty * CIMAGF(n11));
                    }
                    else {
                        const floatcomplex nm = bpmNZ[index];
                        nr    = CREALF(nm);
                        nimag = CIMAGF(nm);
                    }
                    if (iz == P->iz_end - 1) {   // 出力する屈折率 (曲げの等価屈折率は含めない, 近軸カーネルと同じ)
                        floatcomplex v = {(float)nr, (float)nimag};
                        P->n_out[index] = v;
                    }
                    if (bend) {
                        const double x = P->dx * (ix - bpmOrigin(Nx, BPM.symx));
                        const double y = P->dy * (iy - bpmOrigin(Ny, BPM.symy));
                        const double xb = x * cosB + y * sinB;
                        nr = nr * (1.0 - nr * nr * xb * BPM.rho_e / (2.0 * BPM.RoC))
                                * exp(xb / BPM.RoC);
                    }
                    std::complex<double> n(nr, -nimag);
                    n2[index] = n * n;
                }
            }

            // 1 ステップ伝搬 + 端部吸収体
            const int r = fullvec ? wabpm_fv_step(&W, Ed, Ey, n2) : wabpm_step(&W, Ed, n2);
            if (unsplit) {
                if (r < 0) waNonConv++;
                waMaxIter = MAX(waMaxIter, (r < 0) ? -r : r);
            }
            if (fullvec) {
                if (!unsplit) {
                    if (r < 0) fvNonConv++;
                    fvMaxIter = MAX(fvMaxIter, (r < 0) ? -r : r);
                }
                for (long i = 0; i < (long)Nx * Ny; i++) {
                    Ey[i] *= P->multiplier[i];
                }
            }
            for (long i = 0; i < (long)Nx * Ny; i++) {
                Ed[i] *= P->multiplier[i];
            }

            // TPA (二光子吸収) : E *= 1/sqrt(1 + beta*I*dz), I = |E|^2 [W/m^2]
            // (物理スケーリング済みの界を仮定。強度の減衰率 alpha = beta*I に対し
            //  界には alpha/2 を適用する。dI/dz = -beta*I^2 の厳密解 I/(1 + beta*I*dz) なので dz に依らない)
            if (haveTpa && yee) {
                // 面の上の界には、両側のセルの吸収の平均を掛ける
                std::vector<double> q((size_t)Nx * Ny);
                for (long i = 0; i < (long)Nx * Ny; i++) q[i] = (betaSlice[i] > 0) ? (0.5 * log1p(betaSlice[i] * inten(i) * Dz)) : 0.0;
                for (long i = 0; i < (long)Nx * Ny; i++) {
                    Ed[i] *= exp(-0.5 * (q[i] + q[(i % Nx > 0) ? (i - 1) : i]));
                    Ey[i] *= exp(-0.5 * (q[i] + q[(i >= Nx) ? (i - Nx) : i]));
                }
            }
            else if (haveTpa) {
                for (int iy = 0; iy < P->Ny; iy++) {
                    for (int ix = 0; ix < P->Nx; ix++) {
                        const long index = (long)(P->Nx * iy) + ix;
                        const double beta = betaSlice[index];
                        if (beta > 0) {
                            const double i2 = inten(index);
                            const double g = 1 / sqrt(1 + (beta * i2 * Dz));
                            Ed[index] *= g;
                            if (Ey != NULL) Ey[index] *= g;
                        }
                    }
                }
            }

            // 中心行 / 中心列の強度と z ごとのスカラー推移を記録
            {
                const long t = iz - P->iz_start;
                const long row0 = (long)bpmCenter(P->Ny, BPM.symy) * P->Nx;
                for (long ix = 0; ix < P->Nx; ix++) {
                    Ixz[t * P->Nx + ix] = (float)inten(row0 + ix);
                }
                const long col0 = bpmCenter(Nx, BPM.symx);
                for (long iy = 0; iy < P->Ny; iy++) {
                    Iyz[t * P->Ny + iy] = (float)inten(col0 + iy * P->Nx);
                }
                trZ[t] = Zn[0] + ((iz + 1) * Dz);
                computeTrace(P->Nx, P->Ny, Xc, Yc, Dx * Dy,
                             [&](int ix, int iy) { return inten(ix + (long)iy * P->Nx); },
                             &trPower[t], &trPeak[t], &trCx[t], &trCy[t], &trWx[t], &trWy[t]);
                bpmGrowCheck(trPower[t], pinRaw * Dx * Dy, (BPM.pol || (BPM.wideangle == 1)) ? bpmNZ : NULL);
                if (trOverlap) {
                    // 完全ベクトルでは Ex, Ey を続けた 2N 要素の内積を取る
                    const long NN = (long)P->Nx * P->Ny;
                    computeOverlap(nModesFound, NN * ncomp, modeFields,
                                   [&](long i) {
                                       return ((i < NN) ? Ed[i] : Ey[i - NN]) * (yee ? yee_weight(Nx, Ny, i, symxE, symyE) : 1.0);
                                   }, &trOverlap[t], ntr, modeLeft, Dx * Dy, &trModal[t]);
                }
            }

            // スナップショットを記録
            if (Frames && ((iz - P->iz_start) % frameInterval == 0)) {
                const size_t off = (size_t)((iz - P->iz_start) / frameInterval) * P->Nx * P->Ny;
                float *f = &Frames[off];
                for (long i = 0; i < (long)Nx * Ny; i++) {
                    f[i] = (float)inten(i);
                }
                if (framesCplx) {
                    for (long i = 0; i < (long)Nx * Ny; i++) {
                        FramesR[off + i] = (float)Ed[i].real();
                        FramesI[off + i] = (float)Ed[i].imag();
                        if (yee) {   // セル中心の Ex
                            const bool last = (i % Nx == Nx - 1);
                            FramesR[off + i] = (float)(0.5 * (Ed[i].real() + (last ? 0.0 : Ed[i + 1].real())));
                            FramesI[off + i] = (float)(0.5 * (Ed[i].imag() + (last ? 0.0 : Ed[i + 1].imag())));
                        }
                    }
                }
            }

            *tdft += cputime() - t0;
        }

        // 最終電界・屈折率分布・出力電力を格納
        double power = 0;
        for (long i = 0; i < (long)Nx * Ny; i++) {
            floatcomplex e = {(float)Ed[i].real(), (float)Ed[i].imag()};
            P->Efinal[i] = e;
            power += inten(i);
        }
        P->precisePower = power;
        if (unsplit) {
            sprintf(str, "wide-angle (unsplit) : iterations per step <= %d", waMaxIter);
            if (io) fprintf(fp, "%s\n", str);
            fprintf(stdout, "%s\n", str);
            if (waNonConv > 0) {
                sprintf(str, "*** warning : unsplit wide-angle iteration did not converge in %ld step(s)."
                             " Increase dz (small dz makes the system nearly singular at high contrast)"
                             " or use wideangle = 0.", waNonConv);
                if (io) fprintf(fp, "%s\n", str);
                fprintf(stdout, "%s\n", str);
            }
        }
        if (fullvec) {
            double py = 0;
            for (long i = 0; i < (long)Nx * Ny; i++) {
                floatcomplex e = {(float)Ey[i].real(), (float)Ey[i].imag()};
                EfinalY[i] = e;
                py += std::norm(Ey[i]);
            }
            if (yee) {
                py = yee_power(Nx, Ny, [](long) { return 0.0; }, [&](long k) { return std::norm(Ey[k]); });
                yee_to_cells(Nx, Ny, 1, P->Efinal);
                yee_to_cells(Nx, Ny, Nx, EfinalY);
            }
            // 分離しない広角では交差項も同じ反復法に含まれる (反復回数はそちらの値)
            sprintf(str, "full-vector : Ey power fraction at z_end = %.6e"
                         " (cross-coupling iterations <= %d)", (power > 0) ? (py / power) : 0.0,
                    unsplit ? waMaxIter : fvMaxIter);
            if (io) fprintf(fp, "%s\n", str);
            fprintf(stdout, "%s\n", str);
            if (fvNonConv > 0) {
                sprintf(str, "*** warning : full-vector cross-coupling iteration did not converge"
                             " in %ld step(s) (very high index contrast or large dz).", fvNonConv);
                if (io) fprintf(fp, "%s\n", str);
                fprintf(stdout, "%s\n", str);
            }
            delete[] Ey;
        }
        delete[] Ed;
        delete[] n2;
    }
    else {
    // BPM は時間反復ではなく Z 軸方向に 1 回伝搬する
    for(long iz = P->iz_start; iz < P->iz_end; iz++) {
        sprintf(str, "step iz : %ld / %ld", iz + 1, (long)Nz);
        fprintf(stdout, "%s\n", str);

        const double t0 = cputime();

        // このスライスの複素屈折率分布を材料 ID から設定 (虚部 = 導電率による吸収)
        // テーパ/ツイスト指定時は入力断面を渡し、z 変化はカーネル側の座標変換に任せる
        const int64_t iz_n = xform ? P->iz_start : iz;
        bpmNSlice(P->n_in, n_mat, iz_n);

        // Douglas-Gunn ADI 法による 1 ステップ伝搬
        #ifdef _OPENMP
        #pragma omp parallel num_threads(numThreads)
        #endif
        {
            substep1a(P);
            substep1b(P);
            substep2a(P);
            substep2b(P);
            applyMultiplier(P, iz, NULL);
        }

        // TPA (二光子吸収) : E *= 1/sqrt(1 + beta*I*dz), I = |E|^2 [W/m^2]
        // (物理スケーリング済みの界を仮定。強度の減衰率 alpha = beta*I に対し
        //  界には alpha/2 を適用する。dI/dz = -beta*I^2 の厳密解 I/(1 + beta*I*dz) なので dz に依らない)
        // 次ステップの fieldCorrection (= sqrt(precisePower/EfieldPower)) が
        // TPA 減衰を打ち消さないよう、電力簿記 precisePower も同率で減らす。
        if (haveTpa) {
            updatePrecisePower(P);  // applyMultiplier の吸収を先に確定する
            bpmBetaSlice(betaSlice, betaCell, bpmIdZ, n_mat, tpa_mat, P, iz);
            double pb = 0, pa = 0;
            for (int iy = 0; iy < P->Ny; iy++) {
                for (int ix = 0; ix < P->Nx; ix++) {
                    const long index = (long)(P->Nx * iy) + ix;
                    const floatcomplex e = P->E2[index];
                    const double i2 = ((double)CREALF(e) * CREALF(e)) + ((double)CIMAGF(e) * CIMAGF(e));
                    const double beta = betaSlice[index];
                    pb += i2;
                    if (beta > 0) {
                        const float g = (float)(1 / sqrt(1 + (beta * i2 * Dz)));
                        P->E2[index] = e * g;
                        pa += i2 * (double)g * g;
                    }
                    else {
                        pa += i2;
                    }
                }
            }
            if (pb > 0) P->precisePower *= pa / pb;
        }

        // 中心行 / 中心列の強度と z ごとのスカラー推移を記録 (結果は E2 にある)
        {
            const long t = iz - P->iz_start;
            const long row0 = (long)bpmCenter(P->Ny, BPM.symy) * P->Nx;
            for (long ix = 0; ix < P->Nx; ix++) {
                const floatcomplex e = P->E2[row0 + ix];
                Ixz[t * P->Nx + ix] = (CREALF(e) * CREALF(e)) + (CIMAGF(e) * CIMAGF(e));
            }
            const long col0 = bpmCenter(Nx, BPM.symx);
            for (long iy = 0; iy < P->Ny; iy++) {
                const floatcomplex e = P->E2[col0 + iy * P->Nx];
                Iyz[t * P->Ny + iy] = (CREALF(e) * CREALF(e)) + (CIMAGF(e) * CIMAGF(e));
            }
            trZ[t] = Zn[0] + ((iz + 1) * Dz);
            computeTrace(P->Nx, P->Ny, Xc, Yc, Dx * Dy,
                         [&](int ix, int iy) {
                             const floatcomplex e = P->E2[ix + (long)iy * P->Nx];
                             return ((double)CREALF(e) * CREALF(e)) + ((double)CIMAGF(e) * CIMAGF(e));
                         },
                         &trPower[t], &trPeak[t], &trCx[t], &trCy[t], &trWx[t], &trWy[t]);
            bpmGrowCheck(trPower[t], pinRaw * Dx * Dy, NULL);
            if (trOverlap) {
                computeOverlap(nModesFound, (long)P->Nx * P->Ny, modeFields,
                               [&](long i) {
                                   const floatcomplex e = P->E2[i];
                                   return std::complex<double>(CREALF(e), CIMAGF(e));
                               },
                               &trOverlap[t], ntr, modeLeft, Dx * Dy, &trModal[t]);
            }
        }

        // スナップショットを記録
        if (Frames && ((iz - P->iz_start) % frameInterval == 0)) {
            const size_t off = (size_t)((iz - P->iz_start) / frameInterval) * P->Nx * P->Ny;
            float *f = &Frames[off];
            for (long i = 0; i < (long)P->Nx * P->Ny; i++) {
                const floatcomplex e = P->E2[i];
                f[i] = (CREALF(e) * CREALF(e)) + (CIMAGF(e) * CIMAGF(e));
                if (framesCplx) {
                    FramesR[off + i] = CREALF(e);
                    FramesI[off + i] = CIMAGF(e);
                }
            }
        }

        // E1/E2 の入替え : swapEPointers はステップ数が奇数のとき新規バッファを
        // malloc するため、パワー掃引の複数回実行ではバッファが増えないよう
        // 単純スワップに置き換える (最終結果はループ後に Efinal へコピーされる。
        // 演算内容は同一で、単発実行の結果も変わらない)
        if (iz + 1 < P->iz_end) {
            P->EfieldPower = 0;
            floatcomplex *etmp = P->E1;
            P->E1 = P->E2;
            P->E2 = etmp;
        }
        updatePrecisePower(P);

        *tdft += cputime() - t0;
    }

    // 最終電界を Efinal へ格納
    if (P->E2 != P->Efinal) {
        memcpy(P->Efinal, P->E2, P->Nx * P->Ny * sizeof(floatcomplex));
    }
    }

    // 物理スケーリング時 : 出力パワー P_out = ∫∫|E_end|^2 dA [W] を記録する
    if (physcale) {
        double rawpow = 0;
        for (long i = 0; i < (long)P->Nx * P->Ny; i++) {
            const floatcomplex e = P->Efinal[i];
            rawpow += ((double)CREALF(e) * CREALF(e)) + ((double)CIMAGF(e) * CIMAGF(e));
            if (fullvec) {
                const floatcomplex ey = EfinalY[i];
                rawpow += ((double)CREALF(ey) * CREALF(ey)) + ((double)CIMAGF(ey) * CIMAGF(ey));
            }
        }
        sweepPout[isweep] = rawpow * Dx * Dy;
        sprintf(str, "ONN: P_in=%g W -> P_out=%g W (T=%g)",
                sweepPin[isweep], sweepPout[isweep],
                (sweepPin[isweep] > 0) ? (sweepPout[isweep] / sweepPin[isweep]) : 0);
        if (io) {
            fprintf(fp, "%s\n", str);
            fflush(fp);
        }
        fprintf(stdout, "%s\n", str);
    }

    }  // 掃引ループ (isweep) 終了

    // この波長の透過率 T = 出力パワー / 入力パワー (同一単位の生の |E|^2 和で算出)
    {
        double poutRaw = 0;
        for (long i = 0; i < (long)P->Nx * P->Ny; i++) {
            const floatcomplex e = P->Efinal[i];
            poutRaw += ((double)CREALF(e) * CREALF(e)) + ((double)CIMAGF(e) * CIMAGF(e));
            if (fullvec) {
                const floatcomplex ey = EfinalY[i];
                poutRaw += ((double)CREALF(ey) * CREALF(ey)) + ((double)CIMAGF(ey) * CIMAGF(ey));
            }
        }
        wlTrans[iwl] = (pinRaw > 0) ? (poutRaw / pinRaw) : 0;
        if (BPM.wlsweep) {
            sprintf(str, "wlsweep : lambda = %.6e [m] -> T = %.6f", lambda, wlTrans[iwl]);
            if (io) fprintf(fp, "%s\n", str);
            fprintf(stdout, "%s\n", str);
        }
    }

    }  // 波長掃引ループ (iwl) 終了

    // HDF5ファイルの作成 (波長掃引時は最終波長の結果を格納する)
    file_id = H5Fcreate(FILE_NAME, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (file_id < 0) {
        fprintf(stdout, "*** file %s open error.\n", FILE_NAME);
        if (io) fprintf(fp, "*** file %s open error.\n", FILE_NAME);
        exit(1);
    }

    // ルート属性 : このファイルが BPM (定常解法) の出力であり、
    // 系列の独立変数が時間ではなく z であることを最初に宣言する。
    // ファイル名 time_series_data.h5 は OpenFDTD 由来の名残であり、
    // /metadata/Ntime は 1 固定・/metadata/time は 1 点しか無い。
    // 読み手 (GUI・汎用ビューア) はこの属性を見て軸を決められる。
    {
        hid_t root_id = H5Gopen(file_id, "/", H5P_DEFAULT);
        h5AttrStr(root_id, "solver", "OpenBPM (beam propagation method)");
        h5AttrStr(root_id, "domain", "steady-state (single frequency, no time axis)");
        h5AttrStr(root_id, "marching_axis", "z");
        h5AttrStr(root_id, "marching_axis_values", "/trace/z");
        h5AttrLong(root_id, "marching_steps", (long)ntr);
        h5AttrLong(root_id, "time_dependent", 0);
        H5Gclose(root_id);
    }

    // 波長スペクトル (透過率) の CSV 出力
    if (BPM.wlsweep) {
        FILE *fspec = fopen(FN_spectrum, "w");
        if (fspec != NULL) {
            fprintf(fspec, "lambda_m,frequency_Hz,transmission\n");
            for (int n = 0; n < nwl; n++) {
                fprintf(fspec, "%.6e,%.6e,%.6e\n", wlLambda[n],
                        SPEED_OF_LIGHT / wlLambda[n], wlTrans[n]);
            }
            fclose(fspec);
            sprintf(str, "wlsweep : spectrum -> %s (%d points)", FN_spectrum, nwl);
            if (io) fprintf(fp, "%s\n", str);
            fprintf(stdout, "%s\n", str);
        }
    }

    // 光活性化関数曲線 P_out(P_in) の CSV 出力
    // (小パワーで線形透過、大パワーで TPA 飽和 -> ReLU 相当の応答曲線)
    if (sweep) {
        FILE *fcsv = fopen(FN_activation, "w");
        if (fcsv != NULL) {
            fprintf(fcsv, "P_in_W,P_out_W,transmission\n");
            for (int n = 0; n < nsweep; n++) {
                fprintf(fcsv, "%.6e,%.6e,%.6e\n", sweepPin[n], sweepPout[n],
                        (sweepPin[n] > 0) ? (sweepPout[n] / sweepPin[n]) : 0);
            }
            fclose(fcsv);
            sprintf(str, "ONN: activation curve -> %s (%d points)", FN_activation, nsweep);
            if (io) fprintf(fp, "%s\n", str);
            fprintf(stdout, "%s\n", str);
        }
    }


    // モード結合率の要約 : 出口断面 (z = z_end) での各モードとの重なりをログへ。
    // GUI/CI から「基本モードにどれだけ残ったか」を HDF5 を開かずに確認できる。
    if (trOverlap && (ntr > 0)) {
        for (int m = 0; m < nModesFound; m++) {
            sprintf(str, "modes : overlap eta_%d = %.6f (z = z_end)",
                    m + 1, trOverlap[((size_t)m * ntr) + (ntr - 1)]);
            if (io) fprintf(fp, "%s\n", str);
            fprintf(stdout, "%s\n", str);
            if (BPM.pol && (pinRaw > 0)) {
                sprintf(str, "modes : P_%d / P_in = %.6f (z = z_end, P = integral of |E|^2)",
                        m + 1, trModal[((size_t)m * ntr) + (ntr - 1)] / (pinRaw * Dx * Dy));
                if (io) fprintf(fp, "%s\n", str);
                fprintf(stdout, "%s\n", str);
            }
        }
    }
    // result
    if (io) {
        sprintf(str, "    --- propagated %ld steps, output power = %.6e ---",
                (long)(P->iz_end - P->iz_start), P->precisePower);
        fprintf(fp,     "%s\n", str);
        fprintf(stdout, "%s\n", str);
        if (!std::isfinite(P->precisePower)) {
            sprintf(str, "*** warning : the output power is not finite. The field has diverged or the input is invalid.");
            fprintf(fp,     "%s\n", str);
            fprintf(stdout, "%s\n", str);
            }
            else if ((bpmGrow.excess > 1) && !bpmHasGain(n_mat)) {
                sprintf(str, "*** warning : the power grew to %.3g times the input although the structure has no gain."
                             " This is a numerical instability and the result is not valid.%s", bpmGrow.ratio,
                        BPM.pol ? " Use evdamp with wideangle = 0 or 2." : ((BPM.wideangle == 1) ? " Use wideangle = 0 or 2." : ""));
                fprintf(fp,     "%s\n", str);
                fprintf(stdout, "%s\n", str);
            }
            fflush(fp);
            fflush(stdout);
    }

    // time steps
    Ntime = 1;

    // 結果 (最終電界・屈折率分布) の書き込み
    {
        hid_t field_group_id = H5Gcreate(file_id, "/field", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        hsize_t field_dims[2] = {(hsize_t)P->Ny, (hsize_t)P->Nx};
        float *tmp = (float *)malloc(P->Nx * P->Ny * sizeof(float));
        struct {
            const char *name;
            floatcomplex *data;
            int imagpart;
        } field_data[] = {
            {"Efinal_r", P->Efinal, 0},
            {"Efinal_i", P->Efinal, 1},
            {"n_out_r",  P->n_out,  0},
            {"n_out_i",  P->n_out,  1}
        };
        const char *field_label[] = {
            "final electric field (real part)",
            "final electric field (imaginary part)",
            "refractive index at output plane (real part)",
            "refractive index at output plane (imaginary part)"
        };
        // 完全ベクトル時のみ Ey 成分 (Efinal_y_r / Efinal_y_i) を追加で書く。
        // Efinal_r / Efinal_i はこのとき Ex 成分を表す
        const size_t nField = sizeof(field_data) / sizeof(field_data[0]);
        for (size_t n = 0; n < nField + (fullvec ? 2 : 0); n++) {
            if (n >= nField) {
                const int im = (int)(n - nField);
                for (long i = 0; i < P->Nx * P->Ny; i++) {
                    tmp[i] = im ? CIMAGF(EfinalY[i]) : CREALF(EfinalY[i]);
                }
                dataspace_id = H5Screate_simple(2, field_dims, NULL);
                dataset_id = H5Dcreate(field_group_id, im ? "Efinal_y_i" : "Efinal_y_r",
                                       H5T_NATIVE_FLOAT, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
                status = H5Dwrite(dataset_id, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, tmp);
                h5Annotate(dataset_id, im ? "final electric field Ey (imaginary part, full-vector)"
                                          : "final electric field Ey (real part, full-vector)",
                           unitE, "y,x", "/metadata/Yc /metadata/Xc");
                H5Dclose(dataset_id);
                H5Sclose(dataspace_id);
                continue;
            }
            for (long i = 0; i < P->Nx * P->Ny; i++) {
                tmp[i] = field_data[n].imagpart ? CIMAGF(field_data[n].data[i])
                                                : CREALF(field_data[n].data[i]);
            }
            dataspace_id = H5Screate_simple(2, field_dims, NULL);
            dataset_id = H5Dcreate(field_group_id, field_data[n].name, H5T_NATIVE_FLOAT, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
            status = H5Dwrite(dataset_id, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, tmp);
            h5Annotate(dataset_id, field_label[n], (n < 2) ? unitE : "1",
                       "y,x", "/metadata/Yc /metadata/Xc");
            H5Dclose(dataset_id);
            H5Sclose(dataspace_id);
        }
        free(tmp);

        // 伝搬マップ |E(x, y=Ny/2, z)|^2 の書き込み
        {
            hsize_t ixz_dims[2] = {(hsize_t)(P->iz_end - P->iz_start), (hsize_t)P->Nx};
            dataspace_id = H5Screate_simple(2, ixz_dims, NULL);
            dataset_id = H5Dcreate(field_group_id, "Ixz", H5T_NATIVE_FLOAT, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
            status = H5Dwrite(dataset_id, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, Ixz);
            h5Annotate(dataset_id, BPM.symy ? "propagation map |E(x, y=0, z)|^2 (next to the mirror plane)"
                            : "propagation map |E(x, y=Ny/2, z)|^2", unitI,
                       "z,x", "/trace/z /metadata/Xc");
            H5Dclose(dataset_id);
            H5Sclose(dataspace_id);
        }

        // 伝搬マップ |E(x=Nx/2, y, z)|^2 の書き込み (Ixz の y 版)
        {
            hsize_t iyz_dims[2] = {(hsize_t)ntr, (hsize_t)P->Ny};
            dataspace_id = H5Screate_simple(2, iyz_dims, NULL);
            dataset_id = H5Dcreate(field_group_id, "Iyz", H5T_NATIVE_FLOAT, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
            status = H5Dwrite(dataset_id, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, Iyz);
            h5Annotate(dataset_id, BPM.symx ? "propagation map |E(x=0, y, z)|^2 (next to the mirror plane)"
                            : "propagation map |E(x=Nx/2, y, z)|^2", unitI,
                       "z,y", "/trace/z /metadata/Yc");
            H5Dclose(dataset_id);
            H5Sclose(dataspace_id);
        }

        // スナップショット |E(x,y)|^2 (nframes x Ny x Nx) の書き込み
        if (Frames) {
            hsize_t fr_dims[3] = {(hsize_t)nframes, (hsize_t)P->Ny, (hsize_t)P->Nx};
            dataspace_id = H5Screate_simple(3, fr_dims, NULL);
            dataset_id = H5Dcreate(field_group_id, "frames", H5T_NATIVE_FLOAT, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
            status = H5Dwrite(dataset_id, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, Frames);
            h5Annotate(dataset_id, "snapshot |E(x,y)|^2 along z", unitI,
                       "frame,y,x", "/field/frames_z /metadata/Yc /metadata/Xc");
            h5AttrLong(dataset_id, "frame_interval_steps", (long)frameInterval);
            H5Dclose(dataset_id);
            H5Sclose(dataspace_id);
            // 各フレームの z 位置 : 読み手が interval と dz から再計算せずに済むよう
            // 座標配列として明示的に書き出す (frames[f] は z = frames_z[f] の断面)
            {
                double *fz = (double *)malloc((size_t)nframes * sizeof(double));
                for (long f = 0; f < nframes; f++) {
                    const long t = f * frameInterval;
                    fz[f] = trZ[(t < ntr) ? t : (ntr - 1)];
                }
                hsize_t fz_dims[1] = {(hsize_t)nframes};
                dataspace_id = H5Screate_simple(1, fz_dims, NULL);
                dataset_id = H5Dcreate(field_group_id, "frames_z", H5T_NATIVE_DOUBLE, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
                status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, fz);
                h5Annotate(dataset_id, "z position of each snapshot frame", "m",
                           "frame", NULL);
                H5Dclose(dataset_id);
                H5Sclose(dataspace_id);
                free(fz);
            }
            // 複素電界 (位相表示用)
            if (framesCplx) {
                const char *cn[2] = {"frames_r", "frames_i"};
                float *cd[2] = {FramesR, FramesI};
                for (int c = 0; c < 2; c++) {
                    dataspace_id = H5Screate_simple(3, fr_dims, NULL);
                    dataset_id = H5Dcreate(field_group_id, cn[c], H5T_NATIVE_FLOAT, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
                    status = H5Dwrite(dataset_id, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, cd[c]);
                    h5Annotate(dataset_id,
                               (c == 0) ? "snapshot E(x,y) along z (real part)"
                                        : "snapshot E(x,y) along z (imaginary part)",
                               unitE, "frame,y,x", "/field/frames_z /metadata/Yc /metadata/Xc");
                    H5Dclose(dataset_id);
                    H5Sclose(dataspace_id);
                }
            }
        }
        H5Gclose(field_group_id);
    }

    // z ごとのスカラー推移 (/trace) の書き込み : GUI での伝搬グラフ表示用
    // すべて長さ ntr (= 伝搬ステップ数) の 1 次元配列で、trace[t] は
    // z = trace/z[t] における値 (t 番目のステップ実行後の断面)
    {
        hid_t trace_group_id = H5Gcreate(file_id, "/trace", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        struct {
            const char *name;
            const double *data;
            const char *label;
            const char *units;
        } trace_data[] = {
            {"z",          trZ,      "cross-section position along the propagation axis", "m"},
            {"power",      trPower,  "cross-section power (W when tpa/powersweep is used)", unitP},
            {"peak",       trPeak,   "peak intensity |E|^2",                    unitI},
            {"centroid_x", trCx,     "intensity centroid x",                    "m"},
            {"centroid_y", trCy,     "intensity centroid y",                    "m"},
            {"width_x",    trWx,     "beam width 2*sigma along x",              "m"},
            {"width_y",    trWy,     "beam width 2*sigma along y",              "m"}
        };
        // このグループが「z を独立変数とする系列」であることを宣言する。
        // BPM は定常解法で時間軸を持たない (FDTD の時間軸に相当するのが z)。
        h5AttrStr(trace_group_id, "description",
                  "series along the propagation axis (BPM has no time axis)");
        h5AttrStr(trace_group_id, "axis", "z");
        h5AttrStr(trace_group_id, "axis_values", "/trace/z");
        h5AttrLong(trace_group_id, "npoints", (long)ntr);
        hsize_t tr_dims[1] = {(hsize_t)ntr};
        for (size_t n = 0; n < sizeof(trace_data) / sizeof(trace_data[0]); n++) {
            dataspace_id = H5Screate_simple(1, tr_dims, NULL);
            dataset_id = H5Dcreate(trace_group_id, trace_data[n].name, H5T_NATIVE_DOUBLE, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
            status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, trace_data[n].data);
            h5Annotate(dataset_id, trace_data[n].label, trace_data[n].units,
                       "z", "/trace/z");
            H5Dclose(dataset_id);
            H5Sclose(dataspace_id);
        }
        // モード結合率 (nModesFound x ntr) : overlap[m][t] は z = z[t] における
        // モード m+1 との重なり。/modes/neff と同じモード順序。
        if (trOverlap && (nModesFound > 0)) {
            hsize_t ov_dims[2] = {(hsize_t)nModesFound, (hsize_t)ntr};
            dataspace_id = H5Screate_simple(2, ov_dims, NULL);
            dataset_id = H5Dcreate(trace_group_id, "overlap", H5T_NATIVE_DOUBLE, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
            status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, trOverlap);
            h5Annotate(dataset_id, "overlap with each guided mode (power fraction for scalar modes)", "1",
                       "mode,z", "/modes/neff /trace/z");
            H5Dclose(dataset_id);
            // 各モードが運ぶ電力。無損失で z に一様な導波路では、放射や他のモードが混ざっていても一定
            dataset_id = H5Dcreate(trace_group_id, "modal_power", H5T_NATIVE_DOUBLE, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
            status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, trModal);
            h5Annotate(dataset_id, "power carried by each guided mode (same units as /trace/power)", unitP,
                       "mode,z", "/modes/neff /trace/z");
            H5Dclose(dataset_id);
            H5Sclose(dataspace_id);
        }
        H5Gclose(trace_group_id);
    }

    // モード解析結果 (/modes) の書き込み : mode<i> (nModesFound x Ny x Nx) と neff
    if (nModesFound > 0) {
        hid_t modes_group_id = H5Gcreate(file_id, "/modes", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        const long NN2 = (long)P->Nx * P->Ny;
        float *tmp = (float *)malloc((size_t)NN2 * sizeof(float));
        char dsname[32];
        for (int m = 0; m < nModesFound; m++) {
            // モードは実数 (無損失断面) だが規約に合わせ実部を格納する
            // 完全ベクトルでは mode<i> が Ex、mode<i>_y が Ey
            for (int c = 0; c < ncomp; c++) {
            for (long i = 0; i < NN2; i++) {
                tmp[i] = (float)modeFields[(((size_t)m * ncomp) + c) * NN2 + i].real();
                }
                if (yee) {   // 鏡像面の重みを戻し、セル中心の値にする
                    for (long i = 0; hasSym && (i < NN2); i++) tmp[i] /= (float)yee_weight(Nx, Ny, (c * NN2) + i, symxE, symyE);
                    yee_to_cells(Nx, Ny, (c == 0) ? 1 : Nx, tmp);
                }
            hsize_t mdims[2] = {(hsize_t)P->Ny, (hsize_t)P->Nx};
            sprintf(dsname, (c == 0) ? "mode%d" : "mode%d_y", m + 1);
            dataspace_id = H5Screate_simple(2, mdims, NULL);
            dataset_id = H5Dcreate(modes_group_id, dsname, H5T_NATIVE_FLOAT, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
            status = H5Dwrite(dataset_id, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, tmp);
            h5Annotate(dataset_id, (c == 0) ? "guided mode field" : "guided mode field Ey",
                       "1", "y,x", "/metadata/Yc /metadata/Xc");
            H5Dclose(dataset_id);
            H5Sclose(dataspace_id);
            }
        }
        free(tmp);
        {
            hsize_t ndims[1] = {(hsize_t)nModesFound};
            dataspace_id = H5Screate_simple(1, ndims, NULL);
            dataset_id = H5Dcreate(modes_group_id, "neff", H5T_NATIVE_DOUBLE, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
            status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, modeNeff);
            h5Annotate(dataset_id, "effective index of each guided mode", "1", "mode", NULL);
            H5Dclose(dataset_id);
            H5Sclose(dataspace_id);
        }
        H5Gclose(modes_group_id);
    }

    // メタデータの作成
    hid_t metadata_group_id = H5Gcreate(file_id, "/metadata", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

    // 時間に関するメタデータの書き込み(収束条件で終了時の対応)
    //int maxIter = MIN(Solver.maxiter, Ntime);
    //int maxNOut = MIN(Solver.nout, Niter);
    //double time_metadata[1] = {maxIter * Dt};
    double time_metadata[1] = {Solver.maxiter * Dt};
    //dataspace_id = H5Screate_simple(1, count, NULL);
    hsize_t time_count[1] = {1};
    dataspace_id = H5Screate_simple(1, time_count, NULL);
    dataset_id = H5Dcreate(metadata_group_id, "time", H5T_NATIVE_DOUBLE, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, time_metadata);
    H5Dclose(dataset_id);
    H5Sclose(dataspace_id);

    // グリッドに関するメタデータの書き込み
    //double grid_metadata[3] = {Dx, Dy, Dz};
    //hsize_t grid_count[1] = {3};
    //dataspace_id = H5Screate_simple(1, grid_count, NULL);
    //dataset_id = H5Dcreate(metadata_group_id, "grid", H5T_NATIVE_DOUBLE, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    //status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, grid_metadata);
    //H5Dclose(dataset_id);
    //H5Sclose(dataspace_id);

    // その他のメタデータの書き込み
/*
    // title, dt, source, fPlanewave, z0, Ni, Nj, Nk, N0, NN
    const char *title = Title;
    dataspace_id = H5Screate(H5S_SCALAR);
    dataset_id = H5Dcreate(metadata_group_id, "title", H5T_C_S1, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    status = H5Dwrite(dataset_id, H5T_C_S1, H5S_ALL, H5S_ALL, H5P_DEFAULT, title);
    H5Dclose(dataset_id);
    H5Sclose(dataspace_id);

    // 平面波が伝わるときのインピーダンスの値
    //double metadata_values[8] = {Dt, Planewave.z0, Ni, Nj, Nk, N0, NN};
    double metadata_values[8] = {Dt, 0.0, Ni, Nj, Nk, N0, NN};
    hsize_t metadata_count[1] = {8};
    dataspace_id = H5Screate_simple(1, metadata_count, NULL);
    dataset_id = H5Dcreate(metadata_group_id, "metadata_values", H5T_NATIVE_DOUBLE, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, metadata_values);
    H5Dclose(dataset_id);
    H5Sclose(dataspace_id);

    // 配列に関するメタデータの書き込み (Xn, Yn, Zn, Freq1, Freq2)
    hsize_t array_count[1];
    double *arrays[] = {Xn, Yn, Zn, Freq1, Freq2};
    const char *array_names[] = {"Xn", "Yn", "Zn", "Freq1", "Freq2"};
    size_t array_sizes[] = {Nx + 1, Ny + 1, Nz + 1, NFreq1, NFreq2};

    for (int i = 0; i < 5; i++) {
        array_count[0] = array_sizes[i];
        dataspace_id = H5Screate_simple(1, array_count, NULL);
        dataset_id = H5Dcreate(metadata_group_id, array_names[i], H5T_NATIVE_DOUBLE, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, arrays[i]);
        H5Dclose(dataset_id);
        H5Sclose(dataspace_id);
    }
*/
    // Title
    hsize_t title_dims[1] = {256};
    dataspace_id = H5Screate_simple(1, title_dims, NULL);
    dataset_id = H5Dcreate(metadata_group_id, "Title", H5T_NATIVE_CHAR, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    status = H5Dwrite(dataset_id, H5T_NATIVE_CHAR, H5S_ALL, H5S_ALL, H5P_DEFAULT, Title);
    H5Dclose(dataset_id);
    H5Sclose(dataspace_id);

    // 各種整数型メタデータの書き込み
    struct {
        const char *name;
        void *value;
        hid_t type;
    } metadata[] = {
        {"Nx", &Nx, H5T_NATIVE_INT},
        {"Ny", &Ny, H5T_NATIVE_INT},
        {"Nz", &Nz, H5T_NATIVE_INT},
        {"Ni", &Ni, H5T_NATIVE_INT},
        {"Nj", &Nj, H5T_NATIVE_INT},
        {"Nk", &Nk, H5T_NATIVE_INT},
        {"N0", &N0, H5T_NATIVE_INT},
        {"NN", &NN, H5T_NATIVE_INT64},
        {"NFreq1", &NFreq1, H5T_NATIVE_INT},
        {"NFreq2", &NFreq2, H5T_NATIVE_INT},
        {"NFeed", &NFeed, H5T_NATIVE_INT},
        {"NPoint", &NPoint, H5T_NATIVE_INT},
        {"Niter", &Niter, H5T_NATIVE_INT},
        {"Ntime", &Ntime, H5T_NATIVE_INT},
        {"Solver_maxiter", &Solver.maxiter, H5T_NATIVE_INT},
        {"Solver_nout", &Solver.nout, H5T_NATIVE_INT},
        {"NGline", &NGline, H5T_NATIVE_INT},
        {"IPlanewave", &IPlanewave, H5T_NATIVE_INT}
    };

    for (int i = 0; i < sizeof(metadata) / sizeof(metadata[0]); i++) {
        dataspace_id = H5Screate(H5S_SCALAR);
        dataset_id = H5Dcreate(metadata_group_id, metadata[i].name, metadata[i].type, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        status = H5Dwrite(dataset_id, metadata[i].type, H5S_ALL, H5S_ALL, H5P_DEFAULT, metadata[i].value);
        H5Dclose(dataset_id);
        H5Sclose(dataspace_id);
    }

    // Dtの書き込み
    dataspace_id = H5Screate(H5S_SCALAR);
    dataset_id = H5Dcreate(metadata_group_id, "Dt", H5T_NATIVE_DOUBLE, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &Dt);
    H5Dclose(dataset_id);
    H5Sclose(dataspace_id);

    // BPM パラメータの書き込み
    {
        const double n_0_d = P->n_0;
        const double power_in = pinRaw * Dx * Dy;   // 入射電力 (z = 始端)。/trace/power と同じ定義
        const double frame_interval_d = frameInterval;
        struct {
            const char *name;
            const double *value;
        } bpm_metadata[] = {
            {"lambda",  &lambda},
            {"n_0",     &n_0_d},
            {"power_in", &power_in},
            {"beam_w0", &w0},
            {"beam_x0", &xc0},
            {"beam_y0", &yc0},
            {"frame_interval", &frame_interval_d},
            {"grid_dx", &Dx},
            {"grid_dy", &Dy},
            {"grid_dz", &Dz},
            // モード励振 (launch = mode) 時の実効屈折率。ガウシアン励振では 0
            {"mode_neff", &mode_neff}
        };
        for (size_t i = 0; i < sizeof(bpm_metadata) / sizeof(bpm_metadata[0]); i++) {
            dataspace_id = H5Screate(H5S_SCALAR);
            dataset_id = H5Dcreate(metadata_group_id, bpm_metadata[i].name, H5T_NATIVE_DOUBLE, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
            status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, bpm_metadata[i].value);
            H5Dclose(dataset_id);
            H5Sclose(dataspace_id);
        }
    }

    // Planewaveの書き込み
    dataspace_id = H5Screate(H5S_SCALAR);
    dataset_id = H5Dcreate(metadata_group_id, "Planewave", H5T_NATIVE_DOUBLE, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &Planewave);
    H5Dclose(dataset_id);
    H5Sclose(dataspace_id);

    // 配列データの書き込み
    struct {
        const char *name;
        double *data;
        size_t size;
    } arrays[] = {
        {"Xn", Xn, (size_t)(Nx + 1)},
        {"Yn", Yn, (size_t)(Ny + 1)},
        {"Zn", Zn, (size_t)(Nz + 1)},
        {"Xc", Xc, (size_t)Nx},
        {"Yc", Yc, (size_t)Ny},
        {"Zc", Zc, (size_t)Nz},
        {"Eiter", Eiter, (size_t)Niter},
        {"Hiter", Hiter, (size_t)Niter},
        {"VFeed", VFeed, (size_t)(NFeed * (Solver.maxiter + 1))},
        {"IFeed", IFeed, (size_t)(NFeed * (Solver.maxiter + 1))},
        {"VPoint", VPoint, (size_t)(NPoint * (Solver.maxiter + 1))},
        {"Freq1", Freq1, (size_t)NFreq1},
        {"Freq2", Freq2, (size_t)NFreq2},
        //{"Gline", Gline, NGline * 2 * 3}
        {"Gline", reinterpret_cast<double*>(Gline), (size_t)(NGline * 2 * 3)}
    };

    for (size_t i = 0; i < sizeof(arrays) / sizeof(arrays[0]); i++) {
        if ((arrays[i].size == 0) || (arrays[i].data == NULL)) continue;
        hsize_t array_dims[1] = {arrays[i].size};
        dataspace_id = H5Screate_simple(1, array_dims, NULL);
        dataset_id = H5Dcreate(metadata_group_id, arrays[i].name, H5T_NATIVE_DOUBLE, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        status = H5Dwrite(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, arrays[i].data);
        H5Dclose(dataset_id);
        H5Sclose(dataspace_id);
    }
    
    // NSurfaceデータの書き込み
    dataspace_id = H5Screate(H5S_SCALAR);
    dataset_id = H5Dcreate(metadata_group_id, "NSurface", H5T_NATIVE_INT, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    status = H5Dwrite(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &NSurface);
    H5Dclose(dataset_id);
    H5Sclose(dataspace_id);

    // Surfaceデータの書き込み
    // surface_t構造体に対応する複合データ型を定義
    hid_t memtype = H5Tcreate(H5T_COMPOUND, sizeof(surface_t));
    H5Tinsert(memtype, "nx", HOFFSET(surface_t, nx), H5T_NATIVE_DOUBLE);
    H5Tinsert(memtype, "ny", HOFFSET(surface_t, ny), H5T_NATIVE_DOUBLE);
    H5Tinsert(memtype, "nz", HOFFSET(surface_t, nz), H5T_NATIVE_DOUBLE);
    H5Tinsert(memtype, "x", HOFFSET(surface_t, x), H5T_NATIVE_DOUBLE);
    H5Tinsert(memtype, "y", HOFFSET(surface_t, y), H5T_NATIVE_DOUBLE);
    H5Tinsert(memtype, "z", HOFFSET(surface_t, z), H5T_NATIVE_DOUBLE);
    H5Tinsert(memtype, "ds", HOFFSET(surface_t, ds), H5T_NATIVE_DOUBLE);

    if ((NSurface > 0) && (Surface != NULL)) {
        hsize_t surface_dims[1] = {(hsize_t)NSurface};
        dataspace_id = H5Screate_simple(1, surface_dims, NULL);
        dataset_id = H5Dcreate(metadata_group_id, "Surface", memtype, dataspace_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        status = H5Dwrite(dataset_id, memtype, H5S_ALL, H5S_ALL, H5P_DEFAULT, Surface);
        H5Dclose(dataset_id);
        H5Sclose(dataspace_id);
    }
    H5Tclose(memtype);

    // メタデータグループのクローズ
    H5Gclose(metadata_group_id);

    status = H5Fclose(file_id);
    if (status < 0) {   // ディスクの空き不足など。壊れたファイルを正常終了と見せない
        fprintf(stdout, "*** file %s write error.\n", FILE_NAME);
        if (io) fprintf(fp, "*** file %s write error.\n", FILE_NAME);
        exit(1);
    }

    // free
    // swapEPointers でポインタが入れ替わるため、重複を除外して解放する
    {
        floatcomplex *bufs[] = {E_in, E_buf, P->E1, P->E2, P->Efinal};
        const int nbuf = sizeof(bufs) / sizeof(bufs[0]);
        for (int i = 0; i < nbuf; i++) {
            int duplicated = 0;
            for (int j = 0; j < i; j++) {
                if (bufs[j] == bufs[i]) {
                    duplicated = 1;
                    break;
                }
            }
            if (!duplicated && (bufs[i] != NULL)) free(bufs[i]);
        }
    }
    free(P->n_out);
    free(P->n_in);
    free(P->multiplier);
    free(P->b);
    if (P->pmlxm != NULL) free(P->pmlxm);
    if (P->pmlxp != NULL) free(P->pmlxp);
    if (P->pmlym != NULL) free(P->pmlym);
    if (P->pmlyp != NULL) free(P->pmlyp);
    free(P->pmlxw);
    free(P->pmlxr);
    free(P->pmlyw);
    free(P->pmlyr);
    if (pmlgxm != NULL) { delete[] pmlgxm; delete[] pmlgxp; delete[] pmlgym; delete[] pmlgyp; }
    free(wlLambda);
    free(wlTrans);
    free(n_mat);
    free(tpa_mat);
    free(betaSlice);
    free(bpmNIn);
    free(bpmNZ);
    free(bpmIdZ);
    if (ripN != NULL) { free(ripN); ripN = NULL; ripNz = 0; }
    if (E0 != NULL) free(E0);
    if (E1y != NULL) free(E1y);
    if (E0y != NULL) free(E0y);
    if (EfinalY != NULL) free(EfinalY);
    if (sweepPin != NULL) free(sweepPin);
    if (sweepPout != NULL) free(sweepPout);
    free(Ixz);
    free(Iyz);
    free(trZ); free(trPower); free(trPeak);
    free(trCx); free(trCy); free(trWx); free(trWy);
    if (trOverlap) free(trOverlap);
    if (trModal) free(trModal);
    if (Frames) free(Frames);
    if (FramesR) free(FramesR);
    if (FramesI) free(FramesI);
    if (modeFields) delete[] modeFields;
    if (modeLeft) delete[] modeLeft;
    if (modeNeff) delete[] modeNeff;

    return;
}

