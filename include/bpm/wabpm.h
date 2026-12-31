#ifndef _WABPM_H_
#define _WABPM_H_

// 一般化 BPM 伝搬エンジン (広角 Pade(1,1) / 半ベクトル対応)
//
// (1 + d+ * P) E^{n+1} = (1 + d- * P) E^n,  P = Lx + Ly + k0^2(n^2 - n0^2)
//   近軸       : d± = ±i dz/(4 k0 n0)
//   Pade(1,1)  : d± = (1 ± i k0 n0 dz)/(4 k0^2 n0^2)
// を Peaceman-Rachford 型 ADI (x/y 分離, 屈折率項は半分ずつ) で解く。
// 偏波方向の x (または y) 微分は Stern の半ベクトル差分
// d/dx[(1/n^2) d(n^2 E)/dx] を用いる (界面での n^2 E 連続を反映)。

#ifdef __cplusplus

#include <complex>

struct wabpm_params {
	int    Nx, Ny;       // 格子数
	double dx, dy, dz;   // 格子幅 [m]
	double k0;           // 真空波数 [1/m]
	double n0;           // 参照屈折率
	int    wideangle;    // 0 = 近軸, 1 = Pade(1,1) の ADI 分離, 2 = Pade(1,1) を分離せずに解く
	int    pol;          // 0 = スカラー, 1 = x 偏波 (半ベクトル), 2 = y 偏波,
	                     // 3 = 完全ベクトル (WABPM_POL_FULL, wabpm_fv_* で使用)
	// 対称境界 : インデックス 0 の手前 (半セル外) に鏡像面を置く
	//   0 = なし (Dirichlet), 1 = 対称 (E[-1] = E[0]), 2 = 反対称 (E[-1] = -E[0])
	int    symx;         // x 方向 (ix = 0 側)
	int    symy;         // y 方向 (iy = 0 側)
	// PML (複素座標伸長) : 面ごとの伸長係数の逆数。NULL なら PML 無効。
	//   s(x) = 1 - i*sigma(x) に対し
	//   gxm[ix] = 1/(s(Xc[ix]) * s(Xn[ix]))    (ix-1 側の面)
	//   gxp[ix] = 1/(s(Xc[ix]) * s(Xn[ix+1]))  (ix+1 側の面)
	// 横方向ラプラシアンの各面の項にこれを掛けると、PML 層内で外向き波が
	// exp(-|kx| * sigma * 距離) で減衰し、境界反射が抑えられる。
	const std::complex<double> *gxm = nullptr;
	const std::complex<double> *gxp = nullptr;
	const std::complex<double> *gym = nullptr;
	const std::complex<double> *gyp = nullptr;
	// エバネッセント成分の減衰係数 β (無次元, 0 = なし)。bpm/wabpm.cpp の step_coef 参照
	double damp = 0;
	// 1 = Ex, Ey を半セルずらした格子 (Yee 格子) に置く。偏波方向の差分を使う成分だけに効く
	// (pol = 0 では無効)。Ex[ix] は x = Xn[ix], Ey[iy] は y = Yn[iy] の面の上の値になる。
	// n2 は従来どおりセル中心の値を渡す (bpm/wabpm.cpp の stencil_yee 参照)
	int yee = 0;
};

// 1 ステップ伝搬 (E, n2 は Nx*Ny, 行優先 [iy*Nx+ix])
// n2 は複素比誘電率 (= 複素屈折率の2乗, 損失は負の虚部)
// 戻り値 : wideangle = 2 では反復回数 (収束しなかった場合は負)。それ以外は常に 1
int wabpm_step(const wabpm_params *W, std::complex<double> *E, const std::complex<double> *n2);

// 虚軸伝搬 1 ステップ (後退オイラー) : (1 - a P) E' = E, a = dz/(4 k0 n0)。
// P の固有値が大きい (実効屈折率が高い) モードほど利得が大きい。モードソルバ (bpm/vmodes.cpp) の前処理に使う
void wabpm_imagdist_step_be(const wabpm_params *W, std::complex<double> *E, const std::complex<double> *n2);

// ヘルムホルツ演算子 P = Lx + Ly + k0^2(n^2 - n0^2) の適用 (Rayleigh 商用)
void wabpm_apply_P(const wabpm_params *W, const std::complex<double> *E,
                   const std::complex<double> *n2, std::complex<double> *out);

// 導波判定のしきい値 (= クラッドの Re(n^2)。向かい合う 2 辺では大きい方、x 方向と y 方向では小さい方)。
// モードソルバが内部で使う値と同じ。呼び出し側で「導波構造があるか」を事前に判定できる (bpm/vmodes.cpp)
double wabpm_guided_threshold(const wabpm_params *W, const std::complex<double> *n2);

// ---------------------------------------------------------------
// 完全ベクトル BPM (Ex, Ey を交差項 Pxy / Pyx で結合して同時に伝搬する)
//   対角ブロックは半ベクトル (Ex : x 方向 Stern, Ey : y 方向 Stern) と同じ。
//   交差項は不動点反復で陰的に扱う (bpm/wabpm.cpp の説明参照)。
//   対称境界 (symx/symy) は Ex のパリティで指定する。Ey は自動的に逆のパリティになる。
//   戻り値 : 不動点反復の回数 (収束しなかった場合は負)
// ---------------------------------------------------------------
#define WABPM_POL_FULL 3
// 対称境界のパリティを反転する (1 = 対称 <-> 2 = 反対称, 0 = なしはそのまま)。
// 交差項は x, y の 1 階微分を 1 つずつ含むので、鏡像面について Ex と Ey は必ず逆のパリティになる
static inline int wabpm_flip_sym(int sym) { return sym ? (3 - sym) : 0; }
int wabpm_fv_step(const wabpm_params *W, std::complex<double> *Ex, std::complex<double> *Ey,
                  const std::complex<double> *n2);
// 完全ベクトル演算子の適用 (Rayleigh 商用)
void wabpm_fv_apply_P(const wabpm_params *W, const std::complex<double> *Ex,
                      const std::complex<double> *Ey, const std::complex<double> *n2,
                      std::complex<double> *outx, std::complex<double> *outy);
// 縮退とみなす neff^2 の差。モードの向きを揃える側と、2 偏波を合成する側で同じ値を使う
#define WABPM_DEGENERATE 1e-7
static inline int wabpm_is_degenerate(double neff1, double neff2)
{
	const double d = (neff1 * neff1) - (neff2 * neff2);
	return (d < WABPM_DEGENERATE) && (d > -WABPM_DEGENERATE);
}
// モード解析の補足情報
typedef struct {
	int unconverged;     // 導波条件を満たすが収束しなかったモードの数 (0 なら、足りない分はカットオフ)
	int complex_pairs;   // 導波域に現れた複素共役の固有値の組の数 (導波モードではないので返さない)
	int unphysical;      // neff が大きすぎて導波モードではあり得ない固有値の数 (返さない)
} wabpm_mode_info;
// 偏波角で選んだ完全ベクトルの基本モード
typedef struct {
	int n;               // 使ったモードの組の数 (0 = 見つからない。neff の差が 1e-6 未満のモードは 1 組と数える)
	double neff[2];      // 実効屈折率 (電力の割合が大きい 2 組を neff の降順に)
	double frac[2];      // 電力の割合
	double eyfrac;       // 界の Ey の電力比
	int missing;         // 基本モードが見つからない偏波 (1 = x, 2 = y の和)
	int unconverged;     // 収束しなかったモードの数 (0 なら、見つからない偏波はカットオフか高次モードとの混成)
	double angle;        // 励振した界の偏波角 [度]。指定とほぼ同じ (差 5 度以内) なら指定の値
	int tilted;          // 指定した角度のモードが無く、angle に傾いたモードを使った
} wabpm_fv_mode;
// 完全ベクトルの基本モード (bpm/vmodes.cpp)。angle : 偏波角 [rad] (0 = x 偏波)。
//   x 偏波と y 偏波の基本モードを cos, sin で合成する。片方しか見つからなければ、見つかった方だけを使う
//   求めたモードが既にあれば K0 (頼んだ本数), nf0 (求まった本数), md0, ne0 に渡す (K0 = 0 なら新たに求める)
//   戻り値 : info->n
int wabpm_fv_find_mode(const wabpm_params *W, const std::complex<double> *n2, double angle,
                       int maxIter, double tol, std::complex<double> *Ex, std::complex<double> *Ey,
                       wabpm_fv_mode *info = NULL, int K0 = 0, int nf0 = 0,
                       const std::complex<double> *md0 = NULL, const double *ne0 = NULL);
int wabpm_fv_describe(const wabpm_fv_mode *m, double k0, char *str);
double wabpm_fv_angle(const std::complex<double> *Ex, const std::complex<double> *Ey, long N);   // 偏波角 [度] (0 〜 180)
int wabpm_fv_warning(const wabpm_fv_mode *m, double angle, char *str);   // angle [度]。str は 256 文字以上
// 完全ベクトルの導波モードを neff の降順に nModes 個まで求める (bpm/vmodes.cpp)。
//   modes : nModes * 2 * (Nx*Ny) [出力, 各モード Ex, Ey の順。|Ex|^2 + |Ey|^2 の和で正規化]
//   tol   : 残差 |P x - mu x| / k0^2 のしきい値 (neff^2 の単位)
//   縮退した組は、最後のモードが組の途中でも向きを揃えてから返す
//   戻り値は収束したモード数。モードは一般に互いに直交しない (P が自己共役でないため)
int wabpm_fv_find_modes(const wabpm_params *W, const std::complex<double> *n2, int nModes,
                        int maxIter, double tol, std::complex<double> *modes, double *neff,
                        wabpm_mode_info *info = NULL);
// 同じ方法でスカラー / 半ベクトル (W->pol = 0, 1, 2) のモードを求める。modes : nModes * (Nx*Ny)。
// Stern 差分の演算子は自己共役でなく、モードは厳密には直交しない
int wabpm_sv_find_modes(const wabpm_params *W, const std::complex<double> *n2, int nModes,
                        int maxIter, double tol, std::complex<double> *modes, double *neff,
                        wabpm_mode_info *info = NULL);
// 上の 2 つで求めたモード (modes, neff, nc = 成分数 2 / 1) に対する演算子の左固有ベクトル L_m を求める。
//   Σ_i L_m[i] modes_n[i] = δ_mn (共役を取らない)。界 E に含まれるモード m の振幅は、モードが直交しなくても
//   Σ_i L_m[i] E[i] で正確に求まり、他のモードと放射の成分を含まない。戻り値 : 0 = 成功
int wabpm_left_modes(const wabpm_params *W, const std::complex<double> *n2, int nc, int nModes,
                     const std::complex<double> *modes, const double *neff, std::complex<double> *left);

#endif

// ---------------------------------------------------------------
// CUDA 版 (bpm/wabpm.cu) : デバイス常駐の伝搬コンテキスト
// ---------------------------------------------------------------
#ifdef __CUDACC__

#include <thrust/complex.h>
typedef thrust::complex<double> wabpm_cplx;

struct wabpm_gpu;  // opaque

// 完全ベクトル (W->pol = WABPM_POL_FULL) では電界を Ex, Ey の順に 2*Nx*Ny 要素で受け渡す
// (下の E_host)。
// コンテキスト生成 (E_host : 初期電界, mult_host : 端部吸収体, いずれも Nx*Ny)
extern struct wabpm_gpu *wabpm_gpu_create(const wabpm_params *W,
                                          const wabpm_cplx *E_host, const float *mult_host);
// 1 ステップ伝搬 (n2_host : このスライスの複素比誘電率) + 吸収体適用
// 戻り値は反復回数 (収束しなければ負)。反復しない組み合わせでは 1 (wabpm_step / wabpm_fv_step と同じ)
extern int wabpm_gpu_step(struct wabpm_gpu *G, const wabpm_cplx *n2_host);
// z 断面の統計量を集計 (acc_host : 6 要素。sum|E|^2, sum x|E|^2, sum y|E|^2,
//   sum x^2|E|^2, sum y^2|E|^2, peak。xc_dev/yc_dev/acc_dev は呼び出し側が確保)
extern void wabpm_gpu_trace(struct wabpm_gpu *G, const double *xc_dev, const double *yc_dev,
                            double *acc_dev, double *acc_host);
// TPA を 1 ステップ分適用 (beta_host : このスライスの TPA 係数 [m/W], Nx*Ny)
extern void wabpm_gpu_tpa(struct wabpm_gpu *G, const float *beta_host, double dz);
// 全電界をホストへ取得
extern void wabpm_gpu_get_field(struct wabpm_gpu *G, wabpm_cplx *E_host);
// 解放
extern void wabpm_gpu_destroy(struct wabpm_gpu *G);

#endif

#endif
