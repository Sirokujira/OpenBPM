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
};

// 1 ステップ伝搬 (E, n2 は Nx*Ny, 行優先 [iy*Nx+ix])
// n2 は複素比誘電率 (= 複素屈折率の2乗, 損失は負の虚部)
// 戻り値 : wideangle = 2 では反復回数 (収束しなかった場合は負)。それ以外は常に 1
int wabpm_step(const wabpm_params *W, std::complex<double> *E, const std::complex<double> *n2);

// 虚軸伝搬 1 ステップ (モード解析用)
// (1 - a P) E' = (1 + a P) E, a = dz/(4 k0 n0) を解く。P の固有値が
// 大きい (実効屈折率が高い) モードほど利得が大きく、反復でモードが析出する。
void wabpm_imagdist_step(const wabpm_params *W, std::complex<double> *E, const std::complex<double> *n2);

// 虚軸伝搬 1 ステップ (後退オイラー版) : (1 - a P) E' = E。
// 増幅率 1/(1 - a mu) は高周波格子モードを必ず減衰させるため、
// 大きな a でのモード選択に使う (wabpm_find_modes の段階 1)。
void wabpm_imagdist_step_be(const wabpm_params *W, std::complex<double> *E, const std::complex<double> *n2);

// ヘルムホルツ演算子 P = Lx + Ly + k0^2(n^2 - n0^2) の適用 (Rayleigh 商用)
void wabpm_apply_P(const wabpm_params *W, const std::complex<double> *E,
                   const std::complex<double> *n2, std::complex<double> *out);

// モード解析 (虚軸伝搬 + Gram-Schmidt 直交化のべき乗法, bpm/modes.cpp)
//   nModes 個の導波モードを実効屈折率の降順で求める。
//   modes : nModes * (Nx*Ny) [出力, L2 正規化済み]
//   neff  : nModes           [出力, Rayleigh 商から算出]
//   W->dz は虚軸ステップ幅 (収束パラメータ)。戻り値は収束したモード数。
int wabpm_find_modes(const wabpm_params *W, const std::complex<double> *n2,
                     int nModes, int maxIter, double tol,
                     std::complex<double> *modes, double *neff);

// 導波判定のしきい値 (= 境界リングの Re(n^2) の最大値)。
// wabpm_find_modes が内部で使用するものと同じ値。呼び出し側で
// 「導波構造があるか」の事前判定や虚軸ステップ幅の選定に使える。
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
// 虚軸伝搬 (backward_euler = 1 なら (1 - aP)E' = E, 0 なら Cayley 型)
int wabpm_fv_imagdist_step(const wabpm_params *W, std::complex<double> *Ex, std::complex<double> *Ey,
                           const std::complex<double> *n2, int backward_euler);
// 完全ベクトル演算子の適用 (Rayleigh 商用)
void wabpm_fv_apply_P(const wabpm_params *W, const std::complex<double> *Ex,
                      const std::complex<double> *Ey, const std::complex<double> *n2,
                      std::complex<double> *outx, std::complex<double> *outy);
// 完全ベクトルの基本モード (bpm/modes.cpp)。pol_in = 1 : x 偏波, 2 : y 偏波。
// 戻り値 1 = 収束 (neff に実効屈折率), 0 = 導波モードなし
int wabpm_fv_find_mode(const wabpm_params *W, const std::complex<double> *n2, int pol_in,
                       int maxIter, double tol, std::complex<double> *Ex,
                       std::complex<double> *Ey, double *neff);
// 完全ベクトルの導波モードを neff の降順に nModes 個まで求める (bpm/vmodes.cpp)。
//   modes : nModes * 2 * (Nx*Ny) [出力, 各モード Ex, Ey の順。|Ex|^2 + |Ey|^2 の和で正規化]
//   tol   : 残差 |P x - mu x| / k0^2 のしきい値 (neff^2 の単位)
//   戻り値は収束したモード数。モードは一般に互いに直交しない (P が自己共役でないため)
int wabpm_fv_find_modes(const wabpm_params *W, const std::complex<double> *n2, int nModes,
                        int maxIter, double tol, std::complex<double> *modes, double *neff);
// 同じ方法で半ベクトル (W->pol = 1, 2) のモードを求める。modes : nModes * (Nx*Ny)。
// Stern 差分の演算子は自己共役でなくモードが厳密には直交しないため、直交化で
// 減次する wabpm_find_modes では 2 番目以降がわずかにずれる
int wabpm_sv_find_modes(const wabpm_params *W, const std::complex<double> *n2, int nModes,
                        int maxIter, double tol, std::complex<double> *modes, double *neff);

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
