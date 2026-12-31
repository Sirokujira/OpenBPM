/*
test_fullvec.cpp

完全ベクトル BPM (bpm/wabpm.cpp の wabpm_fv_*) の単体テスト。
外部テストフレームワークに依存しない自己完結ハーネス。

検証内容:
  1. スカラー帰着 : 一様媒質では交差項 Pxy / Pyx が厳密に 0 になり、Ex / Ey は
                    それぞれ独立なスカラー伝搬とビット一致する (近軸・広角の両方)
  2. HE11 の実効屈折率 : 高コントラストのステップインデックスファイバ
                    (n1 = 1.45 / n2 = 1.0 (空気), a = 0.5um, lambda = 1.55um, V = 2.13)
                    で、ベクトル厳密解 HE11 = 1.176447 と比べる。スカラー LP01 = 1.225891
                    との差 0.049 が「偏波補正」で、スカラー・半ベクトルでは再現できない
  3. 偏波補正の大きさ : (neff_FV - neff_scalar) / (HE11 - LP01) が 1 に近いこと
                    (同じ格子の階段近似誤差が差を取ると相殺される)
  4. 交差偏波成分 : HE11 (x 偏波) の Ey は sin(2 phi) 型の四重極で、その電力比は
                    厳密場 (Snyder & Love) から 1.0561e-2。半ベクトルでは 0 になる量で、
                    交差項の大きさを直接検証する。Ey が x, y の両方に奇であることも確認
  5. 縮退 : x 偏波と y 偏波の基本モードの neff が一致する (正方格子の対称性)
  6. 伝搬の整合 (近軸) : 求めた FV モードを n0 = neff で伝搬させると形が保たれ、
                    位相がほぼ進まない (交差項込みの伝搬式がモードを固有状態として保つ)
  7. 広角の伝搬 : 中程度のコントラスト (1.45 / 1.40) のファイバで、参照屈折率を
                    クラッド (n0 = 1.40) に取ってモードを広角 (Pade(1,1)) で伝搬させ、
                    形がほぼ保たれ (overlap > 0.98。既存の半ベクトル広角でも同条件で 0.990)、
                    位相から求めた neff がモードの neff と
                    1e-4 以内で一致すること。近軸では理論どおり +5.3e-5 (= n0 + (neff^2 - n0^2)/(2 n0)
                    - neff) ずれる。広角は Pade の理論誤差 -3e-6 より大きい -5e-5 ずれるが、
                    これは既存の広角 ADI (スカラーも同じ値) の分離誤差
                    (dp^2 - dm^2) Px Py = i dz/(4 k0^3 n0^3) Px Py が毎ステップ O(dz) で
                    残るためで、完全ベクトル固有の誤差ではない (チェックリスト第 24 回参照)

既知の制約 (本テストの範囲外。docs/implementation-checklist.md 参照):
  空気クラッド級の高コントラスト (Δn >~ 0.25) の 2D 構造では、半ベクトル (Stern) と
  同じく横方向演算子が非対称で高周波側に複素固有値を持つため、伝搬で偽の成長モードが
  現れる (広角 Pade では特に顕著)。モード解析と近軸のモード伝搬は影響を
  受けない。テスト 6 を近軸、テスト 7 を中程度のコントラストで行うのはこのため。

格子と許容誤差の根拠 (dx = 0.05um = a/10):
  同じ差分式を疎行列の固有値問題として直接解き、サブピクセル平均で階段近似の
  雑音を除いて格子を細かくすると、HE11 との誤差は
    dx = 0.05 / 0.025 / 0.0125 / 0.00833 um で +1.92e-3 / +1.12e-3 / +6.3e-4 / +4.6e-4
  と 1 次収束し (外挿値の誤差 1.1e-4)、離散化が厳密解へ向かうことを確認している。
  斜めの界面 (円周) で法線成分 n^2 E_r の連続を x / y 方向の差分でしか表さないため
  1 次精度になる。本テストの階段近似 (サブピクセル平均なし) では dx = 0.05um で
  +2.7e-3 なので許容を 4e-3 とする (偏波補正 0.049 の 8%、半ベクトルの誤差 5.4e-3 未満)。

Yee 格子 (yee = 1, テスト 14) : 空気中のシリコン細線 (n = 3.48) の HE11 / TE01 / HE21 / TM01 を厳密解と比べる。
  セル平均した屈折率で、同じ点に Ex, Ey を置く従来の式は格子を細かくすると誤差が増える (直径 500nm で
  +1.4 -> +2.6%)。Yee 格子では 0.1% 以下で、鏡像面・吸収・伝搬も合わせて確かめる。

失敗が 1 件でもあれば終了コード 1 を返す (CTest 連携用)。
交差項の解法 (テスト 15) : 不動点反復が発散する条件で、1 ステップ進めて dz の符号を変えて戻すと元の界に戻ること。
*/

#include "bpm/wabpm.h"
#include "bessel_ref.h"   // std::cyl_bessel_j/k は libc++ 未実装のため自前実装を使用

#include <complex>
#include <vector>
#include <cmath>
#include <cstdio>
#include <string>
#include <algorithm>

typedef std::complex<double> cplx;

static int g_failures = 0;

static void check_true(const std::string &name, bool cond, const std::string &detail)
{
    std::printf("[%s] %-44s %s\n", cond ? " OK " : "FAIL", name.c_str(), detail.c_str());
    if (!cond) g_failures++;
}

// ---------------------------------------------------------------
// ステップインデックスファイバの厳密解 (Snyder & Love, 12 章)
// ---------------------------------------------------------------
struct Fiber {
    double n1, n2, a, k0;
};

static void uw_of(const Fiber &f, double ne, double *U, double *W)
{
    *U = f.a * f.k0 * std::sqrt(f.n1 * f.n1 - ne * ne);
    *W = f.a * f.k0 * std::sqrt(ne * ne - f.n2 * f.n2);
}

// HE / EH (nu = 1) の固有値方程式
//   [J'/(UJ) + K'/(WK)] [J'/(UJ) + (n2/n1)^2 K'/(WK)] = (1/U^2 + 1/W^2)(1/U^2 + (n2/n1)^2/W^2)
static double he1_eq(const Fiber &f, double ne)
{
    double U, W;
    uw_of(f, ne, &U, &W);
    const double J1 = bessel_ref_j(1, U);
    const double K1 = bessel_ref_k(1, W);
    const double Jp = bessel_ref_j(0, U) - J1 / U;            // J1'
    const double Kp = -bessel_ref_k(0, W) - K1 / W;           // K1'
    const double jt = Jp / (U * J1);
    const double kt = Kp / (W * K1);
    const double r = (f.n2 / f.n1) * (f.n2 / f.n1);
    return (jt + kt) * (jt + r * kt)
         - (1 / (U * U) + 1 / (W * W)) * (1 / (U * U) + r / (W * W));
}

// HE / EH (nu = 2)、TE0m、TM0m の固有値方程式
static double he2_eq(const Fiber &f, double ne)
{
    double U, W;
    uw_of(f, ne, &U, &W);
    const double jt = (bessel_ref_j(1, U) - 2 * bessel_ref_j(2, U) / U) / (U * bessel_ref_j(2, U));
    const double kt = (-bessel_ref_k(1, W) - 2 * bessel_ref_k(2, W) / W) / (W * bessel_ref_k(2, W));
    const double r = (f.n2 / f.n1) * (f.n2 / f.n1);
    return (jt + kt) * (jt + r * kt)
         - 4 * (1 / (U * U) + 1 / (W * W)) * (1 / (U * U) + r / (W * W));
}
static double te0_eq(const Fiber &f, double ne)
{
    double U, W;
    uw_of(f, ne, &U, &W);
    return bessel_ref_j(1, U) / (U * bessel_ref_j(0, U)) + bessel_ref_k(1, W) / (W * bessel_ref_k(0, W));
}
static double tm0_eq(const Fiber &f, double ne)
{
    double U, W;
    uw_of(f, ne, &U, &W);
    return f.n1 * f.n1 * bessel_ref_j(1, U) / (U * bessel_ref_j(0, U))
         + f.n2 * f.n2 * bessel_ref_k(1, W) / (W * bessel_ref_k(0, W));
}

// LP01 (弱導波近似) の固有値方程式 U J1/J0 = W K1/K0
static double lp01_eq(const Fiber &f, double ne)
{
    double U, W;
    uw_of(f, ne, &U, &W);
    return U * bessel_ref_j(1, U) / bessel_ref_j(0, U)
         - W * bessel_ref_k(1, W) / bessel_ref_k(0, W);
}

// neff を n1 側から下へ走査し、最初の (= 最大の) 根を二分法で求める。
// J の零点では方程式が発散して符号が変わるので、両端の値が有限で小さい区間だけ採る。
static double largest_root(const Fiber &f, double (*eq)(const Fiber &, double))
{
    const int ns = 20000;
    double hi = f.n1 - 1e-9;
    double fhi = eq(f, hi);
    for (int k = 1; k <= ns; k++) {
        const double lo = f.n1 - 1e-9 - (f.n1 - f.n2 - 2e-9) * k / ns;
        const double flo = eq(f, lo);
        if (((flo > 0) != (fhi > 0)) && (std::fabs(flo) < 1e3) && (std::fabs(fhi) < 1e3)) {
            double a = lo, b = hi, fa = flo;
            for (int it = 0; it < 200; it++) {
                const double m = 0.5 * (a + b);
                const double fm = eq(f, m);
                if ((fm > 0) == (fa > 0)) { a = m; fa = fm; } else { b = m; }
            }
            return 0.5 * (a + b);
        }
        hi = lo;
        fhi = flo;
    }
    return -1;
}

// HE11 (x 偏波) の横電界 (Snyder & Love 表 12-3, nu = 1)。R = r/a
static void he11_field(const Fiber &f, double ne, double R, double phi, double *ex, double *ey)
{
    double U, W;
    uw_of(f, ne, &U, &W);
    const double V2 = U * U + W * W;
    const double b1 = (bessel_ref_j(0, U) - bessel_ref_j(2, U)) / (2 * U * bessel_ref_j(1, U));
    const double b2 = -(bessel_ref_k(0, W) + bessel_ref_k(2, W)) / (2 * W * bessel_ref_k(1, W));
    const double F2 = (V2 / (U * U * W * W)) / (b1 + b2);
    const double a1 = (F2 - 1) / 2, a2 = (F2 + 1) / 2;
    if (R < 1) {
        const double J1 = bessel_ref_j(1, U);
        *ex = -(a1 * bessel_ref_j(0, U * R) + a2 * bessel_ref_j(2, U * R) * std::cos(2 * phi)) / J1;
        *ey = -(a2 * bessel_ref_j(2, U * R) * std::sin(2 * phi)) / J1;
    }
    else {
        const double K1 = bessel_ref_k(1, W);
        *ex = -(U / W) * (a1 * bessel_ref_k(0, W * R) - a2 * bessel_ref_k(2, W * R) * std::cos(2 * phi)) / K1;
        *ey = (U / W) * (a2 * bessel_ref_k(2, W * R) * std::sin(2 * phi)) / K1;
    }
}

// 厳密場の Ey 電力比 ∫|ey|^2 / ∫(|ex|^2 + |ey|^2) (極座標の中点則)
static double he11_ey_fraction(const Fiber &f, double ne)
{
    const int nr = 4000, np = 360;
    const double Rmax = 10.0;   // W = 1.7 なので exp(-2*1.7*10) で無視できる
    double px = 0, py = 0;
    for (int ir = 0; ir < nr; ir++) {
        const double R = (ir + 0.5) * Rmax / nr;
        for (int ip = 0; ip < np; ip++) {
            const double phi = (ip + 0.5) * 2 * M_PI / np;
            double ex, ey;
            he11_field(f, ne, R, phi, &ex, &ey);
            px += ex * ex * R;
            py += ey * ey * R;
        }
    }
    return py / (px + py);
}

// ---------------------------------------------------------------

static void setup(wabpm_params *W, int N, double dx, double k0, double n0)
{
    W->Nx = N;
    W->Ny = N;
    W->dx = dx;
    W->dy = dx;
    W->dz = 0;
    W->k0 = k0;
    W->n0 = n0;
    W->wideangle = 0;
    W->pol = WABPM_POL_FULL;
    W->symx = 0;
    W->symy = 0;
}

static inline double coord(int i, int N, double d) { return (i - (N - 1) / 2.0) * d; }

int main(void)
{
    const double lambda = 1.55e-6;
    const double k0 = 2 * M_PI / lambda;

    // --- 1. スカラー帰着 (一様媒質) ---
    for (int wa = 0; wa < 3; wa++) {
        const int N = 48;
        const double dx = 0.25e-6, n0 = 1.444;
        wabpm_params Wf, Ws;
        setup(&Wf, N, dx, k0, n0);
        Wf.dz = 0.5e-6;
        Wf.wideangle = wa;
        Ws = Wf;
        Ws.pol = 0;
        std::vector<cplx> n2((size_t)N * N, cplx(1.46 * 1.46, -1e-4));
        std::vector<cplx> Ex((size_t)N * N), Ey((size_t)N * N);
        for (int iy = 0; iy < N; iy++) {
            for (int ix = 0; ix < N; ix++) {
                const double x = coord(ix, N, dx), y = coord(iy, N, dx);
                Ex[ix + (size_t)iy * N] = std::exp(-(x * x + y * y) / 9e-12);
                Ey[ix + (size_t)iy * N] = cplx(0.0, 0.3) * std::exp(-((x - 1e-6) * (x - 1e-6) + y * y) / 4e-12);
            }
        }
        std::vector<cplx> Sx = Ex, Sy = Ey;
        for (int iz = 0; iz < 20; iz++) {
            wabpm_fv_step(&Wf, &Ex[0], &Ey[0], &n2[0]);
            wabpm_step(&Ws, &Sx[0], &n2[0]);
            wabpm_step(&Ws, &Sy[0], &n2[0]);
        }
        double md = 0;
        for (size_t i = 0; i < Ex.size(); i++) {
            md = std::max(md, std::max(std::abs(Ex[i] - Sx[i]), std::abs(Ey[i] - Sy[i])));
        }
        char det[128];
        std::snprintf(det, sizeof(det), "max|E_fv - E_scalar| = %.3g", md);
        // 分離しない Pade は Ex と Ey を 1 本の反復法で同時に解くため丸めは一致しない。
        // 許容は 1 ステップの相対残差 1e-10 × 20 ステップに対し余裕 5 倍
        static const char *const nam[3] = {"uniform medium -> scalar (paraxial)",
                                           "uniform medium -> scalar (wide-angle)",
                                           "uniform medium -> scalar (unsplit wide-angle)"};
        check_true(nam[wa], (wa == 2) ? (md < 1e-8) : (md == 0.0), det);
    }

    // --- 2-5. 高コントラストファイバの HE11 ---
    const Fiber fib = {1.45, 1.0, 0.5e-6, k0};
    const double he11 = largest_root(fib, he1_eq);
    const double lp01 = largest_root(fib, lp01_eq);
    const int N = 80;
    const double dx = 0.05e-6;
    std::vector<cplx> n2((size_t)N * N);
    for (int iy = 0; iy < N; iy++) {
        for (int ix = 0; ix < N; ix++) {
            const double x = coord(ix, N, dx), y = coord(iy, N, dx);
            n2[ix + (size_t)iy * N] = ((x * x + y * y) < fib.a * fib.a) ? fib.n1 * fib.n1 : fib.n2 * fib.n2;
        }
    }
    wabpm_params W;
    setup(&W, N, dx, k0, 1.2);
    W.dz = dx;   // モードソルバでは使わない

    std::vector<cplx> Ex((size_t)N * N), Ey((size_t)N * N);
    wabpm_fv_mode fm_nfv;
    const int ok = wabpm_fv_find_mode(&W, &n2[0], 0, 500, 1e-10, &Ex[0], &Ey[0], &fm_nfv);
    const double nfv = fm_nfv.neff[0];

    // 比較用 : スカラー (LP01 相当) と半ベクトル (x 偏波, Stern)
    double nsc = 0, nsv = 0;
    {
        std::vector<cplx> m((size_t)N * N);
        wabpm_params S = W;
        S.pol = 0;
        wabpm_sv_find_modes(&S, &n2[0], 1, 500, 1e-11, &m[0], &nsc);
        S.pol = 1;
        wabpm_sv_find_modes(&S, &n2[0], 1, 500, 1e-11, &m[0], &nsv);
    }
    {
        char det[256];
        std::snprintf(det, sizeof(det),
                      "FV %.6f vs HE11 %.6f (err %+.2e, tol 4e-3); semivector err %+.2e, scalar %.6f (LP01 %.6f)",
                      nfv, he11, nfv - he11, nsv - he11, nsc, lp01);
        check_true("HE11 neff (full-vector vs exact)",
                   ok && (std::fabs(nfv - he11) < 4e-3) && (std::fabs(nfv - he11) < std::fabs(nsv - he11)),
                   det);
        const double ratio = (nfv - nsc) / (he11 - lp01);
        std::snprintf(det, sizeof(det), "(FV - scalar)/(HE11 - LP01) = %.4f (= %.5f / %.5f)",
                      ratio, nfv - nsc, he11 - lp01);
        check_true("polarization correction", (ratio > 0.93) && (ratio < 1.07), det);
    }

    // --- 4. 交差偏波成分 Ey ---
    {
        double px = 0, py = 0, eymax = 0, asym = 0;
        for (int iy = 0; iy < N; iy++) {
            for (int ix = 0; ix < N; ix++) {
                const size_t i = ix + (size_t)iy * N;
                px += std::norm(Ex[i]);
                py += std::norm(Ey[i]);
                eymax = std::max(eymax, std::abs(Ey[i]));
                // Ey(-x, y) = -Ey(x, y), Ey(x, -y) = -Ey(x, y)
                asym = std::max(asym, std::abs(Ey[i] + Ey[(N - 1 - ix) + (size_t)iy * N]));
                asym = std::max(asym, std::abs(Ey[i] + Ey[ix + (size_t)(N - 1 - iy) * N]));
            }
        }
        const double frac = py / (px + py);
        const double exact = he11_ey_fraction(fib, he11);
        char det[192];
        std::snprintf(det, sizeof(det), "Ey power fraction %.4e vs exact %.4e (%+.1f%%, tol 5%%)",
                      frac, exact, 100 * (frac / exact - 1));
        check_true("cross-polarized Ey of HE11", std::fabs(frac / exact - 1) < 0.05, det);
        std::snprintf(det, sizeof(det), "max|Ey + mirror(Ey)| / max|Ey| = %.2e", asym / eymax);
        check_true("Ey is odd in x and y (sin 2phi)", asym / eymax < 1e-6, det);
    }

    // --- 5. 縮退 (y 偏波) ---
    {
        std::vector<cplx> Fx((size_t)N * N), Fy((size_t)N * N);
        wabpm_fv_mode fm_ny;
        const int oky = wabpm_fv_find_mode(&W, &n2[0], M_PI / 2, 500, 1e-10, &Fx[0], &Fy[0], &fm_ny);
        const double ny = fm_ny.neff[0];
        char det[128];
        std::snprintf(det, sizeof(det), "neff_x %.9f, neff_y %.9f", nfv, ny);
        // x, y を入れ替えると重なる格子なので、縮退は離散化しても厳密 (差は残差の打ち切りだけ)
        check_true("x / y polarization degeneracy", oky && (std::fabs(ny - nfv) < 1e-8), det);
    }

    // --- 6. 伝搬の整合 (近軸, モードを伝搬) ---
    // 位相から求めた neff は、同じ差分式を疎行列の固有値問題として直接解いた値
    // 1.1791435 と一致し、残差を 0 にするモードソルバの値とも一致する (差は位相を読む丸めだけ)
    {
        wabpm_params P = W;
        P.n0 = nfv;          // 位相基準を neff に取ると、理想的には位相が進まない
        P.wideangle = 0;
        P.dz = 0.1e-6;
        const int nz = 100;  // z = 10um
        std::vector<cplx> Px = Ex, Py = Ey;
        int maxit = 0;
        for (int iz = 0; iz < nz; iz++) {
            const int r = wabpm_fv_step(&P, &Px[0], &Py[0], &n2[0]);
            if ((r < 0) || (r > maxit)) maxit = (r < 0) ? 1000 : r;
        }
        cplx ov = 0;
        double p0 = 0, p1 = 0;
        for (size_t i = 0; i < Px.size(); i++) {
            ov += std::conj(Ex[i]) * Px[i] + std::conj(Ey[i]) * Py[i];
            p0 += std::norm(Ex[i]) + std::norm(Ey[i]);
            p1 += std::norm(Px[i]) + std::norm(Py[i]);
        }
        const double eta = std::norm(ov) / (p0 * p1);
        // 位相 arg<E0, E(z)> = -(beta - k0 n0) z  ->  neff_prop = n0 - arg/(k0 z)
        const double nprop = P.n0 - std::arg(ov) / (k0 * nz * P.dz);
        char det[192];
        std::snprintf(det, sizeof(det),
                      "overlap %.6f (> 0.999), neff from phase %.7f vs mode %.7f (diff %.1e), iters <= %d",
                      eta, nprop, nfv, nprop - nfv, maxit);
        check_true("mode propagation (paraxial)",
                   (eta > 0.999) && (std::fabs(nprop - nfv) < 1e-8) && (maxit < 50), det);
    }

    // --- 7. 広角の伝搬 (中程度のコントラスト) ---
    {
        const Fiber f2 = {1.45, 1.40, 1.0e-6, k0};
        const int M = 80;
        const double d2 = 0.125e-6;
        std::vector<cplx> m2((size_t)M * M);
        for (int iy = 0; iy < M; iy++) {
            for (int ix = 0; ix < M; ix++) {
                const double x = coord(ix, M, d2), y = coord(iy, M, d2);
                m2[ix + (size_t)iy * M] = ((x * x + y * y) < f2.a * f2.a) ? f2.n1 * f2.n1 : f2.n2 * f2.n2;
            }
        }
        wabpm_params Q;
        setup(&Q, M, d2, k0, 1.42);
        Q.dz = 50 * (1.0 / (8.0 / (d2 * d2))) * 4 * k0 * Q.n0;
        std::vector<cplx> Gx((size_t)M * M), Gy((size_t)M * M);
        wabpm_fv_mode fm_nm;
        const int okm = wabpm_fv_find_mode(&Q, &m2[0], 0, 500, 1e-10, &Gx[0], &Gy[0], &fm_nm);
        const double nm = fm_nm.neff[0];
        const double he = largest_root(f2, he1_eq);
        // 近軸の位相速度の理論値 : beta - k0 n0 = k0 (neff^2 - n0^2)/(2 n0)
        const double npar = f2.n2 + (nm * nm - f2.n2 * f2.n2) / (2 * f2.n2);
        double nph[3] = {0, 0, 0}, eta[3] = {0, 0, 0}, pw[3] = {0, 0, 0};
        int itmax = 0;
        for (int wa = 0; wa < 3; wa++) {
            wabpm_params P = Q;
            P.n0 = f2.n2;        // 参照屈折率をクラッドに取る (X = (neff^2 - n0^2)/n0^2 ~ 0.029)
            P.wideangle = wa;
            P.dz = 0.25e-6;
            const int nz = 80;   // z = 20um
            std::vector<cplx> Px = Gx, Py = Gy;
            for (int iz = 0; iz < nz; iz++) {
                const int r = wabpm_fv_step(&P, &Px[0], &Py[0], &m2[0]);
                if (wa == 2) itmax = std::max(itmax, (r < 0) ? 1000 : r);
            }
            cplx ov = 0;
            double p0 = 0, p1 = 0;
            for (size_t i = 0; i < Px.size(); i++) {
                ov += std::conj(Gx[i]) * Px[i] + std::conj(Gy[i]) * Py[i];
                p0 += std::norm(Gx[i]) + std::norm(Gy[i]);
                p1 += std::norm(Px[i]) + std::norm(Py[i]);
            }
            // 位相の巻き戻し : 期待される進み (neff - n0) k0 z は 2 pi を超えるので、
            // 期待値の周りで arg を合わせる
            const double expect = -(nm - P.n0) * k0 * nz * P.dz;
            double ph = std::arg(ov);
            ph += 2 * M_PI * std::round((expect - ph) / (2 * M_PI));
            nph[wa] = P.n0 - ph / (k0 * nz * P.dz);
            eta[wa] = std::norm(ov) / (p0 * p1);
            pw[wa] = p1 / p0;
        }
        char det[256];
        std::snprintf(det, sizeof(det),
                      "mode %.7f (HE11 %.7f): wide-angle %.7f (diff %+.1e, tol 1e-4), paraxial %.7f (diff %+.1e, theory %+.1e), overlap %.6f",
                      nm, he, nph[1], nph[1] - nm, nph[0], nph[0] - nm, npar - nm, eta[1]);
        check_true("wide-angle propagation (moderate contrast)",
                   okm && (std::fabs(nph[1] - nm) < 1e-4) && (eta[1] > 0.98)
                   && (std::fabs(nph[0] - npar) < 5e-6), det);
        std::snprintf(det, sizeof(det),
                      "neff %.7f vs mode %.7f (diff %+.1e), 1 - overlap %.1e, P/P0 - 1 = %+.1e, iters <= %d",
                      nph[2], nm, nph[2] - nm, 1 - eta[2], pw[2] - 1, itmax);
        // 分離誤差が無ければモードは形を保ち、位相は Pade(1,1) の理論誤差 -2.3e-7 だけ
        // ずれる (分離した広角の誤差は 5.3e-5)
        check_true("unsplit wide-angle propagation",
                   (std::fabs(nph[2] - nm) < 5e-7) && (1 - eta[2] < 1e-6)
                   && (std::fabs(pw[2] - 1) < 1e-5) && (itmax < 100), det);
    }

    // --- 8. evdamp : 固有モードの減衰率 (解析式) ---
    // 一様媒質 + Dirichlet 境界では sin(m pi (i+1)/(N+1)) が差分演算子の厳密な固有関数で、
    // 1 ステップの振幅比は |1 + d- p| / |1 + d+ p| (近軸は増分形の ADI の式)。
    // dz -> 0 の連続極限は exp(-k0 n0 dz beta X^2/16 / |1 + (w + i beta/2) X/4|^2)
    for (int wa = 0; wa <= 2; wa += 2) {
        const int N = 32;
        const double d = 0.1e-6, nb = 1.2, beta = 0.1;
        wabpm_params Q;
        setup(&Q, N, d, k0, nb);
        Q.pol = 0;
        Q.wideangle = wa;
        Q.dz = 0.02e-6;
        Q.damp = beta;
        const std::vector<cplx> m2((size_t)N * N, cplx(nb * nb, 0.0));
        const int mm[2] = {1, 12};   // 小角 (X = -0.08) とエバネッセント (X = -9.9)
        double g[2], rel[2], X[2];
        for (int t = 0; t < 2; t++) {
            const double q = std::sin(0.5 * M_PI * mm[t] / (N + 1)), l = -4 * q * q / (d * d);
            X[t] = 2 * l / (k0 * k0 * nb * nb);
            std::vector<cplx> E((size_t)N * N);
            double p0 = 0, p1 = 0;
            for (int iy = 0; iy < N; iy++) {
                for (int ix = 0; ix < N; ix++) {
                    E[ix + (size_t)iy * N] = std::sin(M_PI * mm[t] * (ix + 1) / (N + 1))
                                           * std::sin(M_PI * mm[t] * (iy + 1) / (N + 1));
                    p0 += std::norm(E[ix + (size_t)iy * N]);
                }
            }
            for (int s = 0; s < 10; s++) wabpm_step(&Q, &E[0], &m2[0]);
            for (size_t i = 0; i < E.size(); i++) p1 += std::norm(E[i]);
            g[t] = -std::log(p1 / p0) / (2 * 10 * Q.dz);     // 振幅の減衰定数 [1/m]
            const double w = (wa == 2) ? 1.0 : 0.0, h = k0 * nb * Q.dz, Y = X[t] / 4;
            const cplx dp(w, h + beta / 2), dm(w, -h + beta / 2);
            // 近軸の増分形 : 1 + (d- - d+) p / ((1 + d+ px)(1 + d+ py)), px = py = p/2
            const double a = (wa == 2) ? std::abs((1.0 + dm * Y) / (1.0 + dp * Y))
                                       : std::abs(1.0 + (dm - dp) * Y / ((1.0 + dp * (Y / 2)) * (1.0 + dp * (Y / 2))));
            rel[t] = g[t] / (-std::log(a) / Q.dz) - 1;
        }
        char det[192];
        std::snprintf(det, sizeof(det), "X = %.3f: %.3e /m (rel %+.1e), X = %.2f: %.3e /m (rel %+.1e)",
                      X[0], g[0], rel[0], X[1], g[1], rel[1]);
        // 小角成分の減衰は 1 ステップ 1e-6 程度なので、反復法の残差 1e-10 に対し 1e-3 とする
        check_true(wa ? "evdamp decay rate (unsplit wide-angle)" : "evdamp decay rate (paraxial)",
                   (std::fabs(rel[0]) < 1e-3) && (std::fabs(rel[1]) < 1e-6) && (g[1] > 100 * g[0]), det);
    }

    // --- 9. evdamp : 高コントラストの偽の成長モードを止め、導波モードは減らさない ---
    {
        const int M = 40;
        const double d = 0.1e-6;
        std::vector<cplx> m2((size_t)M * M);
        for (int iy = 0; iy < M; iy++) {
            for (int ix = 0; ix < M; ix++) {
                const double x = coord(ix, M, d), y = coord(iy, M, d);
                m2[ix + (size_t)iy * M] = ((x * x + y * y) < fib.a * fib.a) ? fib.n1 * fib.n1 : fib.n2 * fib.n2;
            }
        }
        wabpm_params Q;
        setup(&Q, M, d, k0, 1.18);
        Q.dz = 0.1e-6;
        double pw[2], ph[2];   // z = 100um, 50um の電力比
        for (int t = 0; t < 2; t++) {
            Q.damp = t ? 0.1 : 0.0;
            std::vector<cplx> Gx((size_t)M * M), Gy((size_t)M * M);
            double p0 = 0, p1 = 0;
            for (int iy = 0; iy < M; iy++) {
                for (int ix = 0; ix < M; ix++) {
                    const double x = coord(ix, M, d), y = coord(iy, M, d);
                    Gx[ix + (size_t)iy * M] = std::exp(-(x * x + y * y) / (fib.a * fib.a));
                    p0 += std::norm(Gx[ix + (size_t)iy * M]);
                }
            }
            for (int s = 0; s < 1000; s++) {
                wabpm_fv_step(&Q, &Gx[0], &Gy[0], &m2[0]);
                if (s == 499) {
                    double ps = 0;
                    for (size_t i = 0; i < Gx.size(); i++) ps += std::norm(Gx[i]) + std::norm(Gy[i]);
                    ph[t] = ps / p0;
                }
            }
            for (size_t i = 0; i < Gx.size(); i++) p1 += std::norm(Gx[i]) + std::norm(Gy[i]);
            pw[t] = p1 / p0;
        }
        // 導波モード (テスト 2 のモード, n0 = neff) の電力
        wabpm_params P = W;
        P.n0 = nfv;
        P.wideangle = 0;
        P.dz = 0.1e-6;
        P.damp = 0.6;   // シリコン細線で偽の成長が止まる強さ (ReadMe の evdamp)
        std::vector<cplx> Px = Ex, Py = Ey;
        double p0 = 0, p1 = 0;
        for (int s = 0; s < 100; s++) wabpm_fv_step(&P, &Px[0], &Py[0], &n2[0]);
        for (size_t i = 0; i < Px.size(); i++) {
            p0 += std::norm(Ex[i]) + std::norm(Ey[i]);
            p1 += std::norm(Px[i]) + std::norm(Py[i]);
        }
        char det[192];
        std::snprintf(det, sizeof(det), "Gaussian P/P0 at 50/100um = %.3g/%.3g (off) -> %.3g/%.3g (0.1), HE11 mode 10um P/P0 - 1 = %.1e",
                      ph[0], pw[0], ph[1], pw[1], p1 / p0 - 1);
        // 演算子が非正規なので ∫|E|² は保存量ではなく、放射とモードの干渉で 1 の周りを
        // 数 % ～ 10% 動く。成長の有無は後半 (50 -> 100um) で増えないことで判定する。
        // モードの減衰は X² に比例し n0 = neff では 0 (残りはモード形の誤差分)
        check_true("evdamp stops spurious growth", (pw[0] > 10 * ph[0]) && (pw[1] < 1.05 * ph[1]) && (pw[1] < 1.2) && (std::fabs(p1 / p0 - 1) < 1e-4), det);
    }

    // --- 10. 分離しない広角が収束しない条件でも壊れた界を返さない ---
    // 1.45 / 空気で dz が小さいと反復が収束しない (dz を広げるのが正しい対処)。
    // そのときは負の戻り値と、初期推定 (ADI) より残差の小さい界を返すこと
    {
        const int M = 64;
        const double d = 0.0625e-6;
        wabpm_params Q;
        setup(&Q, M, d, k0, 1.18);
        Q.pol = 0;
        Q.wideangle = 2;
        Q.dz = 0.05e-6;
        std::vector<cplx> m2((size_t)M * M), E((size_t)M * M);
        double p0 = 0, p1 = 0;
        for (int iy = 0; iy < M; iy++) {
            for (int ix = 0; ix < M; ix++) {
                const double x = coord(ix, M, d), y = coord(iy, M, d);
                m2[ix + (size_t)iy * M] = ((x * x + y * y) < fib.a * fib.a) ? fib.n1 * fib.n1 : fib.n2 * fib.n2;
                E[ix + (size_t)iy * M] = std::exp(-(x * x + y * y) / (fib.a * fib.a));
                p0 += std::norm(E[ix + (size_t)iy * M]);
            }
        }
        int nneg = 0;
        for (int s = 0; s < 5; s++) if (wabpm_step(&Q, &E[0], &m2[0]) < 0) nneg++;
        for (size_t i = 0; i < E.size(); i++) p1 += std::norm(E[i]);
        char det[128];
        std::snprintf(det, sizeof(det), "non-converged %d / 5 steps, P/P0 = %.6f", nneg, p1 / p0);
        check_true("unsplit wide-angle stays bounded", std::fabs(p1 / p0 - 1) < 0.05, det);
    }

    // --- 11. 高次を含むベクトルモード (ブロック Davidson, bpm/vmodes.cpp) ---
    // a = 0.8um (V = 3.41) では HE11 (x2), TE01, TM01, HE21 (x2) の 6 本が導波する。
    // LP11 群の分裂 (TE01 - HE21 = 0.055) は完全ベクトルでしか出ない
    {
        const Fiber f3 = {1.45, 1.0, 0.8e-6, k0};
        const int M = 80, nm = 8;    // 導波する本数より多く要求する
        const double d = 0.05e-6;
        const size_t MM = (size_t)M * M;
        std::vector<cplx> m2(MM), md(MM * 2 * nm);
        for (int iy = 0; iy < M; iy++) {
            for (int ix = 0; ix < M; ix++) {
                const double x = coord(ix, M, d), y = coord(iy, M, d);
                m2[ix + (size_t)iy * M] = ((x * x + y * y) < f3.a * f3.a) ? f3.n1 * f3.n1 : f3.n2 * f3.n2;
            }
        }
        wabpm_params Q;
        setup(&Q, M, d, k0, 1.2);
        double ne[8] = {0};
        const int nf = wabpm_fv_find_modes(&Q, &m2[0], nm, 500, 1e-9, &md[0], ne);
        const double ex[6] = {largest_root(f3, he1_eq), largest_root(f3, he1_eq), largest_root(f3, te0_eq),
                              largest_root(f3, tm0_eq), largest_root(f3, he2_eq), largest_root(f3, he2_eq)};
        static const char *const lab[6] = {"HE11x", "HE11y", "TE01", "TM01", "HE21a", "HE21b"};
        char det[256];
        std::snprintf(det, sizeof(det), "found %d (expected 6)", nf);
        check_true("vector modes : number of guided modes", nf == 6, det);
        double maxres = 0;
        for (int m = 0; (m < nf) && (m < 6); m++) {
            // 残差 |P x - mu x| / k0^2 を独立に計算する
            std::vector<cplx> px(MM), py(MM);
            const cplx *fx = &md[MM * 2 * m], *fy = fx + MM;
            wabpm_fv_apply_P(&Q, fx, fy, &m2[0], &px[0], &py[0]);
            const double mu = k0 * k0 * (ne[m] * ne[m] - Q.n0 * Q.n0);
            double r = 0, pey = 0, divr = 0, rotr = 0, tot = 0;
            for (size_t i = 0; i < MM; i++) {
                r += std::norm(px[i] - mu * fx[i]) + std::norm(py[i] - mu * fy[i]);
                pey += std::norm(fy[i]);
                const double x = coord((int)(i % M), M, d), y = coord((int)(i / M), M, d);
                const double rr = std::sqrt(x * x + y * y);
                divr += std::norm((x * fx[i] + y * fy[i]) / rr);    // 動径成分 Er
                rotr += std::norm((-y * fx[i] + x * fy[i]) / rr);   // 方位角成分 E_phi
                tot += std::norm(fx[i]) + std::norm(fy[i]);
            }
            maxres = std::max(maxres, std::sqrt(r / tot) / (k0 * k0));
            // 階段近似 (dx = a/16) の誤差は 1 次で、dx を半分にすると TE01 +4.0e-3 -> +2.5e-3、
            // TM01 +4.1e-3 -> +1.3e-3、HE21 +3.1e-3 -> +1.2e-3 と減ることを確認している
            std::snprintf(det, sizeof(det), "%.6f vs exact %.6f (err %+.1e, tol 5e-3), Er %.4f, Ephi %.4f, Ey %.4f",
                          ne[m], ex[m], ne[m] - ex[m], divr / tot, rotr / tot, pey / tot);
            bool shape = true;
            if (m == 0) shape = (pey / tot < 0.02);                 // x 偏波に揃えてある
            if (m == 1) shape = (pey / tot > 0.98);
            if (m == 2) shape = (rotr / tot > 0.99);                // TE01 : 方位角成分のみ
            if (m == 3) shape = (divr / tot > 0.99);                // TM01 : 動径成分のみ
            check_true(std::string("vector mode ") + lab[m], (std::fabs(ne[m] - ex[m]) < 5e-3) && shape, det);
        }
        std::snprintf(det, sizeof(det), "max residual %.1e, HE11 splitting %.1e", maxres, ne[0] - ne[1]);
        check_true("vector modes are eigenfunctions of P", (maxres < 1e-8) && (std::fabs(ne[0] - ne[1]) < 1e-9), det);

        // --- 12. 対称境界 : 1/4 領域の結果が全領域と一致する ---
        // Ex と Ey は鏡像面について逆のパリティを持つ。symx / symy は Ex のパリティ
        const int H = M / 2;
        const size_t HH = (size_t)H * H;
        std::vector<cplx> h2(HH);
        for (size_t i = 0; i < HH; i++) h2[i] = m2[(H + i % H) + (H + i / H) * M];
        // (a) 伝搬 1 ステップ。離散式が同じなので差は丸め (反復法では打ち切り 1e-10) だけになる
        static const struct { int wa; double damp, tol; const char *name; } eng[4] = {
            {0, 0, 1e-12, "paraxial"}, {0, 0.1, 1e-11, "evdamp"}, {1, 0, 1e-12, "wideangle 1"}, {2, 0.1, 1e-8, "wideangle 2"}};
        for (int e = 0; e < 4; e++) {
            double maxd = 0;
            for (int c = 0; c < 4; c++) {
                const int px = (c & 1) ? -1 : 1, py = (c & 2) ? -1 : 1;   // Ex のパリティ
                wabpm_params F, G;
                setup(&F, M, d, k0, 1.2);
                F.dz = 0.1e-6;
                F.wideangle = eng[e].wa;
                F.damp = eng[e].damp;
                G = F;
                G.Nx = G.Ny = H;
                G.symx = (px > 0) ? 1 : 2;
                G.symy = (py > 0) ? 1 : 2;
                std::vector<cplx> Fx(MM), Fy(MM), Gx(HH), Gy(HH);
                for (size_t i = 0; i < MM; i++) {
                    const double x = coord((int)(i % M), M, d) / f3.a, y = coord((int)(i / M), M, d) / f3.a;
                    const double ax = std::fabs(x), ay = std::fabs(y), g = std::exp(-(x * x) - (y * y));
                    const double sx = (x < 0) ? -1 : 1, sy = (y < 0) ? -1 : 1;
                    Fx[i] = g * cplx(1 + ax * ay, ay) * ((px < 0) ? sx : 1.0) * ((py < 0) ? sy : 1.0);
                    Fy[i] = g * cplx(ax, 0.5 - ay) * ((px < 0) ? 1.0 : sx) * ((py < 0) ? 1.0 : sy);
                }
                for (size_t i = 0; i < HH; i++) {
                    const size_t k = (H + i % H) + (H + i / H) * M;
                    Gx[i] = Fx[k];
                    Gy[i] = Fy[k];
                }
                wabpm_fv_step(&F, &Fx[0], &Fy[0], &m2[0]);
                wabpm_fv_step(&G, &Gx[0], &Gy[0], &h2[0]);
                for (size_t i = 0; i < HH; i++) {
                    const size_t k = (H + i % H) + (H + i / H) * M;
                    maxd = std::max(maxd, std::max(std::abs(Gx[i] - Fx[k]), std::abs(Gy[i] - Fy[k])));
                }
            }
            std::snprintf(det, sizeof(det), "max |quarter - full| = %.1e (4 parities, tol %.0e)", maxd, eng[e].tol);
            check_true(std::string("symmetry step : ") + eng[e].name, maxd < eng[e].tol, det);
        }
        // (b) モード : 6 本がパリティの組に分かれる。TE01 (E_phi だけ) は Ex ~ sin(phi) で (偶, 奇)、
        //     TM01 (Er だけ) は Ex ~ cos(phi) で (奇, 偶)。neff は全領域の値と一致する
        //     (HE21 の 2 本は正方格子では縮退が解け、片方ずつ TM01 / TE01 と同じ組に入る)
        static const int cls[4][5] = {{1, 1, 1, 0, -1}, {2, 2, 1, 1, -1}, {1, 2, 2, 2, 5}, {2, 1, 2, 3, 4}};
        static const char *const cname[4] = {"(HE11x)", "(HE11y)", "(TE01, HE21)", "(TM01, HE21)"};
        for (int c = 0; (c < 4) && (nf == 6); c++) {
            wabpm_params G = Q;
            G.Nx = G.Ny = H;
            G.symx = cls[c][0];
            G.symy = cls[c][1];
            double hn[4] = {0};
            std::vector<cplx> hm(HH * 2 * 4);
            const int nh = wabpm_fv_find_modes(&G, &h2[0], 4, 500, 1e-9, &hm[0], hn);
            double err = 0;
            for (int j = 0; (j < nh) && (j < cls[c][2]); j++) err = std::max(err, std::fabs(hn[j] - ne[cls[c][3 + j]]));
            std::snprintf(det, sizeof(det), "found %d (expected %d), neff %.6f %.6f, max diff to full %.1e",
                          nh, cls[c][2], hn[0], hn[1], err);
            check_true(std::string("symmetry modes ") + cname[c], (nh == cls[c][2]) && (err < 1e-8), det);
        }
    }

    // --- 13. 半ベクトルのモード (wabpm_sv_find_modes) ---
    // y に長いコア (厚さ 1.2um x 長さ 8um) では neff^2 = neff_slab^2 - (p pi/(k0 Leff))^2 (p = 1, 2, ...)
    // なので、(4 neff1^2 - neff2^2)/3 が平板の厳密解になる (pol = 1 : TM, pol = 2 : TE)
    {
        const int Mx = 64, My = 50;
        const double dx = 0.05e-6, dy = 0.2e-6, h = 0.6e-6, L = 4e-6;
        const double n1 = 1.45, n2 = 1.0;
        const size_t NN = (size_t)Mx * My;
        std::vector<cplx> m2(NN), md(NN * 4);
        for (size_t i = 0; i < NN; i++) {
            const double x = coord((int)(i % Mx), Mx, dx), y = coord((int)(i / Mx), My, dy);
            m2[i] = ((std::fabs(x) < h) && (std::fabs(y) < L)) ? n1 * n1 : n2 * n2;
        }
        for (int pol = 1; pol <= 2; pol++) {
            // 平板の偶モード : kappa tan(kappa h) = r gamma (TM : r = n1^2/n2^2, TE : r = 1)
            const double r = (pol == 1) ? (n1 * n1) / (n2 * n2) : 1.0;
            double lo = 1e-9, hi = std::min(M_PI / 2, h * k0 * std::sqrt(n1 * n1 - n2 * n2)) - 1e-9;
            for (int it = 0; it < 200; it++) {
                const double u = 0.5 * (lo + hi);
                const double w = std::sqrt(std::max(0.0, h * h * k0 * k0 * (n1 * n1 - n2 * n2) - u * u));
                if (u * std::tan(u) < r * w) lo = u; else hi = u;
            }
            const double slab = std::sqrt(n1 * n1 - (lo / (h * k0)) * (lo / (h * k0)));
            wabpm_params Q;
            setup(&Q, Mx, dx, k0, 1.3);
            Q.Ny = My;
            Q.dy = dy;
            Q.pol = pol;
            double ne[4] = {0};
            const int nf = wabpm_sv_find_modes(&Q, &m2[0], 4, 500, 1e-9, &md[0], ne);
            const double ext = std::sqrt((4 * ne[0] * ne[0] - ne[1] * ne[1]) / 3);
            char det[256];
            std::snprintf(det, sizeof(det), "found %d, neff %.6f %.6f -> %.6f vs exact slab %s %.6f (err %+.1e)",
                          nf, ne[0], ne[1], ext, (pol == 1) ? "TM0" : "TE0", slab, ext - slab);
            check_true(std::string("semi-vector modes : pol = ") + ((pol == 1) ? "x" : "y"),
                       (nf == 4) && (std::fabs(ext - slab) < 2e-3), det);
            double maxres = 0;
            for (int m = 0; m < nf; m++) {
                std::vector<cplx> px(NN);
                wabpm_apply_P(&Q, &md[NN * m], &m2[0], &px[0]);
                const double mu = k0 * k0 * (ne[m] * ne[m] - Q.n0 * Q.n0);
                double rr = 0;
                for (size_t i = 0; i < NN; i++) rr += std::norm(px[i] - mu * md[NN * m + i]);
                maxres = std::max(maxres, std::sqrt(rr) / (k0 * k0));
            }
            std::snprintf(det, sizeof(det), "max residual %.1e", maxres);
            check_true("semi-vector modes are eigenfunctions", maxres < 1e-8, det);
        }
    }

    // --- 14. Yee 格子 (yee = 1) ---
    // 円の内側の面積比で比誘電率を平均したセルを使う (入力の smooth と同じ)
    {
        auto disk = [](int Mx, int My, double d, double a, double e1, double e2, bool quarter) {
            std::vector<cplx> e((size_t)Mx * My);
            const int ns = 32;
            for (int iy = 0; iy < My; iy++) for (int ix = 0; ix < Mx; ix++) {
                int c = 0;
                for (int k = 0; k < ns * ns; k++) {
                    const double x = (ix - (quarter ? 0 : Mx / 2.0) + ((k % ns) + 0.5) / ns) * d;
                    const double y = (iy - (quarter ? 0 : My / 2.0) + ((k / ns) + 0.5) / ns) * d;
                    c += (x * x + y * y < a * a);
                }
                e[(size_t)iy * Mx + ix] = e2 + (e1 - e2) * c / (double)(ns * ns);
            }
            return e;
        };
        char det[256];
        const double e1 = 3.48 * 3.48;

        // (a) 一様媒質では従来の格子と同じ差分 (標準のラプラシアン) になる
        {
            const int Mx = 24, My = 20;
            const size_t NN = (size_t)Mx * My;
            std::vector<cplx> n2u(NN, cplx(2.1, -0.01)), ex(NN), ey(NN), p1(NN), p2(NN), q1(NN), q2(NN);
            for (size_t i = 0; i < NN; i++) { ex[i] = cplx(std::sin(1.0 + i), std::cos(2.0 * i)); ey[i] = cplx(std::cos(3.0 * i), 0.3); }
            for (int k = 0; k < My; k++) ex[(size_t)k * Mx] = 0.0;   // 領域の端の面
            for (int k = 0; k < Mx; k++) ey[k] = 0.0;
            wabpm_params Q;
            setup(&Q, Mx, dx, k0, 1.3);
            Q.Ny = My;
            wabpm_fv_apply_P(&Q, &ex[0], &ey[0], &n2u[0], &p1[0], &p2[0]);
            Q.yee = 1;
            wabpm_fv_apply_P(&Q, &ex[0], &ey[0], &n2u[0], &q1[0], &q2[0]);
            double e = 0, m = 0;
            for (size_t i = 0; i < NN; i++) {
                if (i % Mx > 0)      e = std::max(e, std::abs(p1[i] - q1[i]));
                if (i >= (size_t)Mx) e = std::max(e, std::abs(p2[i] - q2[i]));
                m = std::max(m, std::abs(p1[i]));
            }
            std::snprintf(det, sizeof(det), "max relative diff %.1e", e / m);
            check_true("yee : uniform medium = standard Laplacian", e < 1e-12 * m, det);
        }

        // (b) シリコン細線 (直径 500nm) の HE11。格子を細かくしても誤差が増えない
        const Fiber s5 = {3.48, 1.0, 0.25e-6, k0};
        const double x5 = largest_root(s5, he1_eq);
        for (int N5 = 36; N5 <= 60; N5 += 24) {
            const double d = 0.9e-6 / N5;
            const std::vector<cplx> e = disk(N5, N5, d, s5.a, e1, 1.0, false);
            double v[2][2] = {{0}};
            for (int y = 0; y < 2; y++) {
                wabpm_params Q;
                setup(&Q, N5, d, k0, 2.5);
                Q.yee = y;
                std::vector<cplx> md(e.size() * 4);
                wabpm_fv_find_modes(&Q, &e[0], 2, 500, 1e-9, &md[0], v[y]);
            }
            std::snprintf(det, sizeof(det), "exact %.5f, error x %+.1e, y %+.1e (collocated %+.1e)", x5,
                          v[1][0] / x5 - 1, v[1][1] / x5 - 1, v[0][0] / x5 - 1);
            check_true("yee : Si wire HE11, dx = " + std::to_string((int)(d * 1e9 + 0.5)) + "nm",
                       (std::fabs(v[1][0] / x5 - 1) < 1e-3) && (std::fabs(v[1][0] - v[1][1]) < 1e-6) && (v[0][0] / x5 - 1 > 1e-2), det);
        }

        // (c) 高次モードと鏡像面 : 直径 800nm、全領域と 1/4 領域
        {
            const Fiber s8 = {3.48, 1.0, 0.4e-6, k0};
            const double x8[4] = {largest_root(s8, he1_eq), largest_root(s8, te0_eq), largest_root(s8, he2_eq), largest_root(s8, tm0_eq)};
            const int F = 72, H = F / 2;
            const double d = 1.8e-6 / F;   // 半セル分の領域の端の違いが neff に出ない広さ
            const std::vector<cplx> e = disk(F, F, d, s8.a, e1, 1.0, false), h = disk(H, H, d, s8.a, e1, 1.0, true);
            wabpm_params Q;
            setup(&Q, F, d, k0, 3.0);
            Q.yee = 1;
            std::vector<cplx> md(e.size() * 12);
            double v[6] = {0};
            const int nf = wabpm_fv_find_modes(&Q, &e[0], 6, 500, 1e-9, &md[0], v);
            // 順番 : HE11 x2, TE01, HE21 x2 (正方格子で分裂), TM01 の neff を大きさで対応させる
            double er = 0;
            const double ref[6] = {x8[0], x8[0], x8[1], x8[2], x8[2], x8[3]};
            std::vector<double> rs(ref, ref + 6);
            std::sort(rs.rbegin(), rs.rend());
            for (int j = 0; j < 6; j++) er = std::max(er, std::fabs(v[j] / rs[j] - 1));
            std::snprintf(det, sizeof(det), "found %d, HE11 %.5f TE01 %.5f HE21 %.5f TM01 %.5f, max rel. error %.1e",
                          nf, x8[0], x8[1], x8[2], x8[3], er);
            check_true("yee : HE11 / TE01 / HE21 / TM01 of Si wire", (nf == 6) && (er < 5e-3), det);
            static const int cls[4][3] = {{1, 1, 1}, {2, 2, 1}, {1, 2, 2}, {2, 1, 2}};
            double em = 0;
            int total = 0;
            for (int c = 0; c < 4; c++) {
                wabpm_params G = Q;
                G.Nx = G.Ny = H;
                G.symx = cls[c][0];
                G.symy = cls[c][1];
                double w[2] = {0};
                std::vector<cplx> hm(h.size() * 4);
                const int nh = wabpm_fv_find_modes(&G, &h[0], cls[c][2], 500, 1e-9, &hm[0], w);
                total += nh;
                for (int j = 0; j < nh; j++) {
                    double b = 1;
                    for (int k = 0; k < 6; k++) b = std::min(b, std::fabs(v[k] - w[j]));
                    em = std::max(em, b);
                }
            }
            std::snprintf(det, sizeof(det), "%d modes in 4 parities, max diff to full domain %.1e", total, em);
            check_true("yee : mirror planes", (total == 6) && (em < 1e-8), det);
        }

        // (d) 伝搬 (近軸, n0 = neff) : モードの形と電力を保ち、コアの弱い吸収で exp(2 k0 Im(neff) z) で減衰する。
        //     Im(neff) = Im(e1) d(neff^2)/d(n1^2) / (2 neff) は厳密解の固有値方程式から求める
        {
            const int N5 = 36;
            const double d = 0.9e-6 / N5, ei = 1e-3, L = 20e-6;
            const std::vector<cplx> e = disk(N5, N5, d, s5.a, e1, 1.0, false);
            wabpm_params Q;
            setup(&Q, N5, d, k0, 2.5);
            Q.yee = 1;
            const size_t NN = e.size();
            std::vector<cplx> md(NN * 2);
            double v = 0;
            wabpm_fv_find_modes(&Q, &e[0], 1, 500, 1e-9, &md[0], &v);
            const Fiber up = {std::sqrt(e1 * 1.001), 1.0, s5.a, k0}, dn = {std::sqrt(e1 * 0.999), 1.0, s5.a, k0};
            const double vu = largest_root(up, he1_eq), vd = largest_root(dn, he1_eq);
            const double slope = (vu * vu - vd * vd) / (0.002 * e1);
            for (int lossy = 0; lossy < 2; lossy++) {
                std::vector<cplx> g(e), ex(md.begin(), md.begin() + NN), ey(md.begin() + NN, md.end());
                if (lossy) for (size_t i = 0; i < NN; i++) g[i] -= cplx(0, ei * (e[i].real() - 1) / (e1 - 1));
                wabpm_params P = Q;
                P.n0 = v;
                P.dz = 0.05e-6;
                P.damp = 0.6;   // シリコン細線で偽の成長が止まる強さ (ReadMe の evdamp)
                int bad = 0;
                for (int k = 0; k < (int)(L / P.dz + 0.5); k++) bad += (wabpm_fv_step(&P, &ex[0], &ey[0], &g[0]) < 0);
                double pw = 0;
                cplx ov = 0;
                for (size_t i = 0; i < NN; i++) {
                    pw += std::norm(ex[i]) + std::norm(ey[i]);
                    ov += std::conj(md[i]) * ex[i] + std::conj(md[NN + i]) * ey[i];
                }
                const double want = lossy ? std::exp(-k0 * ei * slope / v * L) : 1.0;
                std::snprintf(det, sizeof(det), "P = %.6f (expected %.6f), overlap %.8f, not converged %d", pw, want, std::norm(ov) / pw, bad);
                check_true(lossy ? "yee : absorption of the mode" : "yee : lossless propagation of the mode",
                           (std::fabs(pw - want) < (lossy ? 0.03 * (1 - want) : 1e-6)) && (std::norm(ov) / pw > 1 - 1e-6) && !bad, det);
            }
        }
    }

    // --- 15. 交差項の不動点反復が発散する条件 (シリコンの角柱、広角、dz = 0.02 um) ---
    //   1 ステップの式 A+ E' = A- E は dz の符号を変えると A+ と A- が入れ替わるので、進めて戻すと厳密に元の界になる。
    //   各ステップの連立方程式が解けていなければ戻らない (反復の判定は相対残差 1e-10)
    {
        const int M = 40;
        for (int yee = 0; yee < 2; yee++) {
            for (int wide = 0; wide < 2; wide++) {
                std::vector<cplx> g((size_t)M * M), ex(g.size()), ey(g.size());
                wabpm_params P = {};
                P.Nx = P.Ny = M;
                P.dx = P.dy = 0.04e-6;
                P.dz = wide ? 0.02e-6 : 0.4e-6;
                P.k0 = 2 * M_PI / 1.55e-6;
                P.n0 = 2.6;
                P.wideangle = wide;
                P.pol = WABPM_POL_FULL;
                P.yee = yee;
                for (int iy = 0; iy < M; iy++) {
                    for (int ix = 0; ix < M; ix++) {
                        const double x = (ix - 19.5) * P.dx, y = (iy - 19.5) * P.dy, r2 = (x * x + y * y) / (0.3e-6 * 0.3e-6);
                        const size_t i = (size_t)iy * M + ix;
                        g[i] = ((std::fabs(x) < 0.22e-6) && (std::fabs(y) < 0.3e-6)) ? 12.1104 : 1.0;
                        ex[i] = (ix > 0) ? std::exp(-r2) : 0.0;
                        ey[i] = (iy > 0) ? cplx(0, 0.6) * std::exp(-r2) : 0.0;
                    }
                }
                const std::vector<cplx> ex0(ex), ey0(ey);
                const int n1 = wabpm_fv_step(&P, &ex[0], &ey[0], &g[0]);
                P.dz = -P.dz;
                const int n2 = wabpm_fv_step(&P, &ex[0], &ey[0], &g[0]);
                double d = 0, m = 0;
                for (size_t i = 0; i < g.size(); i++) {
                    d += std::norm(ex[i] - ex0[i]) + std::norm(ey[i] - ey0[i]);
                    m += std::norm(ex0[i]) + std::norm(ey0[i]);
                }
                char nm[64], dt[128];
                std::snprintf(nm, sizeof(nm), "cross solve : %s%s, step and back", wide ? "wide-angle" : "paraxial", yee ? " (yee)" : "");
                std::snprintf(dt, sizeof(dt), "iterations %d / %d, error %.1e", n1, n2, std::sqrt(d / m));
                check_true(nm, (n1 > 0) && (n2 > 0) && (std::sqrt(d / m) < 1e-7), dt);
            }
        }
    }

    std::printf("\n%s : %d failure(s)\n", g_failures ? "FAILED" : "PASSED", g_failures);
    return g_failures ? 1 : 0;
}
