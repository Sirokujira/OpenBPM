/*
test_wabpm.cpp

一般化 BPM 伝搬カーネル (bpm/wabpm.cpp の wabpm_step) の単体テスト。
外部テストフレームワークに依存しない自己完結ハーネス。

検証内容 (いずれも解析解との比較):
  1. 自由空間ガウシアンビームの回折 (近軸)  : w(z) = w0 sqrt(1 + (z/zR)^2)
  2. 損失なし自由空間でのエネルギー保存 (近軸): sum|E|^2 = const
  3. 一様吸収媒質での強度減衰              : P(z)/P(0) = exp(-2 k0 n'' z)
  4. 広角 (Pade(1,1)) パスでの回折         : 近軸領域では w(z) に一致
  5. 半ベクトル差分の一様媒質での整合       : pol=x/y はスカラーと一致 (Stern が標準ラプラシアンに帰着)
  6. 斜め (x, y 両方) に傾いたビームの重心移動 : ADI 分離の誤差と、分離しない広角
  7. 分離しない広角の電力保存 (高コントラスト・スカラー) と吸収

失敗が 1 件でもあれば終了コード 1 を返す (CTest 連携用)。
*/

#include "bpm/wabpm.h"

#include <complex>
#include <vector>
#include <cmath>
#include <cstdio>
#include <string>

typedef std::complex<double> cplx;

static int g_failures = 0;

// 相対誤差での合否判定
static void check_close(const std::string &name, double got, double expected,
                        double rtol)
{
    const double denom = (std::fabs(expected) > 1e-300) ? std::fabs(expected) : 1.0;
    const double relerr = std::fabs(got - expected) / denom;
    const bool ok = (relerr <= rtol);
    std::printf("[%s] %-44s got=%.6g expected=%.6g relerr=%.3g (tol=%.3g)\n",
                ok ? " OK " : "FAIL", name.c_str(), got, expected, relerr, rtol);
    if (!ok) g_failures++;
}

static void check_true(const std::string &name, bool cond, const std::string &detail)
{
    std::printf("[%s] %-44s %s\n", cond ? " OK " : "FAIL", name.c_str(), detail.c_str());
    if (!cond) g_failures++;
}

// 中心化座標 (グリッド中心を原点)
static inline double coord(long i, long N, double d)
{
    return (static_cast<double>(i) - (N - 1) / 2.0) * d;
}

// 強度の 2 次モーメントからビーム幅 w を推定 (I ∝ exp(-2 r^2/w^2) -> <x^2> = w^2/4)
static double beam_width(const std::vector<cplx> &E, int Nx, int Ny, double dx)
{
    double sumI = 0.0, sumX2 = 0.0;
    for (int iy = 0; iy < Ny; iy++) {
        for (int ix = 0; ix < Nx; ix++) {
            const double I = std::norm(E[ix + iy * Nx]);
            const double x = coord(ix, Nx, dx);
            sumI += I;
            sumX2 += x * x * I;
        }
    }
    return 2.0 * std::sqrt(sumX2 / sumI);
}

static double total_power(const std::vector<cplx> &E)
{
    double p = 0.0;
    for (const cplx &e : E) p += std::norm(e);
    return p;
}

// 一様な複素比誘電率 n2 = (nr - i*ni)^2 を生成
static std::vector<cplx> uniform_n2(int Nx, int Ny, double nr, double ni)
{
    const cplx n(nr, -ni);            // 損失は負の虚部 (wabpm.h の規約)
    return std::vector<cplx>((size_t)Nx * Ny, n * n);
}

// ガウシアンビーム初期値 (field 1/e 半径 = w0)
static std::vector<cplx> gaussian(int Nx, int Ny, double dx, double dy, double w0)
{
    std::vector<cplx> E((size_t)Nx * Ny);
    for (int iy = 0; iy < Ny; iy++) {
        for (int ix = 0; ix < Nx; ix++) {
            const double x = coord(ix, Nx, dx);
            const double y = coord(iy, Ny, dy);
            E[ix + iy * Nx] = std::exp(-(x * x + y * y) / (w0 * w0));
        }
    }
    return E;
}

static wabpm_params make_params(int Nx, int Ny, double dx, double dy, double dz,
                                double k0, double n0, int wideangle, int pol)
{
    wabpm_params W;
    W.Nx = Nx; W.Ny = Ny;
    W.dx = dx; W.dy = dy; W.dz = dz;
    W.k0 = k0; W.n0 = n0;
    W.wideangle = wideangle; W.pol = pol;
    W.symx = 0; W.symy = 0;
    return W;
}

// 自由空間ガウシアン回折テスト (wideangle = 0/1 で共用)
static void test_diffraction(int wideangle)
{
    const std::string tag = wideangle ? "diffraction(wideangle)" : "diffraction(paraxial)";
    const int Nx = 128, Ny = 128;
    const double lambda = 1.0e-6;
    const double n0 = 1.0;
    const double k0 = 2.0 * M_PI / lambda;
    const double w0 = 10.0e-6;
    const double dx = 200.0e-6 / Nx;     // 領域 200um (ビーム幅に対し十分広い)
    const double dy = dx;
    const double dz = 1.0e-6;

    const double zR = 0.5 * k0 * n0 * w0 * w0;   // レイリー長
    const int nstep = static_cast<int>(zR / dz); // z = zR まで伝搬
    const double z = nstep * dz;

    wabpm_params W = make_params(Nx, Ny, dx, dy, dz, k0, n0, wideangle, 0);
    std::vector<cplx> E = gaussian(Nx, Ny, dx, dy, w0);
    const std::vector<cplx> n2 = uniform_n2(Nx, Ny, n0, 0.0);

    for (int s = 0; s < nstep; s++) wabpm_step(&W, E.data(), n2.data());

    const double w_num = beam_width(E, Nx, Ny, dx);
    const double w_ana = w0 * std::sqrt(1.0 + (z / zR) * (z / zR));
    check_close(tag, w_num, w_ana, 0.05);
}

// 損失なし自由空間でのエネルギー保存 (近軸 ADI のユニタリ性)
static void test_energy_conservation()
{
    const int Nx = 128, Ny = 128;
    const double lambda = 1.0e-6;
    const double n0 = 1.45;
    const double k0 = 2.0 * M_PI / lambda;
    const double w0 = 12.0e-6;
    const double dx = 240.0e-6 / Nx;
    const double dy = dx;
    const double dz = 1.0e-6;
    const int nstep = 100;

    wabpm_params W = make_params(Nx, Ny, dx, dy, dz, k0, n0, 0, 0);
    std::vector<cplx> E = gaussian(Nx, Ny, dx, dy, w0);
    const std::vector<cplx> n2 = uniform_n2(Nx, Ny, n0, 0.0);

    const double p0 = total_power(E);
    for (int s = 0; s < nstep; s++) wabpm_step(&W, E.data(), n2.data());
    const double p1 = total_power(E);

    check_close("energy_conservation", p1 / p0, 1.0, 0.01);
}

// 一様吸収媒質での強度減衰 (回折はビーム全体の電力を保存するため、減衰のみが効く)
static void test_absorption()
{
    const int Nx = 96, Ny = 96;
    const double lambda = 1.55e-6;
    const double n0 = 1.45;
    const double k0 = 2.0 * M_PI / lambda;
    const double w0 = 12.0e-6;
    const double dx = 240.0e-6 / Nx;
    const double dy = dx;
    const double dz = 1.0e-6;
    const double kappa = 2.0e-4;     // n'' (吸収)
    const int nstep = 200;
    const double z = nstep * dz;

    wabpm_params W = make_params(Nx, Ny, dx, dy, dz, k0, n0, 0, 0);
    std::vector<cplx> E = gaussian(Nx, Ny, dx, dy, w0);
    const std::vector<cplx> n2 = uniform_n2(Nx, Ny, n0, kappa);

    const double p0 = total_power(E);
    for (int s = 0; s < nstep; s++) wabpm_step(&W, E.data(), n2.data());
    const double p1 = total_power(E);

    const double ratio_ana = std::exp(-2.0 * k0 * kappa * z);
    check_close("absorption_decay", p1 / p0, ratio_ana, 0.02);
}

// 曲げ (等価屈折率法) : 一様媒質 + n(x) = n0*exp(x/RoC) では
// ビーム重心が円弧 (レイ) を描く : <x>(z) = z^2/(2*RoC) (Ehrenfest の定理)
static void test_bend_deflection()
{
    const int Nx = 192, Ny = 64;
    const double lambda = 1.55e-6;
    const double n0 = 1.444;
    const double k0 = 2.0 * M_PI / lambda;
    const double w0 = 8.0e-6;
    // 誤差は横方向の離散化が支配する (dx^2 で縮む)。以前の dx = dy = 1.5um
    // (w0 の約 1/5) では -1.99% と許容 2% ぎりぎりだったため 0.75um にした。
    // 領域幅は偏向 (4um) とビーム拡がり (z = 400um で w ~ 19um) に対し十分広い
    const double dx = 144.0e-6 / Nx;
    const double dy = 48.0e-6 / Ny;
    const double dz = 1.0e-6;
    const double RoC = 20.0e-3;
    const int nstep = 400;
    const double z = nstep * dz;

    wabpm_params W = make_params(Nx, Ny, dx, dy, dz, k0, n0, 0, 0);
    std::vector<cplx> E((size_t)Nx * Ny);
    for (int iy = 0; iy < Ny; iy++) {
        for (int ix = 0; ix < Nx; ix++) {
            const double x = coord(ix, Nx, dx);
            const double y = coord(iy, Ny, dy);
            E[ix + (long)iy * Nx] = std::exp(-(x * x + y * y) / (w0 * w0));
        }
    }
    // 等価屈折率 (solve_bpm の曲げ変換と同じ, rho_e = 0)
    std::vector<cplx> n2((size_t)Nx * Ny);
    for (int iy = 0; iy < Ny; iy++) {
        for (int ix = 0; ix < Nx; ix++) {
            const double x = coord(ix, Nx, dx);
            const double n = n0 * std::exp(x / RoC);
            n2[ix + (long)iy * Nx] = cplx(n * n, 0.0);
        }
    }

    for (int s = 0; s < nstep; s++) wabpm_step(&W, E.data(), n2.data());

    // x 重心
    double sumI = 0, sumX = 0;
    for (int iy = 0; iy < Ny; iy++) {
        for (int ix = 0; ix < Nx; ix++) {
            const double I = std::norm(E[ix + (long)iy * Nx]);
            sumI += I;
            sumX += coord(ix, Nx, dx) * I;
        }
    }
    const double xc_num = sumX / sumI;
    const double xc_ana = z * z / (2.0 * RoC);
    check_close("bend_deflection", xc_num, xc_ana, 0.02);
}

// 半ベクトル差分 (Stern) は一様媒質では標準ラプラシアンに帰着する
static void test_semivectorial_uniform()
{
    const int Nx = 64, Ny = 64;
    const double lambda = 1.55e-6;
    const double n0 = 1.45;
    const double k0 = 2.0 * M_PI / lambda;
    const double w0 = 10.0e-6;
    const double dx = 160.0e-6 / Nx;
    const double dy = dx;
    const double dz = 1.0e-6;
    const int nstep = 50;

    const std::vector<cplx> n2 = uniform_n2(Nx, Ny, n0, 0.0);
    const std::vector<cplx> E0 = gaussian(Nx, Ny, dx, dy, w0);

    auto run = [&](int pol) {
        wabpm_params W = make_params(Nx, Ny, dx, dy, dz, k0, n0, 0, pol);
        std::vector<cplx> E = E0;
        for (int s = 0; s < nstep; s++) wabpm_step(&W, E.data(), n2.data());
        return E;
    };

    const std::vector<cplx> Es = run(0);   // scalar
    const std::vector<cplx> Ex = run(1);   // x 偏波 (半ベクトル)
    const std::vector<cplx> Ey = run(2);   // y 偏波 (半ベクトル)

    double maxdiff_x = 0.0, maxdiff_y = 0.0;
    for (size_t i = 0; i < Es.size(); i++) {
        maxdiff_x = std::max(maxdiff_x, std::abs(Ex[i] - Es[i]));
        maxdiff_y = std::max(maxdiff_y, std::abs(Ey[i] - Es[i]));
    }
    check_true("semivectorial==scalar (uniform, x)", maxdiff_x < 1e-9,
               "max|Ex-Es| = " + std::to_string(maxdiff_x));
    check_true("semivectorial==scalar (uniform, y)", maxdiff_y < 1e-9,
               "max|Ey-Es| = " + std::to_string(maxdiff_y));
}

// 斜め 45 度方位に傾いたビームの重心の傾き d<x>/dz (一様媒質)。
// 伝搬定数 β(kx, ky) に対し d<x>/dz = -∂β/∂kx なので、s = sinθ, kx = ky = k s/√2 で
//   厳密                       : tanθ/√2
//   Pade(1,1)                  : (s/√2)/(1 - s²/4)²
//   Pade(1,1) の x/y 分離 (ADI) : (s/√2)/(1 - s²/8)²   (交差項が抜ける)
// 実際には差分の離散分散 (固有値 -(2/dx)² sin²(kx dx/2)) と dz の離散化が加わるので、
// それらを含む 1 ステップの位相を解析的に書いて理論値とする。
// ビームは角度広がり (~λ/(πw0)) を持つので、理論値は初期スペクトルで平均する。
static void test_diagonal_tilt()
{
    const int N = 160;
    const double lambda = 1.0e-6, k0 = 2.0 * M_PI / lambda, n0 = 1.0;
    const double dx = 0.2e-6, dz = 0.25e-6, w0 = 4e-6;
    const double th = 20.0 * M_PI / 180.0, kt = k0 * n0 * std::sin(th) / std::sqrt(2.0);
    const int nstep = 40;
    const double c = 1.0 / (4 * k0 * k0 * n0 * n0), h = k0 * n0 * dz;

    // 1 ステップの位相 φ(p) = 2 atan2(c h p, 1 + c p), p = 差分ラプラシアンの固有値
    // から重心の傾き -(1/dz) dφ/dkx を数値微分で求め、|E(kx,ky)|² で平均する
    auto lap = [&](double k) { const double s = 2 / dx * std::sin(0.5 * k * dx); return -s * s; };
    auto phase = [&](double kx, double ky, int wa) {
        auto f = [&](double p) { return 2 * std::atan2(c * h * p, 1 + c * p); };
        return (wa == 2) ? f(lap(kx) + lap(ky)) : (f(lap(kx)) + f(lap(ky)));
    };
    auto theory = [&](int wa) {
        double sw = 0, sv = 0;
        for (int i = -20; i <= 20; i++) {
            for (int j = -20; j <= 20; j++) {
                const double qx = i * 0.2 / w0, qy = j * 0.2 / w0;
                const double w = std::exp(-0.5 * (qx * qx + qy * qy) * w0 * w0);
                const double e = 1e-4 * k0;
                sv += w * (phase(kt + qx - e, kt + qy, wa) - phase(kt + qx + e, kt + qy, wa)) / (2 * e * dz);
                sw += w;
            }
        }
        return sv / sw;
    };

    for (int wa = 1; wa <= 2; wa++) {
        wabpm_params W = make_params(N, N, dx, dx, dz, k0, n0, wa, 0);
        std::vector<cplx> E = gaussian(N, N, dx, dx, w0);
        for (int iy = 0; iy < N; iy++) {
            for (int ix = 0; ix < N; ix++) {
                E[ix + iy * N] *= std::polar(1.0, -kt * (coord(ix, N, dx) + coord(iy, N, dx)));
            }
        }
        const std::vector<cplx> n2 = uniform_n2(N, N, n0, 0.0);
        const double p0 = total_power(E);
        bool conv = true;
        for (int s = 0; s < nstep; s++) conv = (wabpm_step(&W, E.data(), n2.data()) > 0) && conv;
        double sx = 0, sy = 0;
        for (int iy = 0; iy < N; iy++) {
            for (int ix = 0; ix < N; ix++) {
                sx += coord(ix, N, dx) * std::norm(E[ix + iy * N]);
                sy += coord(iy, N, dx) * std::norm(E[ix + iy * N]);
            }
        }
        const double p = total_power(E), z = nstep * dz;
        const std::string tag = (wa == 2) ? "diagonal tilt (unsplit)" : "diagonal tilt (ADI split)";
        // 理論値が離散分散込みなので一致は 1e-5 で要求できる (分離の有無の差は 2.9%)
        check_close(tag + " d<x>/dz", sx / p / z, theory(wa), 1e-5);
        check_close(tag + " d<y>/dz", sy / p / z, theory(wa), 1e-5);
        if (wa == 2) {
            check_true(tag + " converged", conv, "");
            check_close(tag + " power", p / p0, 1.0, 1e-7);
        }
    }
}

// 分離しない広角 : 実対称の演算子では Cayley 型 (d- = conj(d+)) でユニタリ。
// 高コントラスト (1.45 / 空気) でも電力は保存する (ADI 分離では Px, Py が非可換で崩れる)。
// 一様吸収媒質では P/P0 = exp(-2 k0 n'' z)
static void test_unsplit_power()
{
    const int N = 64;
    const double k0 = 2.0 * M_PI / 1.55e-6, dx = 0.0625e-6;
    wabpm_params W = make_params(N, N, dx, dx, 0.25e-6, k0, 1.2, 2, 0);
    std::vector<cplx> n2((size_t)N * N), E = gaussian(N, N, dx, dx, 0.5e-6);
    for (int iy = 0; iy < N; iy++) {
        for (int ix = 0; ix < N; ix++) {
            const double x = coord(ix, N, dx), y = coord(iy, N, dx);
            n2[ix + iy * N] = (x * x + y * y < 0.25e-12) ? 1.45 * 1.45 : 1.0;
        }
    }
    const double p0 = total_power(E);
    bool conv = true;
    for (int s = 0; s < 40; s++) conv = (wabpm_step(&W, E.data(), n2.data()) > 0) && conv;
    check_true("unsplit high contrast converged", conv, "");
    // 1 ステップの相対残差 1e-10 × 40 ステップに、行列の条件数の分の余裕を見て 1e-6
    check_close("unsplit high contrast power", total_power(E) / p0, 1.0, 1e-6);

    const double kappa = 2.0e-4, n0 = 1.45;
    wabpm_params A = make_params(N, N, 2.5e-6, 2.5e-6, 1.0e-6, k0, n0, 2, 0);
    const std::vector<cplx> na = uniform_n2(N, N, n0, kappa);
    E = gaussian(N, N, 2.5e-6, 2.5e-6, 12e-6);
    const double a0 = total_power(E);
    for (int s = 0; s < 100; s++) wabpm_step(&A, E.data(), na.data());
    check_close("unsplit absorption", total_power(E) / a0, std::exp(-2 * k0 * kappa * 100e-6), 1e-3);
}

int main()
{
    std::printf("=== wabpm_step unit tests ===\n");
    test_diffraction(0);
    test_diffraction(1);
    test_energy_conservation();
    test_absorption();
    test_bend_deflection();
    test_semivectorial_uniform();
    test_diagonal_tilt();
    test_unsplit_power();

    std::printf("\n%d failure(s).\n", g_failures);
    return g_failures == 0 ? 0 : 1;
}
