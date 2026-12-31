/*
test_finc.c

include/finc.h (FDTD 版の平面波入射の波形) の単体テスト。

散乱界の更新式は dfi を「1 ステップの増分 fi(t) - fi(t - dt)」として使う。dfi は微分なので、
区間の中央 t - dt/2 で評価したときだけ増分と 2 次精度で一致する。区間の端 t で評価すると
1 次の誤差が残り、誘電体の透過波が時間刻みに比例して大きく出る (実際にあった誤り)。
*/

#include <math.h>
#include <stdio.h>

typedef double real_t;
#include "finc.h"

static int failures = 0;

static void check_true(const char *name, int ok, double value)
{
	printf("%s %s (%.3e)\n", ok ? "[OK]" : "[NG]", name, value);
	if (!ok) failures++;
}

/* dfi と増分 fi(t) - fi(t - dt) の差の最大値 (パルス全体、増分の最大値で割る) */
static double increment_error(double dt)
{
	const double r0[3] = {0.1, -0.2, 0.3};
	const double ri[3] = {0.6, 0.0, 0.8};
	const double ai = 1.0e10, fc = 2.0;
	const double t0 = (0.05 * 0.6 + 0.02 * 0.8) / 2.99792458e8; /* 観測点までの遅れ */
	double err = 0, peak = 0;
	int n;
	for (n = -300; n <= 300; n++) {
		const double t = t0 + 0.01 * n / ai;
		double f1, f0, d1, d0;
		finc(0.15, 0.0, 0.32, t, r0, ri, fc, ai, dt, &f1, &d1);
		finc(0.15, 0.0, 0.32, t - dt, r0, ri, fc, ai, dt, &f0, &d0);
		if (fabs(d1 - (f1 - f0)) > err) err = fabs(d1 - (f1 - f0));
		if (fabs(f1 - f0) > peak) peak = fabs(f1 - f0);
	}
	return err / peak;
}

int main(void)
{
	/* 中央差分の打ち切り誤差は (ai dt)^2 |f'''| / 24 <= 0.25 (ai dt)^2 (f''' の最大は 6)。
	   端の微分なら ai dt の 1 乗で 1e-2 程度になる */
	const double e1 = increment_error(1.0e-12);   /* ai dt = 0.01 */
	const double e2 = increment_error(2.0e-12);
	check_true("dfi = fi(t) - fi(t - dt)", e1 < 0.3e-4, e1);
	check_true("2nd order in dt (ratio 4)", e2 / e1 > 3.8 && e2 / e1 < 4.2, e2 / e1);
	if (failures == 0) printf("All tests PASSED\n");
	return failures;
}
