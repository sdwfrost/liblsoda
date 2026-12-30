/*
 * Regression tests for
 *  (1) a pending method switch surviving a one-step return, and
 *  (2) the automatic first Adams step on a problem that is stiff at t = 0.
 * Exit status is nonzero on failure.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "common.h"
#include "lsoda.h"

static int failures = 0;
#define CHECK(cond, ...) do { if (!(cond)) { failures++; printf("FAIL: " __VA_ARGS__); printf("\n"); } } while (0)

static long nfe;

/* Robertson chemical kinetics */
static int rober(double t, double *y, double *ydot, void *data)
{
	nfe++;
	ydot[0] = 1.0E4 * y[1] * y[2] - .04E0 * y[0];
	ydot[2] = 3.0E7 * y[1] * y[1];
	ydot[1] = -1.0 * (ydot[0] + ydot[2]);
	return 0;
}

struct run { int state; double t; double y[3]; int nst; long nfe; int meth; };

/* Integrate Robertson to tend (the same tout for both modes, since the
 * automatic first step depends on it).  With one_step = 0 a single itask 1
 * call is made, which interpolates back to tend after stepping past it.
 * With one_step = 1 itask 2 is used, which returns after every step until
 * t >= tend.  Both must take the same steps; the internal state at the last
 * step (tn, yh[1]) is recorded so that the interpolation does not matter. */
static struct run rober_run(int one_step, double tend)
{
	struct run r = {0};
	double atol[3] = {1e-6, 1e-10, 1e-6}, rtol[3] = {1e-4, 1e-4, 1e-4};
	double y[3] = {1.0, 0.0, 0.0}, t = 0.;
	struct lsoda_opt_t opt = {0};
	opt.rtol = rtol; opt.atol = atol;
	opt.itask = one_step ? 2 : 1;
	opt.mxstep = 100000;
	struct lsoda_context_t ctx = { .function = rober, .neq = 3, .data = NULL, .state = 1 };
	nfe = 0;
	if (!lsoda_prepare(&ctx, &opt)) { printf("prepare failed\n"); exit(2); }
	if (one_step) {
		int guard = 0;
		while (t < tend && ctx.state > 0 && guard++ < 100000)
			lsoda(&ctx, y, &t, tend);
	} else {
		lsoda(&ctx, y, &t, tend);
	}
	r.state = ctx.state; r.t = ctx.common->tn; r.nst = ctx.common->nst; r.nfe = nfe; r.meth = ctx.common->meth;
	for (int i = 0; i < 3; i++) r.y[i] = ctx.common->yh[1][i + 1];
	lsoda_free(&ctx);
	return r;
}

static void test_switch(void)
{
	const double tends[] = {4e2, 4e5, 4e8};
	for (int k = 0; k < 3; k++) {
		struct run b = rober_run(1, tends[k]);
		struct run a = rober_run(0, tends[k]);
		CHECK(a.state == 2 && b.state == 2, "robertson tend=%g states %d %d", tends[k], a.state, b.state);
		CHECK(a.t == b.t, "robertson tend=%g end times differ: %.17g %.17g", tends[k], a.t, b.t);
		CHECK(a.nst == b.nst, "robertson tend=%g step count differs: one call %d, one-step returns %d", tends[k], a.nst, b.nst);
		CHECK(a.nfe == b.nfe, "robertson tend=%g rhs calls differ: one call %ld, one-step returns %ld", tends[k], a.nfe, b.nfe);
		for (int i = 0; i < 3; i++)
			CHECK(fabs(a.y[i] - b.y[i]) <= 1e-12 * fabs(a.y[i]) + 1e-18,
			      "robertson tend=%g y[%d] differs: %.17g vs %.17g", tends[k], i, a.y[i], b.y[i]);
		CHECK(a.meth == 2, "robertson tend=%g expected a switch to the stiff method", tends[k]);
	}
}

/* y0' = -y0, y1' = -lam (y1 - 0.04 y0), y(0) on the slow manifold. */
static double lam;
static int slowfast(double t, double *y, double *d, void *data)
{
	d[0] = -y[0];
	d[1] = -lam * (y[1] - 0.04 * y[0]);
	return 0;
}

static void test_startup(double l, double rt, double at, double bound)
{
	double y[2] = {1.0, 0.04}, rtol[2] = {rt, rt}, atol[2] = {at, at}, t = 0.;
	struct lsoda_opt_t opt = {0};
	opt.rtol = rtol; opt.atol = atol; opt.itask = 1;
	struct lsoda_context_t ctx = { .function = slowfast, .neq = 2, .data = NULL, .state = 1 };
	lam = l;
	if (!lsoda_prepare(&ctx, &opt)) { printf("prepare failed\n"); exit(2); }
	lsoda(&ctx, y, &t, 5.0);
	double ex0 = exp(-5.), ex1 = 0.04 * exp(-5.);
	CHECK(ctx.state == 2, "startup lam=%g rtol=%g atol=%g: state %d at t=%g", l, rt, at, ctx.state, t);
	if (ctx.state == 2) {
		double s0 = fabs(y[0] - ex0) / (at + rt * ex0);
		double s1 = fabs(y[1] - ex1) / (at + rt * ex1);
		CHECK(s0 <= bound && s1 <= bound, "startup lam=%g: scaled errors %.3g %.3g exceed %g", l, s0, s1, bound);
	}
	lsoda_free(&ctx);
}

int main(void)
{
	test_switch();
	/* controls that already worked before the startup change */
	test_startup(1e3, 1e-1, 1e-4, 5.);
	test_startup(1e6, 1e-1, 1e-4, 5.);
	test_startup(1e6, 1e-4, 1e-7, 5.);
	/* stiff at t = 0: the automatic Adams step must recover */
	test_startup(1e9, 1e-1, 1e-4, 5.);
	test_startup(1e11, 1e-1, 1e-4, 5.);
	test_startup(4.44e11, 1e-1, 1e-4, 5.);
	test_startup(4.44e11, 1e-4, 1e-7, 5.);
	if (failures) { printf("%d check(s) failed\n", failures); return 1; }
	printf("all regression checks passed\n");
	return 0;
}
