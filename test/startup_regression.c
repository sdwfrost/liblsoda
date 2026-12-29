#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "lsoda.h"

struct problem {
    double lambda;
    double direction;
};

static int forced_decay(double t, double *y, double *dy, void *data)
{
    const struct problem *p = data;
    (void)t;
    dy[0] = p->direction * (1. - p->lambda * y[0]);
    dy[1] = p->direction * p->lambda * y[0];
    return 0;
}

static int discontinuous(double t, double *y, double *dy, void *data)
{
    (void)data;
    dy[0] = t == 0. ? 0. : (y[0] > 0. ? -1. : 1.) / t;
    dy[1] = 0.;
    return 0;
}

static int singular_error(double t, double *y, double *dy, void *data)
{
    (void)y;
    (void)data;
    dy[0] = t == 0. ? 0. : 1. / t;
    dy[1] = 0.;
    return 0;
}

static int check(const char *name, _lsoda_f rhs, struct problem *p, double start,
                 double h0, double hmin, double hmax, int mxstep,
                 double atol, double rtol, int expected)
{
    double t = start, y[2] = {0., 0.}, tout = start + p->direction;
    double absolute[2] = {atol, atol}, relative[2] = {rtol, rtol};
    struct lsoda_opt_t opt = {
        .itask = 1, .hmin = hmin, .hmax = hmax, .atol = absolute, .rtol = relative,
        .mxstep = mxstep
    };
    struct lsoda_context_t ctx = {
        .function = rhs, .data = p, .neq = 2, .state = 1
    };
    if (!lsoda_prepare(&ctx, &opt)) {
        lsoda_free(&ctx);
        return 1;
    }

    opt.h0 = h0;
    int rc = lsoda(&ctx, y, &t, tout);
    double exact_fast = -expm1(-p->lambda) / p->lambda;
    double exact_slow = 1. - exact_fast;
    printf("%s rc=%d state=%d t=%.17g y=(%.17g,%.17g) exact=(%.17g,%.17g)\n",
           name, rc, ctx.state, t, y[0], y[1], exact_fast, exact_slow);
    int fail = rc != expected || ctx.state != rc;
    if (expected == 2) {
        fail |= t != tout || !isfinite(y[0]) || !isfinite(y[1]);
        fail |= fabs(y[0] - exact_fast) > atol + rtol * exact_fast;
        fail |= fabs(y[1] - exact_slow) > atol + rtol * exact_slow;
    } else if (expected == -1) {
        fail |= !(t > start && t < tout) || !isfinite(y[0]) || !isfinite(y[1]);
        fail |= ctx.error == NULL;
    } else {
        fail |= t != start || fabs(y[0]) > atol || fabs(y[1]) > atol || ctx.error == NULL;
    }
    free(ctx.error);
    ctx.error = NULL;
    lsoda_free(&ctx);
    return fail;
}

int main(void)
{
    struct problem stiff = {4.441e11, 1.}, decay = {1., 1.}, backward = {4.441e11, -1.};
    int fail = 0;
    fail |= check("automatic-stiff", forced_decay, &stiff, 0., 0., 0., 0., 100000, 1e-4, 0.1, 2);
    fail |= check("automatic-stiff-backward", forced_decay, &backward, 1., 0., 0., 0., 100000, 1e-4, 0.1, 2);
    fail |= check("automatic-decay-hmax", forced_decay, &decay, 0., 0., 0., 0.01, 100000, 1e-9, 1e-7, 2);
    fail |= check("explicit-stiff-small", forced_decay, &stiff, 0., 1e-13, 0., 0., 100000, 1e-4, 0.1, 2);
    fail |= check("explicit-stiff-large", forced_decay, &stiff, 0., 0.003, 0., 0., 100000, 1e-4, 0.1, -5);
    fail |= check("automatic-stiff-floor", forced_decay, &stiff, 0., 0., 1e-6, 0., 100000, 1e-4, 0.1, -5);
    fail |= check("no-fixed-point", discontinuous, &decay, 0., 0., 0., 0., 100000, 1e-6, 1e-6, -5);
    fail |= check("persistent-error-test", singular_error, &decay, 0., 0., 0., 0., 100000, 1e-6, 1e-6, -4);
    fail |= check("step-budget", forced_decay, &decay, 0., 0., 0., 0., 1, 1e-9, 1e-7, -1);
    return fail;
}
