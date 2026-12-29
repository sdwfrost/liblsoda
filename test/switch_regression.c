#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "lsoda.h"

struct trial {
    double t, y;
    int rc, calls;
};

static int rhs(double t, double *y, double *dy, void *data)
{
    struct trial *trial = data;
    ++trial->calls;
    dy[0] = 1000. * (cos(t) - y[0]) - sin(t);
    return 0;
}

static struct trial solve(int task)
{
    struct trial trial = {0};
    double atol = 1e-8, rtol = 1e-6, target = 10.;
    struct lsoda_opt_t opt = {
        .itask = task, .tcrit = target, .mxstep = 100000, .atol = &atol, .rtol = &rtol
    };
    struct lsoda_context_t ctx = {.function = rhs, .data = &trial, .neq = 1, .state = 1};
    if (!lsoda_prepare(&ctx, &opt)) {
        lsoda_free(&ctx);
        return trial;
    }

    opt.h0 = 1e-7;
    for (int i = 0; i < 100000 && trial.t < target; ++i) {
        double previous = trial.t;
        trial.rc = lsoda(&ctx, &trial.y, &trial.t, target);
        if (trial.rc != 2 || trial.t <= previous)
            break;
    }
    free(ctx.error);
    ctx.error = NULL;
    lsoda_free(&ctx);
    return trial;
}

int main(void)
{
    struct trial endpoint = solve(4), steps = solve(5);
    double exact = cos(10.) - exp(-10000.);
    double difference = fabs(endpoint.y - steps.y);
    printf("endpoint rc=%d t=%.17g y=%.17g calls=%d\n", endpoint.rc, endpoint.t, endpoint.y, endpoint.calls);
    printf("one-step rc=%d t=%.17g y=%.17g calls=%d\n", steps.rc, steps.t, steps.y, steps.calls);
    printf("exact=%.17g difference=%.17g\n", exact, difference);
    return endpoint.rc != 2 || endpoint.t != 10. || steps.rc != 2 || steps.t != 10. ||
        !isfinite(endpoint.y) || !isfinite(steps.y) || fabs(endpoint.y - exact) > 1e-5 ||
        fabs(steps.y - exact) > 1e-5 || difference > 1024. * DBL_EPSILON;
}
