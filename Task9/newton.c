#include "newton.h"

#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

static double norm_inf(const double *v, int n)
{
    double norm = 0.0;
    for (int i = 0; i < n; ++i)
        if (fabs(v[i]) > norm) norm = fabs(v[i]);
    return norm;
}

static num_status evaluate(system_func f, void *ctx,
                           const double *x, double *values, int n,
                           int *calls)
{
    ++*calls;
    if (!f(x, values, n, ctx)) return NUM_NONFINITE;
    for (int i = 0; i < n; ++i)
        if (!isfinite(values[i])) return NUM_NONFINITE;
    return NUM_OK;
}

/* F(x) can be supplied from Newton's current iteration to avoid
   computing it a second time for each numerical Jacobian. */
static num_status jacob_core(system_func f, void *ctx,
                             const double *x, const double *fbase,
                             int n, double *jac, int *calls)
{
    const size_t nn = (size_t)n;
    double *xp = malloc(nn * sizeof(*xp));
    double *base = malloc(nn * sizeof(*base));
    double *fp = malloc(nn * sizeof(*fp));
    double *work = malloc(nn * nn * sizeof(*work));
    if (!xp || !base || !fp || !work) {
        free(xp); free(base); free(fp); free(work);
        return NUM_ALLOCATION_FAILED;
    }
    memcpy(xp, x, nn * sizeof(*xp));
    num_status status = NUM_OK;
    if (fbase) memcpy(base, fbase, nn * sizeof(*base));
    else {
        status = evaluate(f, ctx, x, base, n, calls);
        if (status != NUM_OK) goto done;
    }

    for (int k = 0; k < n; ++k) {
        double h = sqrt(DBL_EPSILON) * fmax(1.0, fabs(x[k]));
        double xk = x[k] + h;
        if (!isfinite(xk) || xk == x[k]) {
            xk = x[k] - h;
            if (!isfinite(xk) || xk == x[k]) {
                status = NUM_OUT_OF_RANGE;
                goto done;
            }
        }
        xp[k] = xk;
        status = evaluate(f, ctx, xp, fp, n, calls);
        xp[k] = x[k];
        if (status != NUM_OK) goto done;
        long double step = (long double)xk - (long double)x[k];
        for (int i = 0; i < n; ++i) {
            long double v = ((long double)fp[i] - (long double)base[i]) / step;
            double d = (double)v;
            if (!isfinite(v) || !isfinite(d)) {
                status = NUM_OUT_OF_RANGE;
                goto done;
            }
            work[(size_t)i * nn + (size_t)k] = d;
        }
    }
    memcpy(jac, work, nn * nn * sizeof(*jac));

done:
    free(xp); free(base); free(fp); free(work);
    return status;
}

num_status jacob(system_func f, void *ctx, const double *x,
                 int n, double *jac, int *function_calls)
{
    if (!f || !x || !jac || n <= 0 || n > TASK9_MAX_N)
        return NUM_INVALID_ARGUMENT;
    for (int i = 0; i < n; ++i)
        if (!isfinite(x[i])) return NUM_INVALID_ARGUMENT;
    int calls = 0;
    num_status result = jacob_core(f, ctx, x, NULL, n, jac, &calls);
    if (function_calls) *function_calls = calls;
    return result;
}

num_status newt(system_func f, jac_func analytic_jac, void *ctx,
                const double *initial, int n, double tolerance,
                int max_iterations, double *answer, newton_stats *stats)
{
    if (!f || !initial || !answer || n <= 0 || n > TASK9_MAX_N
        || !isfinite(tolerance) || tolerance <= 0.0 || max_iterations <= 0)
        return NUM_INVALID_ARGUMENT;
    for (int i = 0; i < n; ++i)
        if (!isfinite(initial[i])) return NUM_INVALID_ARGUMENT;

    newton_stats st = {0, 0, 0, 0, 0, NAN};
    if (stats) *stats = st;
    const size_t nn = (size_t)n;
    double *x = malloc(nn * sizeof(*x));
    double *fx = malloc(nn * sizeof(*fx));
    double *trial = malloc(nn * sizeof(*trial));
    double *ftrial = malloc(nn * sizeof(*ftrial));
    double *rhs = malloc(nn * sizeof(*rhs));
    double *delta = malloc(nn * sizeof(*delta));
    double *J = malloc(nn * nn * sizeof(*J));
    if (!x || !fx || !trial || !ftrial || !rhs || !delta || !J) {
        free(x); free(fx); free(trial); free(ftrial);
        free(rhs); free(delta); free(J);
        return NUM_ALLOCATION_FAILED;
    }
    memcpy(x, initial, nn * sizeof(*x));
    num_status status = evaluate(f, ctx, x, fx, n, &st.function_calls);
    if (status != NUM_OK) goto done;
    st.residual_inf = norm_inf(fx, n);
    if (st.residual_inf <= tolerance) {
        memcpy(answer, x, nn * sizeof(*answer));
        goto done;
    }

    for (int iter = 0; iter < max_iterations; ++iter) {
        ++st.jacobian_calls;
        if (analytic_jac) {
            if (!analytic_jac(x, J, n, ctx)) {
                status = NUM_NONFINITE;
                goto done;
            }
            for (size_t k = 0; k < nn * nn; ++k)
                if (!isfinite(J[k])) {
                    status = NUM_NONFINITE;
                    goto done;
                }
        } else {
            status = jacob_core(f, ctx, x, fx, n, J, &st.function_calls);
            if (status != NUM_OK) goto done;
        }
        for (int i = 0; i < n; ++i) rhs[i] = -fx[i];
        ++st.linear_solves;
        status = gauss_pivot(J, rhs, n, delta);
        if (status != NUM_OK) goto done;

        /* Backtrack if the full Newton step increases the residual.
           Never accept a trial point solely because the step is tiny. */
        double alpha = 1.0;
        int accepted = 0;
        for (int k = 0; k < 40; ++k) {
            int valid = 1;
            for (int i = 0; i < n; ++i) {
                trial[i] = x[i] + alpha * delta[i];
                if (!isfinite(trial[i])) valid = 0;
            }
            if (valid) {
                status = evaluate(f, ctx, trial, ftrial, n,
                                  &st.function_calls);
                if (status == NUM_OK) {
                    double trial_norm = norm_inf(ftrial, n);
                    if (trial_norm < st.residual_inf) {
                        memcpy(x, trial, nn * sizeof(*x));
                        memcpy(fx, ftrial, nn * sizeof(*fx));
                        st.residual_inf = trial_norm;
                        ++st.iterations;
                        accepted = 1;
                        break;
                    }
                }
            }
            ++st.backtracks;
            alpha *= 0.5;
        }
        if (!accepted) {
            status = NUM_STAGNATION;
            goto done;
        }
        if (st.residual_inf <= tolerance) {
            memcpy(answer, x, nn * sizeof(*answer));
            status = NUM_OK;
            goto done;
        }
    }
    status = NUM_NO_CONVERGENCE;

done:
    if (stats) *stats = st;
    free(x); free(fx); free(trial); free(ftrial);
    free(rhs); free(delta); free(J);
    return status;
}
