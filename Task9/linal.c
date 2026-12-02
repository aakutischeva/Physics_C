#include "linal.h"

#include <math.h>
#include <stddef.h>
#include <stdlib.h>

const char *num_status_message(num_status status)
{
    switch (status) {
    case NUM_OK: return "ok";
    case NUM_INVALID_ARGUMENT: return "invalid argument";
    case NUM_NONFINITE: return "non-finite function value or coefficient";
    case NUM_SINGULAR: return "singular Jacobian or matrix";
    case NUM_NO_CONVERGENCE: return "maximum iterations reached";
    case NUM_ALLOCATION_FAILED: return "memory allocation failed";
    case NUM_OUT_OF_RANGE: return "numeric range exceeded";
    case NUM_STAGNATION: return "Newton step could not reduce residual";
    default: return "unknown error";
    }
}

num_status gauss_pivot(const double *a, const double *b, int n, double *x)
{
    if (!a || !b || !x || n <= 0 || n > TASK9_MAX_N)
        return NUM_INVALID_ARGUMENT;

    const size_t nn = (size_t)n;
    long double *m = malloc(nn * nn * sizeof(*m));
    long double *r = malloc(nn * sizeof(*r));
    long double *sol = malloc(nn * sizeof(*sol));
    if (!m || !r || !sol) {
        free(m);
        free(r);
        free(sol);
        return NUM_ALLOCATION_FAILED;
    }
    num_status status = NUM_OK;
    for (size_t i = 0; i < nn; ++i) {
        if (!isfinite(b[i])) { status = NUM_NONFINITE; goto done; }
        r[i] = (long double)b[i];
        for (size_t j = 0; j < nn; ++j) {
            double v = a[i * nn + j];
            if (!isfinite(v)) { status = NUM_NONFINITE; goto done; }
            m[i * nn + j] = (long double)v;
        }
    }

    for (size_t k = 0; k < nn; ++k) {
        /* Partial pivoting: largest absolute value in the current column. */
        size_t p = k;
        long double pivot_abs = fabsl(m[k * nn + k]);
        for (size_t i = k + 1; i < nn; ++i) {
            long double v = fabsl(m[i * nn + k]);
            if (v > pivot_abs) { p = i; pivot_abs = v; }
        }
        if (pivot_abs == 0.0L) { status = NUM_SINGULAR; goto done; }
        if (p != k) {
            for (size_t j = k; j < nn; ++j) {
                long double t = m[k * nn + j];
                m[k * nn + j] = m[p * nn + j];
                m[p * nn + j] = t;
            }
            long double t = r[k]; r[k] = r[p]; r[p] = t;
        }
        for (size_t i = k + 1; i < nn; ++i) {
            long double factor = m[i * nn + k] / m[k * nn + k];
            m[i * nn + k] = 0.0L;
            for (size_t j = k + 1; j < nn; ++j)
                m[i * nn + j] -= factor * m[k * nn + j];
            r[i] -= factor * r[k];
            if (!isfinite(r[i])) { status = NUM_OUT_OF_RANGE; goto done; }
        }
    }
    for (int i = n - 1; i >= 0; --i) {
        long double s = r[i];
        for (int j = i + 1; j < n; ++j)
            s -= m[(size_t)i * nn + (size_t)j] * sol[j];
        if (m[(size_t)i * nn + (size_t)i] == 0.0L) {
            status = NUM_SINGULAR;
            goto done;
        }
        sol[i] = s / m[(size_t)i * nn + (size_t)i];
        double cast = (double)sol[i];
        if (!isfinite(sol[i]) || !isfinite(cast)
            || (sol[i] != 0.0L && cast == 0.0)) {
            status = NUM_OUT_OF_RANGE;
            goto done;
        }
    }
    /* Atomic result: original RHS may alias x and is still available. */
    for (size_t i = 0; i < nn; ++i)
        x[i] = (double)sol[i];

done:
    free(m);
    free(r);
    free(sol);
    return status;
}
