#include "linal.h"

#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>

const char *linal_status_message(LinalStatus status)
{
    switch (status) {
    case LINAL_OK: return "success";
    case LINAL_INVALID_ARGUMENT: return "invalid argument";
    case LINAL_OUT_OF_MEMORY: return "memory allocation failure";
    case LINAL_SINGULAR: return "zero or unusable pivot";
    case LINAL_NUMERIC_ERROR: return "nonfinite or unrepresentable result";
    default: return "unknown error";
    }
}

static int fits_double(long double value)
{
    return isfinite(value) && fabsl(value) <= (long double)DBL_MAX;
}

LinalStatus tridiag_checked(const double *a, const double *b,
                            const double *c, const double *d,
                            double *sol, int n)
{
    long double *cp = NULL;
    long double *dp = NULL;
    long double *result = NULL;
    LinalStatus status = LINAL_OK;
    size_t count;
    int i;

    if (!a || !b || !c || !d || !sol || n < 1)
        return LINAL_INVALID_ARGUMENT;
    count = (size_t)n;
    if (count > SIZE_MAX / sizeof(long double))
        return LINAL_INVALID_ARGUMENT;

    for (i = 0; i < n; ++i) {
        if (!isfinite(b[i]) || !isfinite(d[i]) ||
            (i > 0 && !isfinite(a[i])) ||
            (i < n - 1 && !isfinite(c[i])))
            return LINAL_INVALID_ARGUMENT;
    }

    cp = malloc(count * sizeof(*cp));
    dp = malloc(count * sizeof(*dp));
    result = malloc(count * sizeof(*result));
    if (!cp || !dp || !result) {
        status = LINAL_OUT_OF_MEMORY;
        goto cleanup;
    }

    if (b[0] == 0.0) {
        status = LINAL_SINGULAR;
        goto cleanup;
    }
    cp[0] = n > 1 ? (long double)c[0] / (long double)b[0] : 0.0L;
    dp[0] = (long double)d[0] / (long double)b[0];
    if (!isfinite(cp[0]) || !isfinite(dp[0])) {
        status = LINAL_NUMERIC_ERROR;
        goto cleanup;
    }

    for (i = 1; i < n; ++i) {
        long double pivot = (long double)b[i] - (long double)a[i] * cp[i - 1];
        if (!isfinite(pivot)) {
            status = LINAL_NUMERIC_ERROR;
            goto cleanup;
        }
        if (pivot == 0.0L) {
            status = LINAL_SINGULAR;
            goto cleanup;
        }
        cp[i] = i == n - 1 ? 0.0L : (long double)c[i] / pivot;
        dp[i] = ((long double)d[i] - (long double)a[i] * dp[i - 1]) / pivot;
        if (!isfinite(cp[i]) || !isfinite(dp[i])) {
            status = LINAL_NUMERIC_ERROR;
            goto cleanup;
        }
    }

    result[n - 1] = dp[n - 1];
    for (i = n - 1; i-- > 0;)
        result[i] = dp[i] - cp[i] * result[i + 1];
    for (i = 0; i < n; ++i) {
        if (!fits_double(result[i])) {
            status = LINAL_NUMERIC_ERROR;
            goto cleanup;
        }
    }
    for (i = 0; i < n; ++i)
        sol[i] = (double)result[i];

cleanup:
    free(result);
    free(dp);
    free(cp);
    return status;
}

void tridiag(double *a, double *b, double *c,
             double *d, double *sol, int n)
{
    int i;
    if (tridiag_checked(a, b, c, d, sol, n) == LINAL_OK)
        return;
    if (sol && n > 0) {
        for (i = 0; i < n; ++i)
            sol[i] = NAN;
    }
}
