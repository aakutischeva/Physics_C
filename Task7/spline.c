#include "spline.h"
#include "linal.h"

#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>

const char *spline_status_message(SplineStatus status)
{
    switch (status) {
    case SPLINE_OK: return "success";
    case SPLINE_INVALID_ARGUMENT: return "invalid knots or arguments";
    case SPLINE_OUT_OF_MEMORY: return "memory allocation failure";
    case SPLINE_NUMERIC_ERROR: return "unrepresentable result or solver failure";
    case SPLINE_OUT_OF_RANGE: return "x is outside interpolation interval";
    default: return "unknown error";
    }
}

static int fits_double(long double value)
{
    return isfinite(value) && fabsl(value) <= (long double)DBL_MAX;
}

static int valid_knots(const double *x, const double *y, int size)
{
    int i;
    if (!x || !y || size < 2)
        return 0;
    for (i = 0; i < size; ++i) {
        if (!isfinite(x[i]) || !isfinite(y[i]))
            return 0;
        if (i > 0 && !(x[i] > x[i - 1]))
            return 0;
    }
    return 1;
}

SplineStatus spline_checked(const double *x, const double *y,
                            int size, double *d2y)
{
    double *buf = NULL;
    double *a = NULL, *b = NULL, *c = NULL, *rhs = NULL;
    SplineStatus status = SPLINE_OK;
    size_t count;
    int i;
    LinalStatus ls;

    if (!d2y || !valid_knots(x, y, size))
        return SPLINE_INVALID_ARGUMENT;
    count = (size_t)size;
    if (count > SIZE_MAX / (5U * sizeof(double)))
        return SPLINE_INVALID_ARGUMENT;

    buf = calloc(count * 5U, sizeof(double));
    if (!buf)
        return SPLINE_OUT_OF_MEMORY;
    a = buf;
    b = a + count;
    c = b + count;
    rhs = c + count;
    /* The fifth array is a temporary solution: no partial output on errors. */

    b[0] = 1.0;
    b[size - 1] = 1.0;
    for (i = 1; i < size - 1; ++i) {
        long double hl = (long double)x[i] - (long double)x[i - 1];
        long double hr = (long double)x[i + 1] - (long double)x[i];
        long double span = hl + hr;
        long double sl = ((long double)y[i] - (long double)y[i - 1]) / hl;
        long double sr = ((long double)y[i + 1] - (long double)y[i]) / hr;
        long double lower = hl / span;
        long double upper = hr / span;
        long double target = 6.0L * (sr - sl) / span;
        if (!fits_double(lower) || !fits_double(upper) || !fits_double(target)) {
            status = SPLINE_NUMERIC_ERROR;
            goto cleanup;
        }
        a[i] = (double)lower;
        b[i] = 2.0;
        c[i] = (double)upper;
        rhs[i] = (double)target;
    }

    ls = tridiag_checked(a, b, c, rhs, rhs + count, size);
    if (ls != LINAL_OK) {
        status = ls == LINAL_OUT_OF_MEMORY ? SPLINE_OUT_OF_MEMORY : SPLINE_NUMERIC_ERROR;
        goto cleanup;
    }
    for (i = 0; i < size; ++i)
        d2y[i] = rhs[count + (size_t)i];

cleanup:
    free(buf);
    return status;
}

void spline(double *x, double *y, int size, double *d2y)
{
    int i;
    if (spline_checked(x, y, size, d2y) == SPLINE_OK)
        return;
    if (d2y && size > 0) {
        for (i = 0; i < size; ++i)
            d2y[i] = NAN;
    }
}

SplineStatus spline_eval(const double *x, const double *y,
                         const double *d2y, int size,
                         double at, double *value)
{
    int lo = 0, hi = size - 1;
    int i;
    long double h, A, B, corrected;

    /* spline_checked validates the whole knot array once; evaluation does
       not repeat O(size) validation at every output point. */
    if (!value || !x || !y || !d2y || size < 2 || !isfinite(at) ||
        !isfinite(x[0]) || !isfinite(x[size - 1]) ||
        !(x[0] < x[size - 1]))
        return SPLINE_INVALID_ARGUMENT;
    if (at < x[0] || at > x[size - 1])
        return SPLINE_OUT_OF_RANGE;
    /* Exact original data at each knot, including endpoints. */
    while (lo < hi) {
        int mid = lo + (hi - lo) / 2;
        if (x[mid] < at)
            lo = mid + 1;
        else
            hi = mid;
    }
    if (x[lo] == at) {
        if (!isfinite(y[lo]))
            return SPLINE_INVALID_ARGUMENT;
        *value = y[lo];
        return SPLINE_OK;
    }
    i = lo - 1;
    if (i < 0 || !isfinite(x[i]) || !isfinite(x[i + 1]) ||
        !(x[i] < x[i + 1]) || !isfinite(y[i]) || !isfinite(y[i + 1]) ||
        !isfinite(d2y[i]) || !isfinite(d2y[i + 1]))
        return SPLINE_INVALID_ARGUMENT;
    h = (long double)x[i + 1] - (long double)x[i];
    A = ((long double)x[i + 1] - (long double)at) / h;
    B = ((long double)at - (long double)x[i]) / h;
    corrected = A * (long double)y[i] + B * (long double)y[i + 1] +
                (h * h / 6.0L) *
                ((A * A * A - A) * (long double)d2y[i] +
                 (B * B * B - B) * (long double)d2y[i + 1]);
    if (!fits_double(corrected))
        return SPLINE_NUMERIC_ERROR;
    *value = (double)corrected;
    return SPLINE_OK;
}
