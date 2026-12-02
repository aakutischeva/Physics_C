#include "ode.h"

#include <errno.h>
#include <float.h>
#include <math.h>
#include <stddef.h>

static ode_status prepare(func1d f, double y, double x, double dx,
                          double *next_y)
{
    if (f == NULL || next_y == NULL || !isfinite(y) ||
        !isfinite(x) || !isfinite(dx)) {
        return ODE_INVALID_ARGUMENT;
    }
    return ODE_OK;
}

/* Convert a long-double state only if it is representable as a finite double. */
static ode_status write_result(long double candidate, double *next_y)
{
    double result;
    if (!isfinite(candidate) || fabsl(candidate) > (long double)DBL_MAX)
        return ODE_RESULT_OUT_OF_RANGE;
    result = (double)candidate;
    if (!isfinite(result))
        return ODE_RESULT_OUT_OF_RANGE;
    *next_y = result;
    return ODE_OK;
}

ode_status euler_checked(func1d f, double y, double x, double dx,
                         double *next_y)
{
    ode_status status = prepare(f, y, x, dx, next_y);
    double slope;
    if (status != ODE_OK)
        return status;
    if (dx == 0.0) {
        *next_y = y;
        return ODE_OK;
    }
    slope = f(x, y);
    if (!isfinite(slope))
        return ODE_NONFINITE_FUNCTION;
    return write_result((long double)y + (long double)dx * slope, next_y);
}

ode_status midpoint_checked(func1d f, double y, double x, double dx,
                            double *next_y)
{
    ode_status status = prepare(f, y, x, dx, next_y);
    double k1, k2, xmid, ymid;
    long double xmid_ext, ymid_ext;
    if (status != ODE_OK)
        return status;
    if (dx == 0.0) {
        *next_y = y;
        return ODE_OK;
    }

    k1 = f(x, y);
    if (!isfinite(k1))
        return ODE_NONFINITE_FUNCTION;

    xmid_ext = (long double)x + (long double)dx / 2.0L;
    ymid_ext = (long double)y + (long double)dx * k1 / 2.0L;
    if (!isfinite(xmid_ext) || fabsl(xmid_ext) > (long double)DBL_MAX ||
        !isfinite(ymid_ext) || fabsl(ymid_ext) > (long double)DBL_MAX)
        return ODE_RESULT_OUT_OF_RANGE;
    xmid = (double)xmid_ext;
    ymid = (double)ymid_ext;
    if (!isfinite(xmid) || !isfinite(ymid))
        return ODE_RESULT_OUT_OF_RANGE;

    k2 = f(xmid, ymid);
    if (!isfinite(k2))
        return ODE_NONFINITE_FUNCTION;
    return write_result((long double)y + (long double)dx * k2, next_y);
}

static double checked_or_nan(ode_status status, double result)
{
    if (status == ODE_OK) {
        errno = 0;
        return result;
    }
    errno = status == ODE_INVALID_ARGUMENT ? EINVAL : ERANGE;
    return NAN;
}

double euler(func1d f, double y, double x, double dx)
{
    double result = NAN;
    ode_status status = euler_checked(f, y, x, dx, &result);
    return checked_or_nan(status, result);
}

double midpoint(func1d f, double y, double x, double dx)
{
    double result = NAN;
    ode_status status = midpoint_checked(f, y, x, dx, &result);
    return checked_or_nan(status, result);
}

const char *ode_status_message(ode_status status)
{
    switch (status) {
    case ODE_OK: return "success";
    case ODE_INVALID_ARGUMENT: return "invalid argument";
    case ODE_NONFINITE_FUNCTION: return "right-hand side returned NaN or infinity";
    case ODE_RESULT_OUT_OF_RANGE: return "intermediate or final result outside double range";
    default: return "unknown error";
    }
}
