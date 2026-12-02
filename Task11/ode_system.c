#include "ode_system.h"

#include <float.h>
#include <math.h>
#include <stddef.h>

const double STIFF_A[2][2] = {
    {-8003.0, 1999.0},
    {23988.0, -6004.0}
};

static ode_status check_input(const double a[2][2], const double y[2],
                              double h, double out[2])
{
    int i, j;

    if (a == NULL || y == NULL || out == NULL)
        return ODE_BAD_ARGUMENT;
    if (!isfinite(h))
        return ODE_NONFINITE;
    for (i = 0; i < 2; ++i) {
        if (!isfinite(y[i]))
            return ODE_NONFINITE;
        for (j = 0; j < 2; ++j) {
            if (!isfinite(a[i][j]))
                return ODE_NONFINITE;
        }
    }
    return ODE_OK;
}

static int to_double(long double x, double *out)
{
    double converted;

    if (!isfinite(x) || fabsl(x) > (long double)DBL_MAX)
        return 0;
    converted = (double)x;
    if (!isfinite(converted))
        return 0;
    *out = converted;
    return 1;
}

/* Partial-pivot elimination of a 2x2 linear system, with working copies. */
static ode_status solve2(long double m[2][2],
                         const long double rhs[2], double out[2])
{
    long double u[2][2], v[2], factor, x[2];
    double answer[2];
    int i, j;

    for (i = 0; i < 2; ++i) {
        v[i] = rhs[i];
        if (!isfinite(v[i]))
            return ODE_RANGE;
        for (j = 0; j < 2; ++j) {
            u[i][j] = m[i][j];
            if (!isfinite(u[i][j]))
                return ODE_RANGE;
        }
    }

    if (fabsl(u[1][0]) > fabsl(u[0][0])) {
        for (j = 0; j < 2; ++j) {
            long double tmp = u[0][j];
            u[0][j] = u[1][j];
            u[1][j] = tmp;
        }
        {
            long double tmp = v[0];
            v[0] = v[1];
            v[1] = tmp;
        }
    }
    if (u[0][0] == 0.0L)
        return ODE_SINGULAR;
    factor = u[1][0] / u[0][0];
    u[1][1] -= factor * u[0][1];
    v[1] -= factor * v[0];
    if (!isfinite(u[1][1]) || !isfinite(v[1]))
        return ODE_RANGE;
    if (u[1][1] == 0.0L)
        return ODE_SINGULAR;

    x[1] = v[1] / u[1][1];
    x[0] = (v[0] - u[0][1] * x[1]) / u[0][0];
    if (!to_double(x[0], &answer[0]) || !to_double(x[1], &answer[1]))
        return ODE_RANGE;

    out[0] = answer[0];
    out[1] = answer[1];
    return ODE_OK;
}

ode_status ode_euler_step(const double a[2][2], const double y[2],
                          double h, double out[2])
{
    double answer[2];
    ode_status status = check_input(a, y, h, out);
    int i;

    if (status != ODE_OK)
        return status;
    /* The prescribed explicit Euler formula, in double arithmetic. */
    for (i = 0; i < 2; ++i) {
        double derivative = a[i][0] * y[0] + a[i][1] * y[1];
        answer[i] = y[i] + h * derivative;
        if (!isfinite(answer[i]))
            return ODE_RANGE;
    }
    out[0] = answer[0];
    out[1] = answer[1];
    return ODE_OK;
}

ode_status ode_bdf1_step(const double a[2][2], const double current[2],
                         double h, double out[2])
{
    long double m[2][2], rhs[2];
    ode_status status = check_input(a, current, h, out);
    int i, j;

    if (status != ODE_OK)
        return status;
    for (i = 0; i < 2; ++i) {
        rhs[i] = current[i];
        for (j = 0; j < 2; ++j) {
            m[i][j] = (i == j ? 1.0L : 0.0L)
                    - (long double)h * a[i][j];
        }
    }
    return solve2(m, rhs, out);
}

ode_status ode_bdf2_step(const double a[2][2], const double previous[2],
                         const double current[2], double h, double out[2])
{
    long double m[2][2], rhs[2];
    ode_status status = check_input(a, current, h, out);
    int i, j;

    if (status != ODE_OK)
        return status;
    if (previous == NULL)
        return ODE_BAD_ARGUMENT;
    for (i = 0; i < 2; ++i) {
        if (!isfinite(previous[i]))
            return ODE_NONFINITE;
        rhs[i] = 4.0L * current[i] - (long double)previous[i];
        for (j = 0; j < 2; ++j) {
            m[i][j] = (i == j ? 3.0L : 0.0L)
                    - 2.0L * (long double)h * a[i][j];
        }
    }
    return solve2(m, rhs, out);
}

ode_status ode_stiff_exact(double t, const double initial[2], double out[2])
{
    long double slow, fast, slow_exp, fast_exp, x[2];
    double answer[2];

    if (initial == NULL || out == NULL)
        return ODE_BAD_ARGUMENT;
    if (!isfinite(t) || !isfinite(initial[0]) || !isfinite(initial[1]))
        return ODE_NONFINITE;
    if (t < 0.0)
        return ODE_BAD_ARGUMENT;

    /* Eigenvectors (1, 4) and (1, -3), eigenvalues -7 and -14000. */
    slow = ((long double)initial[1] + 3.0L * initial[0]) / 7.0L;
    fast = (4.0L * initial[0] - (long double)initial[1]) / 7.0L;
    slow_exp = expl(-7.0L * (long double)t);
    fast_exp = expl(-14000.0L * (long double)t);
    x[0] = slow * slow_exp + fast * fast_exp;
    x[1] = 4.0L * slow * slow_exp - 3.0L * fast * fast_exp;
    if (!to_double(x[0], &answer[0]) || !to_double(x[1], &answer[1]))
        return ODE_RANGE;
    out[0] = answer[0];
    out[1] = answer[1];
    return ODE_OK;
}

const char *ode_status_message(ode_status status)
{
    switch (status) {
    case ODE_OK: return "success";
    case ODE_BAD_ARGUMENT: return "invalid argument";
    case ODE_NONFINITE: return "non-finite input";
    case ODE_SINGULAR: return "singular linear system";
    case ODE_RANGE: return "result outside representable range";
    default: return "unknown status";
    }
}
