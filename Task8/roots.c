#include "roots.h"

#include <errno.h>
#include <math.h>

static root_result result(double root, int err, int iterations, int evaluations)
{
    root_result r = {root, err, iterations, evaluations};
    return r;
}

static root_result failure(int err, int iterations, int evaluations)
{
    return result(NAN, err, iterations, evaluations);
}

static int valid_accuracy(double xacc)
{
    return isfinite(xacc) && xacc > 0.0;
}

static double midpoint(double left, double right)
{
    /* Both halves stay finite even for intervals spanning +/-DBL_MAX. */
    return (double)(0.5L * (long double)left +
                    0.5L * (long double)right);
}

const char *root_status_text(int err)
{
    switch (err) {
    case ROOT_OK:              return "success";
    case ROOT_MAX_ITER:        return "maximum iterations exceeded";
    case ROOT_BAD_ARGUMENT:    return "invalid argument";
    case ROOT_NOT_BRACKETED:   return "no sign change on interval";
    case ROOT_NONFINITE:       return "non-finite function value/derivative";
    case ROOT_ZERO_DERIVATIVE: return "zero derivative";
    case ROOT_OUT_OF_RANGE:    return "Newton step outside initial interval";
    case ROOT_STAGNATION:      return "floating-point stagnation";
    default:                   return "unknown error";
    }
}

root_result rtbis_info(root_func func, double x1, double x2, double xacc)
{
    if (!func || !isfinite(x1) || !isfinite(x2) || !valid_accuracy(xacc))
        return failure(ROOT_BAD_ARGUMENT, 0, 0);

    double left = fmin(x1, x2);
    double right = fmax(x1, x2);
    double fl = func(left);
    double fr = func(right);
    int evaluations = 2;

    if (!isfinite(fl) || !isfinite(fr))
        return failure(ROOT_NONFINITE, 0, evaluations);
    if (fl == 0.0)
        return result(left, ROOT_OK, 0, evaluations);
    if (fr == 0.0)
        return result(right, ROOT_OK, 0, evaluations);
    /* Do not multiply fl*fr: that product can overflow/underflow. */
    if (signbit(fl) == signbit(fr))
        return failure(ROOT_NOT_BRACKETED, 0, evaluations);

    for (int step = 1; step <= ROOTS_MAXIT; ++step) {
        double mid = midpoint(left, right);
        if (mid == left || mid == right) {
            if (((long double)right - (long double)left) / 2.0L <=
                (long double)xacc)
                return result(mid, ROOT_OK, step - 1, evaluations);
            return failure(ROOT_STAGNATION, step - 1, evaluations);
        }
        double fm = func(mid);
        ++evaluations;
        if (!isfinite(fm))
            return failure(ROOT_NONFINITE, step, evaluations);
        if (fm == 0.0 ||
            ((long double)right - (long double)left) / 2.0L <=
            (long double)xacc)
            return result(mid, ROOT_OK, step, evaluations);
        if (signbit(fm) == signbit(fl)) {
            left = mid;
            fl = fm;
        } else {
            right = mid;
        }
    }
    return failure(ROOT_MAX_ITER, ROOTS_MAXIT, evaluations);
}

root_result rtnewt_info(root_funcd funcd, double x1, double x2, double xacc)
{
    if (!funcd || !isfinite(x1) || !isfinite(x2) || !valid_accuracy(xacc))
        return failure(ROOT_BAD_ARGUMENT, 0, 0);

    double left = fmin(x1, x2);
    double right = fmax(x1, x2);
    double x = midpoint(left, right);
    int evaluations = 0;

    for (int step = 1; step <= ROOTS_MAXIT; ++step) {
        double fx = NAN;
        double dfx = NAN;
        funcd(x, &fx, &dfx);
        ++evaluations;
        if (!isfinite(fx))
            return failure(ROOT_NONFINITE, step, evaluations);
        if (fx == 0.0)
            return result(x, ROOT_OK, step, evaluations);
        if (!isfinite(dfx))
            return failure(ROOT_NONFINITE, step, evaluations);
        if (dfx == 0.0)
            return failure(ROOT_ZERO_DERIVATIVE, step, evaluations);

        long double candidate = (long double)x -
                                (long double)fx / (long double)dfx;
        if (!isfinite(candidate))
            return failure(ROOT_NONFINITE, step, evaluations);
        if (candidate < (long double)left || candidate > (long double)right)
            return failure(ROOT_OUT_OF_RANGE, step, evaluations);

        double next = (double)candidate;
        long double dx = fabsl(candidate - (long double)x);
        if (next == x && dx > (long double)xacc)
            return failure(ROOT_STAGNATION, step, evaluations);
        if (dx <= (long double)xacc)
            return result(next, ROOT_OK, step, evaluations);
        if (next == x)
            return failure(ROOT_STAGNATION, step, evaluations);
        x = next;
    }
    return failure(ROOT_MAX_ITER, ROOTS_MAXIT, evaluations);
}

root_result rtiter_info(root_func func, double x1, double xacc)
{
    if (!func || !isfinite(x1) || !valid_accuracy(xacc))
        return failure(ROOT_BAD_ARGUMENT, 0, 0);

    double x = x1;
    long double previous_step = 0.0L;

    for (int step = 1; step <= ROOTS_MAXIT; ++step) {
        double next = func(x);
        if (!isfinite(next))
            return failure(ROOT_NONFINITE, step, step);
        long double delta = fabsl((long double)next - (long double)x);
        if (delta == 0.0L)
            return result(next, ROOT_OK, step, step);

        /* Estimate the remaining tail from observed contraction.
           This avoids falsely accepting tiny but non-shrinking steps. */
        if (step > 1 && delta < previous_step) {
            long double q = delta / previous_step;
            if (q < 1.0L && delta * q / (1.0L - q) <=
                (long double)xacc)
                return result(next, ROOT_OK, step, step);
        }
        previous_step = delta;
        x = next;
    }
    return failure(ROOT_MAX_ITER, ROOTS_MAXIT, ROOTS_MAXIT);
}

double rtbis(root_func func, double x1, double x2, double xacc, int *err)
{
    if (!err) {
        errno = EINVAL;
        return NAN;
    }
    root_result r = rtbis_info(func, x1, x2, xacc);
    *err = r.err;
    return r.root;
}

double rtnewt(root_funcd funcd, double x1, double x2, double xacc,
              int *err)
{
    if (!err) {
        errno = EINVAL;
        return NAN;
    }
    root_result r = rtnewt_info(funcd, x1, x2, xacc);
    *err = r.err;
    return r.root;
}

double rtiter(root_func func, double x1, double xacc, int *err)
{
    if (!err) {
        errno = EINVAL;
        return NAN;
    }
    root_result r = rtiter_info(func, x1, xacc);
    *err = r.err;
    return r.root;
}
