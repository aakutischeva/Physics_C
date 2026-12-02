#include "ode.h"

#include <errno.h>
#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdio.h>

static unsigned groups = 0;
static unsigned checks = 0;
static unsigned failures = 0;

#define CHECK(condition) do { \
    ++checks; \
    if (!(condition)) { \
        ++failures; \
        fprintf(stderr, "FAIL %s:%d: %s\n", __FILE__, __LINE__, #condition); \
    } \
} while (0)

#define GROUP(label) do { ++groups; printf("[%u] %s\n", groups, label); } while (0)

static int close_to(double actual, double expected, double atol, double rtol)
{
    return isfinite(actual) && isfinite(expected) &&
           fabs(actual - expected) <= atol + rtol * fabs(expected);
}

static unsigned call_count = 0;
static double last_x = 0.0, last_y = 0.0;

static double constant_one(double x, double y)
{
    (void)x;
    (void)y;
    ++call_count;
    return 1.0;
}

static double identity_y(double x, double y)
{
    (void)x;
    ++call_count;
    return y;
}

static double identity_x(double x, double y)
{
    (void)y;
    ++call_count;
    return x;
}

static double nonlinear_rhs(double x, double y)
{
    ++call_count;
    last_x = x;
    last_y = y;
    return x + y * y;
}

static double nan_rhs(double x, double y)
{
    (void)x;
    (void)y;
    ++call_count;
    return NAN;
}

static double inf_rhs(double x, double y)
{
    (void)x;
    (void)y;
    ++call_count;
    return INFINITY;
}

static double huge_rhs(double x, double y)
{
    (void)x;
    (void)y;
    ++call_count;
    return DBL_MAX;
}

static double linear_rhs(double x, double y)
{
    (void)x;
    return -2.0 * y + 1.0;
}

static double linear_solution(double x)
{
    return -0.5 * expm1(-2.0 * x);
}

static double integrate_euler(unsigned n, double end)
{
    double x = 0.0, y = 0.0, h = end / (double)n;
    unsigned i;
    for (i = 0; i < n; ++i) {
        double next = NAN;
        if (euler_checked(linear_rhs, y, x, h, &next) != ODE_OK)
            return NAN;
        y = next;
        x = (double)(i + 1U) * h;
    }
    return y;
}

static double integrate_midpoint(unsigned n, double end)
{
    double x = 0.0, y = 0.0, h = end / (double)n;
    unsigned i;
    for (i = 0; i < n; ++i) {
        double next = NAN;
        if (midpoint_checked(linear_rhs, y, x, h, &next) != ODE_OK)
            return NAN;
        y = next;
        x = (double)(i + 1U) * h;
    }
    return y;
}

static void test_euler_constant(void)
{
    double next = -10.0;
    GROUP("Euler: constant slope and exact step");
    call_count = 0;
    CHECK(euler_checked(constant_one, 4.0, 2.0, 0.25, &next) == ODE_OK);
    CHECK(next == 4.25);
    CHECK(call_count == 1);
    CHECK(euler(constant_one, 4.0, 2.0, 0.25) == 4.25);
}

static void test_midpoint_constant(void)
{
    double next = NAN;
    GROUP("Midpoint: constant slope and function evaluations");
    call_count = 0;
    CHECK(midpoint_checked(constant_one, 4.0, 2.0, 0.25, &next) == ODE_OK);
    CHECK(next == 4.25);
    CHECK(call_count == 2);
    CHECK(midpoint(constant_one, 4.0, 2.0, 0.25) == 4.25);
}

static void test_euler_y(void)
{
    double next = NAN;
    GROUP("Euler y'=y");
    call_count = 0;
    CHECK(euler_checked(identity_y, 1.0, 0.0, 0.1, &next) == ODE_OK);
    CHECK(close_to(next, 1.1, 1e-15, 0));
    CHECK(call_count == 1);
}

static void test_midpoint_y(void)
{
    double next = NAN;
    GROUP("Midpoint y'=y");
    call_count = 0;
    CHECK(midpoint_checked(identity_y, 1.0, 0.0, 0.1, &next) == ODE_OK);
    CHECK(close_to(next, 1.105, 1e-15, 0));
    CHECK(call_count == 2);
}

static void test_time_rhs(void)
{
    double next = NAN;
    GROUP("Time-dependent RHS y'=x; midpoint sampling");
    call_count = 0;
    CHECK(euler_checked(identity_x, 0.0, 0.0, 0.25, &next) == ODE_OK);
    CHECK(next == 0.0);
    CHECK(call_count == 1);
    call_count = 0;
    CHECK(midpoint_checked(identity_x, 0.0, 0.0, 0.25, &next) == ODE_OK);
    CHECK(next == 0.03125);
    CHECK(call_count == 2);
}

static void test_nonlinear(void)
{
    double next = NAN;
    GROUP("Nonlinear RHS; intermediate values in the midpoint method");
    call_count = 0;
    CHECK(euler_checked(nonlinear_rhs, 2.0, 0.1, 0.2, &next) == ODE_OK);
    CHECK(close_to(next, 2.82, 2e-15, 0));
    CHECK(call_count == 1);
    call_count = 0;
    CHECK(midpoint_checked(nonlinear_rhs, 2.0, 0.1, 0.2, &next) == ODE_OK);
    CHECK(close_to(last_x, 0.2, 1e-15, 0));
    CHECK(close_to(last_y, 2.41, 1e-15, 0));
    CHECK(close_to(next, 3.20162, 3e-15, 0));
    CHECK(call_count == 2);
}

static void test_reverse_step(void)
{
    GROUP("Negative step and time reversal");
    CHECK(close_to(euler(identity_y, 1.0, 3.0, -0.1), 0.9, 1e-15, 0));
    CHECK(close_to(midpoint(identity_y, 1.0, 3.0, -0.1), 0.905, 1e-15, 0));
    CHECK(close_to(midpoint(constant_one, 3.0, 0.0, -2.0), 1.0, 0, 0));
}

static void test_zero_step(void)
{
    double next = -777.0;
    GROUP("Zero step; no calls to RHS");
    call_count = 0;
    CHECK(euler_checked(constant_one, 7.0, 3.0, 0.0, &next) == ODE_OK);
    CHECK(next == 7.0);
    CHECK(call_count == 0);
    next = -777.0;
    CHECK(midpoint_checked(constant_one, 7.0, 3.0, -0.0, &next) == ODE_OK);
    CHECK(next == 7.0);
    CHECK(call_count == 0);
}

static void test_invalid_arguments(void)
{
    double next = 9876.0;
    GROUP("Null function, null output and non-finite arguments");
    CHECK(euler_checked(NULL, 1, 1, 0.1, &next) == ODE_INVALID_ARGUMENT);
    CHECK(midpoint_checked(NULL, 1, 1, 0.1, &next) == ODE_INVALID_ARGUMENT);
    CHECK(euler_checked(identity_y, 1, 1, 0.1, NULL) == ODE_INVALID_ARGUMENT);
    CHECK(midpoint_checked(identity_y, 1, 1, 0.1, NULL) == ODE_INVALID_ARGUMENT);
    CHECK(euler_checked(identity_y, NAN, 1, 0.1, &next) == ODE_INVALID_ARGUMENT);
    CHECK(midpoint_checked(identity_y, 1, INFINITY, 0.1, &next) == ODE_INVALID_ARGUMENT);
    CHECK(euler_checked(identity_y, 1, 0, -INFINITY, &next) == ODE_INVALID_ARGUMENT);
    CHECK(midpoint_checked(identity_y, 1, 0, NAN, &next) == ODE_INVALID_ARGUMENT);
    CHECK(next == 9876.0);
}

static void test_bad_rhs(void)
{
    double next = 121.0;
    GROUP("NaN and infinity returned by RHS; unchanged output");
    CHECK(euler_checked(nan_rhs, 0, 0, 0.1, &next) == ODE_NONFINITE_FUNCTION);
    CHECK(next == 121.0);
    CHECK(midpoint_checked(nan_rhs, 0, 0, 0.1, &next) == ODE_NONFINITE_FUNCTION);
    CHECK(next == 121.0);
    CHECK(euler_checked(inf_rhs, 0, 0, 0.1, &next) == ODE_NONFINITE_FUNCTION);
    CHECK(midpoint_checked(inf_rhs, 0, 0, 0.1, &next) == ODE_NONFINITE_FUNCTION);
    CHECK(next == 121.0);
}

static void test_overflow(void)
{
    double next = 131.0;
    GROUP("Intermediate and final overflow");
    CHECK(euler_checked(huge_rhs, DBL_MAX, 0, 2.0, &next) == ODE_RESULT_OUT_OF_RANGE);
    CHECK(next == 131.0);
    CHECK(midpoint_checked(huge_rhs, DBL_MAX, 0, 2.0, &next) == ODE_RESULT_OUT_OF_RANGE);
    CHECK(next == 131.0);
    CHECK(midpoint_checked(constant_one, 1.0, DBL_MAX, DBL_MAX, &next) == ODE_RESULT_OUT_OF_RANGE);
    CHECK(next == 131.0);
}

static void test_errno_contract(void)
{
    GROUP("Convenience functions: errno and NAN");
    errno = EINVAL;
    {
        double result = euler(constant_one, 0.0, 0.0, 0.1);
        int saved_errno = errno;
        if (!close_to(result, 0.1, 0.0, 8.0 * DBL_EPSILON)) {
            fprintf(stderr, "Euler diagnostic: result=%.17g, expected=%.17g, absolute_difference=%.17g, errno=%d\n",
                    result, 0.1, fabs(result - 0.1), saved_errno);
        }
        CHECK(close_to(result, 0.1, 0.0, 8.0 * DBL_EPSILON));
        CHECK(saved_errno == 0);
    }
    errno = 0;
    CHECK(isnan(euler(NULL, 0, 0, 0.1)));
    CHECK(errno == EINVAL);
    errno = 0;
    CHECK(isnan(midpoint(inf_rhs, 0, 0, 0.1)));
    CHECK(errno == ERANGE);
    errno = 0;
    CHECK(isnan(midpoint(huge_rhs, DBL_MAX, 0, 2.0)));
    CHECK(errno == ERANGE);
}

static void test_status_messages(void)
{
    GROUP("Status messages exist for every result");
    CHECK(ode_status_message(ODE_OK) != NULL);
    CHECK(ode_status_message(ODE_INVALID_ARGUMENT) != NULL);
    CHECK(ode_status_message(ODE_NONFINITE_FUNCTION) != NULL);
    CHECK(ode_status_message(ODE_RESULT_OUT_OF_RANGE) != NULL);
    CHECK(ode_status_message((ode_status)99) != NULL);
}

static void test_linear_exact(void)
{
    double exact = linear_solution(2.0);
    double eul = integrate_euler(40, 2.0);
    double mid = integrate_midpoint(40, 2.0);
    GROUP("Analytical benchmark y'=-2y+1, y(0)=0");
    CHECK(close_to(exact, 0.49084218055563289, 1e-15, 0));
    CHECK(close_to(eul, 0.4926095585292827, 1e-14, 0));
    CHECK(close_to(mid, 0.4907761300190472, 1e-14, 0));
    CHECK(fabs(mid - exact) < fabs(eul - exact));
    CHECK(fabs(mid - exact) < 1e-4);
}

static void test_error_order(void)
{
    double exact = linear_solution(2.0);
    double e10 = fabs(integrate_euler(80, 2.0) - exact);
    double e20 = fabs(integrate_euler(160, 2.0) - exact);
    double m10 = fabs(integrate_midpoint(80, 2.0) - exact);
    double m20 = fabs(integrate_midpoint(160, 2.0) - exact);
    GROUP("Convergence orders: Euler O(h), midpoint O(h^2)");
    CHECK(e10 > 0 && e20 > 0);
    CHECK(m10 > 0 && m20 > 0);
    CHECK(e10/e20 > 1.7 && e10/e20 < 2.4);
    CHECK(m10/m20 > 3.0 && m10/m20 < 4.6);
    CHECK(m10 < e10);
    CHECK(m20 < e20);
}

static void test_large_grid(void)
{
    double exact = linear_solution(2.0);
    GROUP("Long integration, 100000 steps");
    CHECK(close_to(integrate_euler(100000U, 2.0), exact, 1e-6, 0));
    CHECK(close_to(integrate_midpoint(100000U, 2.0), exact, 1e-10, 0));
}

static void test_subnormal(void)
{
    double tiny = nextafter(0.0, 1.0);
    double next = -1.0;
    GROUP("Smallest positive subnormal, and double representability");
    CHECK(tiny > 0);
    CHECK(euler_checked(constant_one, 0.0, 0.0, tiny, &next) == ODE_OK);
    CHECK(next == tiny);
    CHECK(midpoint_checked(constant_one, 0.0, 0.0, tiny, &next) == ODE_OK);
    CHECK(next == tiny);
}

int main(void)
{
    test_euler_constant();
    test_midpoint_constant();
    test_euler_y();
    test_midpoint_y();
    test_time_rhs();
    test_nonlinear();
    test_reverse_step();
    test_zero_step();
    test_invalid_arguments();
    test_bad_rhs();
    test_overflow();
    test_errno_contract();
    test_status_messages();
    test_linear_exact();
    test_error_order();
    test_large_grid();
    test_subnormal();
    printf("Test groups: %u; checks: %u; failures: %u\n", groups, checks, failures);
    return failures == 0 ? 0 : 1;
}
