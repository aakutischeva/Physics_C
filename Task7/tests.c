#include "linal.h"
#include "spline.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static int checks = 0, failures = 0, groups = 0;

static void check(int ok, const char *description)
{
    ++checks;
    if (!ok) {
        ++failures;
        printf("FAIL: %s\n", description);
    }
}

static int nearly(double x, double expected, double tolerance)
{
    return isfinite(x) && isfinite(expected) &&
           fabs(x - expected) <= tolerance * fmax(1.0, fabs(expected));
}

static void test_three_knots(void)
{
    double x[] = {0, 1, 2}, y[] = {0, 1, 0}, d2[3];
    double value = NAN;
    ++groups;
    check(spline_checked(x, y, 3, d2) == SPLINE_OK, "natural 3-knot construction");
    check(nearly(d2[0], 0, 0), "left natural boundary");
    check(nearly(d2[1], -3, 1e-14), "interior second derivative equals -3");
    check(nearly(d2[2], 0, 0), "right natural boundary");
    check(spline_eval(x, y, d2, 3, 0.5, &value) == SPLINE_OK,
          "evaluate 3-knot spline");
    check(nearly(value, 0.6875, 1e-14), "known spline value at 0.5");
    check(spline_eval(x, y, d2, 3, 1.5, &value) == SPLINE_OK,
          "evaluate right interval");
    check(nearly(value, 0.6875, 1e-14), "symmetric right interval");
}

static void test_two_knots(void)
{
    double x[] = {0, 4}, y[] = {3, 11}, d2[2];
    double value = NAN;
    ++groups;
    check(spline_checked(x, y, 2, d2) == SPLINE_OK, "two knots build linear spline");
    check(d2[0] == 0 && d2[1] == 0, "two knot natural second derivatives");
    check(spline_eval(x, y, d2, 2, 2, &value) == SPLINE_OK, "two knot evaluation");
    check(nearly(value, 7, 0), "two knot interpolation exactly linear");
}

static void test_nonuniform_linear(void)
{
    double x[] = {-3, -2.25, 0.5, 2, 15};
    double y[5], d2[5];
    double probes[] = {-3, -2.99, -2.25, -1.6, 0.5, 1.5, 5, 15};
    int i;
    ++groups;
    for (i = 0; i < 5; ++i)
        y[i] = 2 * x[i] + 1;
    check(spline_checked(x, y, 5, d2) == SPLINE_OK, "nonuniform linear construction");
    for (i = 0; i < 5; ++i) {
        char name[72];
        snprintf(name, sizeof(name), "linear second derivative at knot %d", i);
        check(nearly(d2[i], 0, 1e-12), name);
    }
    for (i = 0; i < 8; ++i) {
        double value = NAN;
        char name[72];
        snprintf(name, sizeof(name), "nonuniform linear evaluation %d", i);
        check(spline_eval(x, y, d2, 5, probes[i], &value) == SPLINE_OK &&
              nearly(value, 2 * probes[i] + 1, 2e-14), name);
    }
}

static void test_knots_and_smoothness(void)
{
    double x[] = {0, 0.2, 0.6, 1, 1.6, 2.4, 3.1};
    double y[7], d2[7];
    int i;
    ++groups;
    for (i = 0; i < 7; ++i)
        y[i] = sin(x[i]);
    check(spline_checked(x, y, 7, d2) == SPLINE_OK, "sin natural spline");
    for (i = 0; i < 7; ++i) {
        double at = NAN;
        char name[72];
        snprintf(name, sizeof(name), "knot interpolation %d", i);
        check(spline_eval(x, y, d2, 7, x[i], &at) == SPLINE_OK && at == y[i], name);
    }
    for (i = 1; i < 6; ++i) {
        double hl = x[i] - x[i - 1], hr = x[i + 1] - x[i];
        double deriv_left = (y[i] - y[i - 1]) / hl +
                            hl * (d2[i - 1] + 2 * d2[i]) / 6;
        double deriv_right = (y[i + 1] - y[i]) / hr -
                             hr * (2 * d2[i] + d2[i + 1]) / 6;
        char name[72];
        snprintf(name, sizeof(name), "first derivative continuity %d", i);
        check(nearly(deriv_left, deriv_right, 2e-13), name);
    }
    check(d2[0] == 0 && d2[6] == 0, "natural second-derivative boundaries");
}

static void test_bad_inputs(void)
{
    double x[] = {0, 1, 2}, y[] = {0, 1, 4};
    double badx[] = {0, 1, 1};
    double reversed[] = {0, 2, 1};
    double nany[] = {0, NAN, 4};
    double d2[] = {111, 222, 333};
    double val = 123;
    ++groups;
    check(spline_checked(NULL, y, 3, d2) == SPLINE_INVALID_ARGUMENT, "null x");
    check(spline_checked(x, NULL, 3, d2) == SPLINE_INVALID_ARGUMENT, "null y");
    check(spline_checked(x, y, 3, NULL) == SPLINE_INVALID_ARGUMENT, "null output");
    check(spline_checked(x, y, 1, d2) == SPLINE_INVALID_ARGUMENT, "one knot rejected");
    check(spline_checked(badx, y, 3, d2) == SPLINE_INVALID_ARGUMENT, "duplicate knot rejected");
    check(spline_checked(reversed, y, 3, d2) == SPLINE_INVALID_ARGUMENT, "unsorted knot rejected");
    check(spline_checked(x, nany, 3, d2) == SPLINE_INVALID_ARGUMENT, "NaN y rejected");
    check(d2[0] == 111 && d2[1] == 222 && d2[2] == 333,
          "checked spline does not modify output on invalid input");
    check(spline_eval(x, y, d2, 3, -0.01, &val) == SPLINE_OUT_OF_RANGE,
          "reject left extrapolation");
    check(spline_eval(x, y, d2, 3, 2.01, &val) == SPLINE_OUT_OF_RANGE,
          "reject right extrapolation");
    check(val == 123, "range failure leaves output unchanged");
    check(spline_eval(x, y, d2, 3, NAN, &val) == SPLINE_INVALID_ARGUMENT,
          "reject NaN query");
    check(spline_eval(x, y, d2, 3, 0, NULL) == SPLINE_INVALID_ARGUMENT,
          "reject NULL evaluation result");
    spline(badx, y, 3, d2);
    check(isnan(d2[0]) && isnan(d2[1]) && isnan(d2[2]),
          "required void spline marks invalid result with NAN");
}

static void test_tridiagonal(void)
{
    /* [ 2 -1  0 ] [1] = [0]; [-1 2 -1][2]=[0]; [0 -1 2][3]=[4]. */
    double a[] = {0, -1, -1}, b[] = {2, 2, 2};
    double c[] = {-1, -1, 0}, d[] = {0, 0, 4}, sol[] = {99, 99, 99};
    double ba[] = {0, 0}, bb[] = {1, 0}, bc[] = {0, 0};
    double bd[] = {1, 1}, out[] = {77, 88};
    double a1[] = {0}, b1[] = {2}, c1[] = {0}, d1[] = {8}, x1[] = {0};
    ++groups;
    check(tridiag_checked(a, b, c, d, sol, 3) == LINAL_OK,
          "tridiagonal 3x3 construction");
    check(nearly(sol[0], 1, 1e-14), "tridiagonal root 1");
    check(nearly(sol[1], 2, 1e-14), "tridiagonal root 2");
    check(nearly(sol[2], 3, 1e-14), "tridiagonal root 3");
    check(tridiag_checked(a1, b1, c1, d1, x1, 1) == LINAL_OK && x1[0] == 4,
          "tridiagonal n=1");
    check(tridiag_checked(ba, bb, bc, bd, out, 2) == LINAL_SINGULAR,
          "tridiagonal zero pivot");
    check(out[0] == 77 && out[1] == 88, "no partial modification on solver error");
    check(tridiag_checked(NULL, b, c, d, sol, 3) == LINAL_INVALID_ARGUMENT,
          "solver null input rejected");
    check(tridiag_checked(a, b, c, d, sol, 0) == LINAL_INVALID_ARGUMENT,
          "solver nonpositive size rejected");
}

static void test_small_intervals(void)
{
    double x[] = {0, 1e-120, 2e-120};
    double y[] = {0, 1e-120, 2e-120};
    double d2[3], val = NAN;
    ++groups;
    check(spline_checked(x, y, 3, d2) == SPLINE_OK, "tiny intervals accepted");
    check(spline_eval(x, y, d2, 3, 1.5e-120, &val) == SPLINE_OK,
          "tiny scale spline evaluation succeeds");
    check(nearly(val / 1e-120, 1.5, 1e-13), "tiny scale interpolation accuracy");
}

static void test_numerical_rejection(void)
{
    double x[] = {0, DBL_MIN, 2 * DBL_MIN};
    double y[] = {0, DBL_MAX, 0};
    double out[] = {111, 222, 333};
    ++groups;
    check(spline_checked(x, y, 3, out) == SPLINE_NUMERIC_ERROR,
          "overflowing second derivatives rejected");
    check(out[0] == 111 && out[1] == 222 && out[2] == 333,
          "numeric failure leaves derivatives unchanged");
}

int main(void)
{
    test_three_knots();
    test_two_knots();
    test_nonuniform_linear();
    test_knots_and_smoothness();
    test_bad_inputs();
    test_tridiagonal();
    test_small_intervals();
    test_numerical_rejection();
    printf("Test groups: %d; checks: %d; failures: %d\n", groups, checks, failures);
    return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
