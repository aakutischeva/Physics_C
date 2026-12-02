#include "roots.h"

#include <errno.h>
#include <float.h>
#include <math.h>
#include <stdio.h>

static int groups = 0;
static int checks = 0;
static int failures = 0;

#define CHECK(condition) do {                                              \
    ++checks;                                                              \
    if (!(condition)) {                                                    \
        ++failures;                                                        \
        printf("[FAIL] %s:%d: %s\n", __FILE__, __LINE__, #condition);    \
    }                                                                      \
} while (0)

static int close_to(double x, double expected, double tol)
{
    return isfinite(x) && fabs(x - expected) <= tol;
}

static double lambert_f(double x) { return x * exp(x) - 1.0; }
static double lambert_g(double x) { return exp(-x); }
static void lambert_fd(double x, double *f, double *df)
{
    double e = exp(x);
    *f = x * e - 1.0;
    *df = (x + 1.0) * e;
}
static double simple_f(double x) { return x - 0.25; }
static double quadratic_f(double x) { return x * x - 2.0; }
static double always_positive(double x) { return x * x + 1.0; }
static double discontinuity(double x) { return 1.0 / x; }
static double not_finite(double x) { (void)x; return NAN; }
static double scale_f(double x) { return x / 1e300 - 0.5; }
static double tiny_f(double x) { return x - 1e-20; }
static double contraction(double x) { return 0.5 * x; }
static double cosine(double x) { return cos(x); }
static double oscillation(double x) { return 1.0 - x; }
static double divergence(double x) { return x + 1.0; }
static double slow_drift(double x) { return x + 1e-12; }
static double identity(double x) { return x; }
static void square_fd(double x, double *f, double *df)
{
    *f = x * x;
    *df = 2.0 * x;
}
static void sqrt2_fd(double x, double *f, double *df)
{
    *f = x * x - 2.0;
    *df = 2.0 * x;
}
static void zero_derivative_fd(double x, double *f, double *df)
{
    *f = x * x * x - 0.1;
    *df = 3.0 * x * x;
}
static void jump_out_fd(double x, double *f, double *df)
{
    *f = atan(x) - 0.3;
    *df = 1.0 / (1.0 + x * x);
}
static void nonfinite_fd(double x, double *f, double *df)
{
    (void)x;
    *f = INFINITY;
    *df = 1.0;
}
static void nonfinite_derivative_fd(double x, double *f, double *df)
{
    (void)x;
    *f = 1.0;
    *df = NAN;
}
static void derivative_unused_fd(double x, double *f, double *df)
{
    *f = x;
    *df = NAN;
}

static void test_lambert(void)
{
    ++groups;
    const double exact = 0.567143290409783873;
    root_result a = rtbis_info(lambert_f, 0.0, 1.0, 1e-10);
    root_result b = rtnewt_info(lambert_fd, 0.0, 1.0, 1e-10);
    root_result c = rtiter_info(lambert_g, 0.0, 1e-10);
    CHECK(a.err == ROOT_OK);
    CHECK(b.err == ROOT_OK);
    CHECK(c.err == ROOT_OK);
    CHECK(close_to(a.root, exact, 1e-10));
    CHECK(close_to(b.root, exact, 1e-10));
    CHECK(close_to(c.root, exact, 1e-10));
    CHECK(b.iterations < a.iterations);
    CHECK(a.evaluations == a.iterations + 2);
    CHECK(c.evaluations == c.iterations);
    CHECK(b.iterations > 0);
}

static void test_bis_bracket_direction(void)
{
    ++groups;
    root_result r = rtbis_info(simple_f, 1.0, -1.0, 1e-12);
    CHECK(r.err == ROOT_OK);
    CHECK(close_to(r.root, 0.25, 1e-12));
    CHECK(r.iterations > 0);
}

static void test_bis_boundaries(void)
{
    ++groups;
    root_result a = rtbis_info(simple_f, 0.25, 1, 1e-12);
    root_result b = rtbis_info(simple_f, -1, 0.25, 1e-12);
    root_result c = rtbis_info(simple_f, 0.25, 0.25, 1e-12);
    CHECK(a.err == ROOT_OK && a.root == 0.25 && a.iterations == 0);
    CHECK(b.err == ROOT_OK && b.root == 0.25 && b.iterations == 0);
    CHECK(c.err == ROOT_OK && c.root == 0.25 && c.iterations == 0);
}

static void test_bis_quadratic(void)
{
    ++groups;
    root_result a = rtbis_info(quadratic_f, 1, 2, 1e-12);
    CHECK(a.err == ROOT_OK);
    CHECK(close_to(a.root, sqrt(2), 1e-12));
}

static void test_bis_no_bracket(void)
{
    ++groups;
    root_result r = rtbis_info(always_positive, -1, 1, 1e-10);
    CHECK(r.err == ROOT_NOT_BRACKETED);
    CHECK(isnan(r.root));
    CHECK(r.iterations == 0);
}

static void test_bis_discontinuity(void)
{
    ++groups;
    root_result r = rtbis_info(discontinuity, -1, 1, 1e-10);
    CHECK(r.err == ROOT_NONFINITE);
    CHECK(isnan(r.root));
    CHECK(r.evaluations == 3);
}

static void test_bis_extreme_scales(void)
{
    ++groups;
    root_result a = rtbis_info(scale_f, 0.0, 1e300, 1e285);
    root_result b = rtbis_info(tiny_f, 0.0, 2e-20, 1e-25);
    CHECK(a.err == ROOT_OK);
    CHECK(close_to(a.root / 1e300, 0.5, 1e-14));
    CHECK(b.err == ROOT_OK);
    CHECK(close_to(b.root, 1e-20, 1e-25));
}

static void test_bis_precision_limit(void)
{
    ++groups;
    root_result a = rtbis_info(quadratic_f, 1, 2,
                               nextafter(0.0, 1.0));
    root_result b = rtbis_info(always_positive, 0, 0, 1e-12);
    CHECK(a.err == ROOT_STAGNATION);
    CHECK(isnan(a.root));
    CHECK(b.err == ROOT_NOT_BRACKETED);
}

static void test_newton_quadratic(void)
{
    ++groups;
    root_result r = rtnewt_info(sqrt2_fd, 1, 2, 1e-13);
    CHECK(r.err == ROOT_OK);
    CHECK(close_to(r.root, sqrt(2.0), 1e-13));
    CHECK(r.iterations < 12);
}

static void test_newton_reversed_limits(void)
{
    ++groups;
    root_result r = rtnewt_info(sqrt2_fd, 2, 1, 1e-12);
    CHECK(r.err == ROOT_OK);
    CHECK(close_to(r.root, sqrt(2), 1e-12));
}

static void test_newton_midpoint_root(void)
{
    ++groups;
    root_result a = rtnewt_info(square_fd, -1, 1, 1e-12);
    root_result b = rtnewt_info(derivative_unused_fd, -1, 1, 1e-12);
    CHECK(a.err == ROOT_OK && a.root == 0.0);
    CHECK(b.err == ROOT_OK && b.root == 0.0);
    CHECK(a.iterations == 1);
}

static void test_newton_derivative_zero(void)
{
    ++groups;
    root_result r = rtnewt_info(zero_derivative_fd, -1, 1, 1e-12);
    CHECK(r.err == ROOT_ZERO_DERIVATIVE);
    CHECK(isnan(r.root));
}

static void test_newton_out_of_range(void)
{
    ++groups;
    root_result r = rtnewt_info(jump_out_fd, 0.0, 10.0, 1e-12);
    CHECK(r.err == ROOT_OUT_OF_RANGE);
    CHECK(isnan(r.root));
}

static void test_newton_nonfinite(void)
{
    ++groups;
    root_result a = rtnewt_info(nonfinite_fd, 0, 1, 1e-10);
    root_result b = rtnewt_info(nonfinite_derivative_fd, 0, 1, 1e-10);
    CHECK(a.err == ROOT_NONFINITE);
    CHECK(b.err == ROOT_NONFINITE);
    CHECK(isnan(a.root));
    CHECK(isnan(b.root));
}

static void test_fixed_contractions(void)
{
    ++groups;
    root_result a = rtiter_info(contraction, 1, 1e-12);
    root_result b = rtiter_info(cosine, 1, 1e-10);
    CHECK(a.err == ROOT_OK);
    CHECK(fabs(a.root) <= 1e-12);
    CHECK(b.err == ROOT_OK);
    CHECK(close_to(b.root, 0.739085133215160642, 1e-10));
}

static void test_fixed_exact(void)
{
    ++groups;
    root_result r = rtiter_info(identity, 23.0, 1e-12);
    CHECK(r.err == ROOT_OK);
    CHECK(r.root == 23.0);
    CHECK(r.iterations == 1);
}

static void test_fixed_no_convergence(void)
{
    ++groups;
    root_result a = rtiter_info(oscillation, 0.0, 1e-12);
    root_result b = rtiter_info(divergence, 0.0, 1e-10);
    root_result c = rtiter_info(slow_drift, 0.0, 1e-9);
    CHECK(a.err == ROOT_MAX_ITER);
    CHECK(b.err == ROOT_MAX_ITER);
    CHECK(c.err == ROOT_MAX_ITER);
    CHECK(a.iterations == ROOTS_MAXIT);
    CHECK(b.iterations == ROOTS_MAXIT);
    CHECK(c.iterations == ROOTS_MAXIT);
}

static void test_invalid_parameters(void)
{
    ++groups;
    CHECK(rtbis_info(NULL, 0, 1, 1e-9).err == ROOT_BAD_ARGUMENT);
    CHECK(rtbis_info(simple_f, NAN, 1, 1e-9).err == ROOT_BAD_ARGUMENT);
    CHECK(rtbis_info(simple_f, 0, 1, 0).err == ROOT_BAD_ARGUMENT);
    CHECK(rtbis_info(simple_f, 0, 1, -1).err == ROOT_BAD_ARGUMENT);
    CHECK(rtbis_info(simple_f, 0, INFINITY, 1e-9).err == ROOT_BAD_ARGUMENT);
    CHECK(rtnewt_info(NULL, 0, 1, 1e-9).err == ROOT_BAD_ARGUMENT);
    CHECK(rtnewt_info(sqrt2_fd, 1, 2, INFINITY).err == ROOT_BAD_ARGUMENT);
    CHECK(rtnewt_info(sqrt2_fd, 1, 2, NAN).err == ROOT_BAD_ARGUMENT);
    CHECK(rtiter_info(NULL, 0, 1e-9).err == ROOT_BAD_ARGUMENT);
    CHECK(rtiter_info(identity, 0, -1).err == ROOT_BAD_ARGUMENT);
    CHECK(rtiter_info(identity, INFINITY, 1e-9).err == ROOT_BAD_ARGUMENT);
    CHECK(rtiter_info(not_finite, 0, 1e-9).err == ROOT_NONFINITE);
    CHECK(rtbis_info(not_finite, 0, 1, 1e-9).err == ROOT_NONFINITE);
}

static void test_wrappers(void)
{
    ++groups;
    int err = -1;
    double a = rtbis(lambert_f, 0, 1, 1e-10, &err);
    CHECK(err == ROOT_OK);
    CHECK(close_to(a, 0.567143290409783873, 1e-10));
    double b = rtnewt(lambert_fd, 0, 1, 1e-10, &err);
    CHECK(err == ROOT_OK);
    CHECK(close_to(b, 0.567143290409783873, 1e-10));
    double c = rtiter(lambert_g, 0, 1e-10, &err);
    CHECK(err == ROOT_OK);
    CHECK(close_to(c, 0.567143290409783873, 1e-10));
    errno = 0;
    CHECK(isnan(rtbis(lambert_f, 0, 1, 1e-10, NULL)));
    CHECK(errno == EINVAL);
    errno = 0;
    CHECK(isnan(rtnewt(lambert_fd, 0, 1, 1e-10, NULL)));
    CHECK(errno == EINVAL);
    errno = 0;
    CHECK(isnan(rtiter(lambert_g, 0, 1e-10, NULL)));
    CHECK(errno == EINVAL);
}

static void test_status_text(void)
{
    ++groups;
    for (int i = ROOT_OK; i <= ROOT_STAGNATION; ++i)
        CHECK(root_status_text(i) != NULL && root_status_text(i)[0] != '\0');
    CHECK(root_status_text(199) != NULL);
}

int main(void)
{
    static const struct {
        const char *name;
        void (*run)(void);
    } test_cases[] = {
        {"Lambert W(1), three methods", test_lambert},
        {"Bisection: reversed interval", test_bis_bracket_direction},
        {"Bisection: endpoint roots", test_bis_boundaries},
        {"Bisection: square root", test_bis_quadratic},
        {"Bisection: no sign change", test_bis_no_bracket},
        {"Bisection: discontinuity", test_bis_discontinuity},
        {"Bisection: large and tiny scales", test_bis_extreme_scales},
        {"Bisection: machine precision", test_bis_precision_limit},
        {"Newton: quadratic", test_newton_quadratic},
        {"Newton: reversed limits", test_newton_reversed_limits},
        {"Newton: exact midpoint root", test_newton_midpoint_root},
        {"Newton: zero derivative", test_newton_derivative_zero},
        {"Newton: outside interval", test_newton_out_of_range},
        {"Newton: non-finite result", test_newton_nonfinite},
        {"Fixed point: contractions", test_fixed_contractions},
        {"Fixed point: exact fixed point", test_fixed_exact},
        {"Fixed point: non-convergence", test_fixed_no_convergence},
        {"Invalid parameters and NaN", test_invalid_parameters},
        {"Manual API wrappers", test_wrappers},
        {"Status descriptions", test_status_text}
    };
    const int count = (int)(sizeof(test_cases) / sizeof(test_cases[0]));
    for (int i = 0; i < count; ++i) {
        int before = failures;
        test_cases[i].run();
        printf("[%s] %s\n", failures == before ? "PASS" : "FAIL",
               test_cases[i].name);
    }
    printf("Test groups: %d; checks: %d; failures: %d\n",
           groups, checks, failures);
    return failures == 0 ? 0 : 1;
}
