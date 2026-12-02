#include "newton.h"
#include "system5.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int groups = 0;
static int checks = 0;
static int failures = 0;

#define GROUP(label) do { ++groups; printf("[GROUP] %s\n", (label)); } while (0)
#define CHECK(condition) do { \
    ++checks; \
    if (!(condition)) { \
        ++failures; \
        fprintf(stderr, "[FAIL] %s:%d: %s\n", __FILE__, __LINE__, #condition); \
    } \
} while (0)

static int close_enough(double a, double b, double rtol, double atol)
{
    return isfinite(a) && isfinite(b) &&
           fabs(a - b) <= atol + rtol * fmax(fabs(a), fabs(b));
}

static int scalar_square(const double *x, double *out, int n, void *ctx)
{
    (void)ctx;
    if (n != 1) return 0;
    out[0] = x[0] * x[0] - 2.0;
    return isfinite(out[0]);
}
static int scalar_square_jac(const double *x, double *out, int n, void *ctx)
{
    (void)ctx;
    if (n != 1) return 0;
    out[0] = 2.0 * x[0];
    return 1;
}
static int cubic(const double *x, double *out, int n, void *ctx)
{
    (void)ctx;
    if (n != 1) return 0;
    out[0] = x[0] * x[0] * x[0] - 1.0;
    return isfinite(out[0]);
}
static int cubic_jac(const double *x, double *out, int n, void *ctx)
{
    (void)ctx;
    if (n != 1) return 0;
    out[0] = 3.0 * x[0] * x[0];
    return 1;
}
static int never_zero(const double *x, double *out, int n, void *ctx)
{
    (void)ctx;
    if (n != 1) return 0;
    out[0] = x[0] * x[0] + 1.0;
    return 1;
}
static int never_zero_jac(const double *x, double *out, int n, void *ctx)
{
    (void)ctx;
    if (n != 1) return 0;
    out[0] = 2.0 * x[0];
    return 1;
}
static int constant_one(const double *x, double *out, int n, void *ctx)
{
    (void)x; (void)ctx;
    if (n != 1) return 0;
    out[0] = 1.0;
    return 1;
}
static int constant_jac_one(const double *x, double *out, int n, void *ctx)
{
    (void)x; (void)ctx;
    if (n != 1) return 0;
    out[0] = 1.0;
    return 1;
}
static int failing_callback(const double *x, double *out, int n, void *ctx)
{
    (void)x; (void)out; (void)n; (void)ctx;
    return 0;
}
static int nan_callback(const double *x, double *out, int n, void *ctx)
{
    (void)x; (void)ctx;
    if (n != 1) return 0;
    out[0] = NAN;
    return 1;
}
static int failing_jac(const double *x, double *out, int n, void *ctx)
{
    (void)x; (void)out; (void)n; (void)ctx;
    return 0;
}
static int nan_jac(const double *x, double *out, int n, void *ctx)
{
    (void)x; (void)ctx;
    if (n != 1) return 0;
    out[0] = NAN;
    return 1;
}

typedef struct {
    int n;
    double A[6 * 6];
    double target[6];
} linear_context;

static int shifted_linear(const double *x, double *out, int n, void *vp)
{
    linear_context *ctx = (linear_context *)vp;
    if (!ctx || n != ctx->n) return 0;
    for (int i = 0; i < n; ++i) {
        double sum = 0.0;
        for (int j = 0; j < n; ++j)
            sum += ctx->A[i * n + j] * (x[j] - ctx->target[j]);
        out[i] = sum;
        if (!isfinite(out[i])) return 0;
    }
    return 1;
}
static int shifted_linear_jac(const double *x, double *out, int n, void *vp)
{
    (void)x;
    linear_context *ctx = (linear_context *)vp;
    if (!ctx || n != ctx->n) return 0;
    memcpy(out, ctx->A, (size_t)n * (size_t)n * sizeof(*out));
    return 1;
}

static void test_gauss(void)
{
    GROUP("partial pivoting: swaps and finite answers");
    const double A[4] = {0, 1, 1, 1};
    const double b[2] = {2, 3};
    double x[2] = {-7, -7};
    CHECK(gauss_pivot(A, b, 2, x) == NUM_OK);
    CHECK(close_enough(x[0], 1, 1e-15, 1e-15));
    CHECK(close_enough(x[1], 2, 1e-15, 1e-15));
    CHECK(A[0] == 0 && b[0] == 2);
    const double singular[4] = {1, 2, 2, 4};
    double guard[2] = {19, 23};
    CHECK(gauss_pivot(singular, b, 2, guard) == NUM_SINGULAR);
    CHECK(guard[0] == 19 && guard[1] == 23);

    GROUP("linear solver: tiny but nonzero pivots");
    const double tiny[4] = {1e-300, 0, 0, 2e-300};
    const double tiny_rhs[2] = {2e-300, 6e-300};
    CHECK(gauss_pivot(tiny, tiny_rhs, 2, x) == NUM_OK);
    CHECK(close_enough(x[0], 2, 1e-15, 1e-15));
    CHECK(close_enough(x[1], 3, 1e-15, 1e-15));

    GROUP("linear solver: invalid inputs and untouched output");
    const double nonfinite[4] = {NAN, 1, 1, 1};
    double stable[2] = {9, 8};
    CHECK(gauss_pivot(nonfinite, b, 2, stable) == NUM_NONFINITE);
    CHECK(stable[0] == 9 && stable[1] == 8);
    CHECK(gauss_pivot(NULL, b, 2, stable) == NUM_INVALID_ARGUMENT);
    CHECK(gauss_pivot(A, b, 0, stable) == NUM_INVALID_ARGUMENT);
    CHECK(gauss_pivot(A, b, TASK9_MAX_N + 1, stable) == NUM_INVALID_ARGUMENT);
}

static void test_jacobian(void)
{
    GROUP("analytic 5x5 Jacobian at the exact root");
    double x[5] = {1, 1, 1, 1, 1};
    double J[25] = {0};
    CHECK(system5_analytic_jac(x, J, 5, NULL));
    for (int i = 0; i < 5; ++i)
        for (int k = 0; k < 5; ++k) {
            double expected = i == 4 ? 1 : (1 + (i == k ? 1 : 0));
            CHECK(J[i * 5 + k] == expected);
        }

    GROUP("numeric Jacobian, F(x) evaluation count and accuracy");
    double N[25] = {0};
    int calls = -1;
    CHECK(jacob(system5, NULL, x, 5, N, &calls) == NUM_OK);
    CHECK(calls == 6);
    for (int i = 0; i < 25; ++i)
        CHECK(close_enough(N[i], J[i], 4e-7, 4e-7));

    GROUP("product derivatives remain correct when one x[k] is zero");
    double xzero[5] = {0, 2, 3, 4, 5};
    CHECK(system5_analytic_jac(xzero, J, 5, NULL));
    CHECK(J[20] == 120.0);
    for (int k = 1; k < 5; ++k) CHECK(J[20 + k] == 0.0);
    CHECK(jacob(system5, NULL, xzero, 5, N, &calls) == NUM_OK);
    CHECK(calls == 6);
    for (int i = 0; i < 25; ++i)
        CHECK(close_enough(N[i], J[i], 4e-7, 4e-7));

    GROUP("numeric Jacobian at x=0 and singular direction");
    double v = 0;
    double jac = 123;
    CHECK(jacob(scalar_square, NULL, &v, 1, &jac, &calls) == NUM_OK);
    CHECK(calls == 2);
    CHECK(fabs(jac) < 1e-6);

    GROUP("numeric Jacobian failure leaves output unchanged");
    jac = 42;
    CHECK(jacob(failing_callback, NULL, &v, 1, &jac, &calls) == NUM_NONFINITE);
    CHECK(jac == 42);
    CHECK(jacob(nan_callback, NULL, &v, 1, &jac, &calls) == NUM_NONFINITE);
    CHECK(jac == 42);
    CHECK(jacob(scalar_square, NULL, NULL, 1, &jac, &calls) == NUM_INVALID_ARGUMENT);
    CHECK(jacob(scalar_square, NULL, &v, 0, &jac, &calls) == NUM_INVALID_ARGUMENT);
}

static void test_textbook_roots(void)
{
    GROUP("textbook solution (1,1,1,1,1), analytic vs numeric");
    const double start[5] = {1.1, 1.1, 1.1, 1.1, 0.5};
    double a[5] = {0}, b[5] = {0}, residual[5] = {0};
    newton_stats st_a, st_b;
    CHECK(newt(system5, system5_analytic_jac, NULL,
               start, 5, 1e-11, 60, a, &st_a) == NUM_OK);
    CHECK(newt(system5, NULL, NULL,
               start, 5, 1e-11, 60, b, &st_b) == NUM_OK);
    for (int i = 0; i < 5; ++i) {
        CHECK(close_enough(a[i], 1, 1e-10, 1e-10));
        CHECK(close_enough(b[i], 1, 1e-10, 1e-10));
        CHECK(close_enough(a[i], b[i], 1e-9, 1e-9));
    }
    CHECK(system5(a, residual, 5, NULL));
    for (int i = 0; i < 5; ++i) CHECK(fabs(residual[i]) < 1e-11);
    CHECK(st_a.iterations > 0 && st_a.iterations < 20);
    CHECK(st_b.iterations > 0 && st_b.iterations < 20);
    CHECK(st_b.function_calls > st_a.function_calls);
    CHECK(st_a.jacobian_calls == st_a.linear_solves);
    CHECK(st_b.jacobian_calls == st_b.linear_solves);
    CHECK(st_a.residual_inf < 1e-11 && st_b.residual_inf < 1e-11);

    GROUP("textbook second solution, both Jacobians");
    const double second_start[5] = {0.88, 0.88, 0.88, 0.88, 1.6};
    CHECK(newt(system5, system5_analytic_jac, NULL,
               second_start, 5, 1e-11, 60, a, &st_a) == NUM_OK);
    CHECK(newt(system5, NULL, NULL,
               second_start, 5, 1e-11, 60, b, &st_b) == NUM_OK);
    for (int i = 0; i < 4; ++i) {
        CHECK(close_enough(a[i], 0.916354582533849, 1e-11, 1e-11));
        CHECK(close_enough(b[i], a[i], 1e-10, 1e-10));
    }
    CHECK(close_enough(a[4], 1.41822708733075, 1e-11, 1e-11));
    CHECK(close_enough(b[4], a[4], 1e-10, 1e-10));
    CHECK(system5(b, residual, 5, NULL));
    for (int i = 0; i < 5; ++i) CHECK(fabs(residual[i]) < 1e-11);
    CHECK(st_b.function_calls > st_a.function_calls);
}

static void test_generic_newton(void)
{
    GROUP("generic scalar nonlinear equation x^2=2");
    double init = 1.5, result = -100;
    newton_stats st;
    CHECK(newt(scalar_square, scalar_square_jac, NULL,
               &init, 1, 1e-13, 30, &result, &st) == NUM_OK);
    CHECK(close_enough(result, sqrt(2), 1e-13, 1e-13));
    CHECK(st.function_calls > 0 && st.linear_solves > 0);
    result = -100;
    CHECK(newt(scalar_square, NULL, NULL,
               &init, 1, 1e-13, 30, &result, &st) == NUM_OK);
    CHECK(close_enough(result, sqrt(2), 1e-13, 1e-13));

    GROUP("solution already at initial point: no Newton steps");
    init = sqrt(2);
    result = -1;
    CHECK(newt(scalar_square, scalar_square_jac, NULL,
               &init, 1, 1e-12, 30, &result, &st) == NUM_OK);
    CHECK(result == init && st.iterations == 0 && st.function_calls == 1);

    GROUP("line search protects a bad full Newton step");
    init = 0.1;
    result = 5;
    CHECK(newt(cubic, cubic_jac, NULL,
               &init, 1, 1e-12, 60, &result, &st) == NUM_OK);
    CHECK(close_enough(result, 1, 1e-12, 1e-12));
    CHECK(st.backtracks > 0);
}

static void test_errors(void)
{
    GROUP("exactly singular Jacobian");
    double init = 0, result = 123;
    newton_stats st;
    CHECK(newt(never_zero, never_zero_jac, NULL,
               &init, 1, 1e-12, 4, &result, &st) == NUM_SINGULAR);
    CHECK(result == 123);

    GROUP("stagnation when residual is constant");
    init = 4;
    result = 77;
    CHECK(newt(constant_one, constant_jac_one, NULL,
               &init, 1, 1e-12, 8, &result, &st) == NUM_STAGNATION);
    CHECK(result == 77);

    GROUP("maximum number of iterations exhausted");
    init = 2;
    result = 44;
    CHECK(newt(scalar_square, scalar_square_jac, NULL,
               &init, 1, 1e-14, 1, &result, &st) == NUM_NO_CONVERGENCE);
    CHECK(result == 44);
    CHECK(st.iterations == 1);

    GROUP("failed or nonfinite callbacks");
    init = 1;
    result = 31;
    CHECK(newt(failing_callback, NULL, NULL,
               &init, 1, 1e-12, 20, &result, &st) == NUM_NONFINITE);
    CHECK(result == 31);
    CHECK(newt(nan_callback, NULL, NULL,
               &init, 1, 1e-12, 20, &result, &st) == NUM_NONFINITE);
    CHECK(result == 31);
    CHECK(newt(scalar_square, failing_jac, NULL,
               &init, 1, 1e-12, 20, &result, &st) == NUM_NONFINITE);
    CHECK(result == 31);
    CHECK(newt(scalar_square, nan_jac, NULL,
               &init, 1, 1e-12, 20, &result, &st) == NUM_NONFINITE);
    CHECK(result == 31);

    GROUP("nonlinear solver parameter errors");
    CHECK(newt(NULL, NULL, NULL, &init, 1, 1e-12, 10, &result, &st) == NUM_INVALID_ARGUMENT);
    CHECK(newt(scalar_square, NULL, NULL, NULL, 1, 1e-12, 10, &result, &st) == NUM_INVALID_ARGUMENT);
    CHECK(newt(scalar_square, NULL, NULL, &init, 0, 1e-12, 10, &result, &st) == NUM_INVALID_ARGUMENT);
    CHECK(newt(scalar_square, NULL, NULL, &init, TASK9_MAX_N + 1, 1e-12, 10, &result, &st) == NUM_INVALID_ARGUMENT);
    CHECK(newt(scalar_square, NULL, NULL, &init, 1, -1, 10, &result, &st) == NUM_INVALID_ARGUMENT);
    CHECK(newt(scalar_square, NULL, NULL, &init, 1, NAN, 10, &result, &st) == NUM_INVALID_ARGUMENT);
    CHECK(newt(scalar_square, NULL, NULL, &init, 1, 1e-12, 0, &result, &st) == NUM_INVALID_ARGUMENT);
    init = NAN;
    CHECK(newt(scalar_square, NULL, NULL, &init, 1, 1e-12, 10, &result, &st) == NUM_INVALID_ARGUMENT);
    CHECK(result == 31);
}

static unsigned int seed = 0xC0FFEEu;
static double random01(void)
{
    seed = seed * 1664525u + 1013904223u;
    return (double)(seed >> 8) / 16777216.0;
}

static void test_random_linear_systems(void)
{
    GROUP("50 reproducible n=2..6 full-rank nonlinear API tests");
    int good = 0;
    int accurate = 0;
    int cheaper_analytic = 0;
    for (int t = 0; t < 50; ++t) {
        linear_context ctx = {0, {0}, {0}};
        int n = 2 + t % 5;
        ctx.n = n;
        double start[6] = {0};
        double solution_a[6] = {0}, solution_n[6] = {0};
        for (int i = 0; i < n; ++i) {
            ctx.target[i] = random01() * 4.0 - 2.0;
            start[i] = ctx.target[i] + random01() * 0.8 - 0.4;
            for (int k = 0; k < n; ++k) {
                ctx.A[i * n + k] = random01() * 0.3 - 0.15;
                if (i == k) ctx.A[i * n + k] += 2.0;
            }
        }
        newton_stats sa, sn;
        num_status ra = newt(shifted_linear, shifted_linear_jac, &ctx,
                             start, n, 1e-12, 10, solution_a, &sa);
        num_status rn = newt(shifted_linear, NULL, &ctx,
                             start, n, 1e-12, 10, solution_n, &sn);
        if (ra == NUM_OK && rn == NUM_OK) {
            ++good;
            int both = 1;
            for (int i = 0; i < n; ++i) {
                if (!close_enough(solution_a[i], ctx.target[i], 1e-9, 1e-9)
                    || !close_enough(solution_n[i], ctx.target[i], 1e-9, 1e-9))
                    both = 0;
            }
            if (both) ++accurate;
            if (sn.function_calls > sa.function_calls)
                ++cheaper_analytic;
        }
    }
    CHECK(good == 50);
    CHECK(accurate == 50);
    CHECK(cheaper_analytic == 50);
}

int main(void)
{
    test_gauss();
    test_jacobian();
    test_textbook_roots();
    test_generic_newton();
    test_errors();
    test_random_linear_systems();
    printf("Test groups: %d; checks: %d; failures: %d\n",
           groups, checks, failures);
    return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
