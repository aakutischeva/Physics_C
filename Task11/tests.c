#include "ode_system.h"

#include <float.h>
#include <math.h>
#include <stdio.h>

static unsigned int groups = 0U, checks = 0U, failures = 0U;

#define CHECK(condition) do { \
    ++checks; \
    if (!(condition)) { \
        ++failures; \
        fprintf(stderr, "FAIL %s:%d: %s\n", __FILE__, __LINE__, #condition); \
    } \
} while (0)

static void start_group(const char *name)
{
    printf("[%u] %s\n", ++groups, name);
}

static int close_enough(double actual, double expected, double rel, double abs_tol)
{
    return isfinite(actual) && isfinite(expected)
        && fabs(actual - expected) <= abs_tol + rel * fabs(expected);
}

static int vector_close(const double actual[2], const double expected[2],
                        double rel, double abs_tol)
{
    return close_enough(actual[0], expected[0], rel, abs_tol)
        && close_enough(actual[1], expected[1], rel, abs_tol);
}

static double max_error(const double a[2], const double b[2])
{
    return fmax(fabs(a[0] - b[0]), fabs(a[1] - b[1]));
}

static void test_eigenproblem(void)
{
    double slow[2] = {1.0, 4.0}, fast[2] = {1.0, -3.0};
    start_group("Matrix eigenvectors and eigenvalues from the textbook");
    CHECK(STIFF_A[0][0]*slow[0]+STIFF_A[0][1]*slow[1] == -7.0);
    CHECK(STIFF_A[1][0]*slow[0]+STIFF_A[1][1]*slow[1] == -28.0);
    CHECK(STIFF_A[0][0]*fast[0]+STIFF_A[0][1]*fast[1] == -14000.0);
    CHECK(STIFF_A[1][0]*fast[0]+STIFF_A[1][1]*fast[1] == 42000.0);
    CHECK(STIFF_A[0][0] + STIFF_A[1][1] == -14007.0);
    CHECK(STIFF_A[0][0] * STIFF_A[1][1]
          - STIFF_A[0][1] * STIFF_A[1][0] == 98000.0);
}

static void test_exact(void)
{
    double y0[2] = {1.0, 4.0}, got[2] = {0.0, 0.0}, expected[2];
    start_group("Analytic solution for prescribed initial condition");
    CHECK(ode_stiff_exact(0.0, y0, got) == ODE_OK);
    CHECK(vector_close(got, y0, 0.0, 1e-15));
    CHECK(ode_stiff_exact(0.2, y0, got) == ODE_OK);
    expected[0] = exp(-1.4);
    expected[1] = 4.0 * exp(-1.4);
    CHECK(vector_close(got, expected, 3e-15, 1e-15));
}

static void test_exact_modes(void)
{
    double fast0[2] = {1.0, -3.0};
    double mixed[2] = {1.5, 2.5}, got[2];
    double expected_fast[2] = {exp(-1.4), -3.0*exp(-1.4)};
    start_group("Exact fast eigenmode and mixed-mode decomposition");
    CHECK(ode_stiff_exact(0.0001, fast0, got) == ODE_OK);
    CHECK(vector_close(got, expected_fast, 3e-15, 0));
    CHECK(ode_stiff_exact(0.0, mixed, got) == ODE_OK);
    CHECK(vector_close(got, mixed, 1e-15, 1e-15));
    CHECK(ode_stiff_exact(0.01, mixed, got) == ODE_OK);
    CHECK(close_enough(got[0],
          ((mixed[1]+3*mixed[0])/7)*exp(-0.07)
          + ((4*mixed[0]-mixed[1])/7)*exp(-140), 1e-14, 1e-15));
}

static void test_euler(void)
{
    const double zero[2][2] = {{0.0, 0.0}, {0.0, 0.0}};
    const double diag[2][2] = {{-2.0, 0.0}, {0.0, -3.0}};
    double init[2] = {1.0, 4.0}, got[2] = {0.0, 0.0};
    double expected[2] = {0.8, 2.8};
    start_group("Explicit Euler: simple formula, zero matrix, step sign");
    CHECK(ode_euler_step(diag, init, 0.1, got) == ODE_OK);
    CHECK(vector_close(got, expected, 2e-15, 2e-15));
    CHECK(ode_euler_step(zero, init, 0.1, got) == ODE_OK);
    CHECK(vector_close(got, init, 0.0, 0.0));
    CHECK(ode_euler_step(diag, init, -0.1, got) == ODE_OK);
    CHECK(vector_close(got, (double[2]){1.2, 5.2}, 2e-15, 2e-15));
    CHECK(ode_euler_step(diag, init, 0.0, got) == ODE_OK);
    CHECK(vector_close(got, init, 0.0, 0.0));
}

static void test_bdf1(void)
{
    const double diag[2][2] = {{-2.0, 0.0}, {0.0, -3.0}};
    const double zero[2][2] = {{0.0, 0.0}, {0.0, 0.0}};
    double init[2] = {1.0, 2.0}, got[2];
    start_group("BDF1 / backward Euler, including zero and negative step");
    CHECK(ode_bdf1_step(diag, init, 0.1, got) == ODE_OK);
    CHECK(vector_close(got, (double[2]){1.0/1.2, 2.0/1.3}, 2e-15, 1e-15));
    CHECK(ode_bdf1_step(diag, init, 0.0, got) == ODE_OK);
    CHECK(vector_close(got, init, 0.0, 0.0));
    CHECK(ode_bdf1_step(zero, init, 2.0, got) == ODE_OK);
    CHECK(vector_close(got, init, 0.0, 0.0));
    CHECK(ode_bdf1_step(diag, init, -0.1, got) == ODE_OK);
    CHECK(vector_close(got, (double[2]){1.25, 2.0/0.7}, 2e-15, 1e-15));
}

static void test_bdf2(void)
{
    const double diag[2][2] = {{-2.0, 0.0}, {0.0, -3.0}};
    const double zero[2][2] = {{0.0, 0.0}, {0.0, 0.0}};
    double previous[2] = {1.0, 2.0}, current[2] = {0.8, 1.3};
    double got[2];
    start_group("BDF2 formula and zero matrix");
    CHECK(ode_bdf2_step(diag, previous, current, 0.1, got) == ODE_OK);
    CHECK(vector_close(got, (double[2]){2.2/3.4, 3.2/3.6}, 3e-15, 1e-15));
    CHECK(ode_bdf2_step(zero, previous, current, 0.1, got) == ODE_OK);
    CHECK(vector_close(got, (double[2]){(4*.8-1)/3, (4*1.3-2)/3},
                       3e-15, 1e-15));
}

static void test_pivot_and_singular(void)
{
    const double swapping[2][2] = {{1.0, -1.0}, {-1.0, 0.0}};
    const double singular1[2][2] = {{1.0, 0.0}, {0.0, 1.0}};
    const double singular2[2][2] = {{1.5, 0.0}, {0.0, 1.5}};
    double curr[2] = {1.0, 2.0}, previous[2] = {3.0, 4.0};
    double got[2] = {42.0, 43.0};
    start_group("Pivot swapping and singular implicit matrices");
    CHECK(ode_bdf1_step(swapping, curr, 1.0, got) == ODE_OK);
    CHECK(vector_close(got, (double[2]){1.0, 1.0}, 0, 1e-15));
    got[0] = 42; got[1] = 43;
    CHECK(ode_bdf1_step(singular1, curr, 1.0, got) == ODE_SINGULAR);
    CHECK(got[0] == 42 && got[1] == 43);
    CHECK(ode_bdf2_step(singular2, previous, curr, 1.0, got) == ODE_SINGULAR);
    CHECK(got[0] == 42 && got[1] == 43);
}

static void test_validation(void)
{
    const double m[2][2] = {{1.0, 0.0}, {0.0, 1.0}};
    const double invalid_m[2][2] = {{1.0, 0.0}, {NAN, 1.0}};
    double y[2] = {1.0, 2.0}, bad[2] = {NAN, 1.0}, out[2] = {42.0, 43.0};
    start_group("NULL pointers and non-finite arguments");
    CHECK(ode_euler_step(NULL, y, .1, out) == ODE_BAD_ARGUMENT);
    CHECK(ode_euler_step(m, NULL, .1, out) == ODE_BAD_ARGUMENT);
    CHECK(ode_euler_step(m, y, .1, NULL) == ODE_BAD_ARGUMENT);
    CHECK(ode_euler_step(m, y, NAN, out) == ODE_NONFINITE);
    CHECK(ode_euler_step(m, y, INFINITY, out) == ODE_NONFINITE);
    CHECK(ode_euler_step(m, bad, .1, out) == ODE_NONFINITE);
    CHECK(ode_bdf1_step(invalid_m, y, .1, out) == ODE_NONFINITE);
    CHECK(ode_bdf2_step(m, NULL, y, .1, out) == ODE_BAD_ARGUMENT);
    CHECK(ode_bdf2_step(m, bad, y, .1, out) == ODE_NONFINITE);
    CHECK(out[0] == 42.0 && out[1] == 43.0);
}

static void test_ranges(void)
{
    const double huge[2][2] = {{DBL_MAX, DBL_MAX}, {DBL_MAX, DBL_MAX}};
    const double zero[2][2] = {{0.0, 0.0}, {0.0, 0.0}};
    double y[2] = {DBL_MAX, DBL_MAX}, other[2] = {-DBL_MAX, -DBL_MAX};
    double out[2] = {41.0, 42.0};
    start_group("Overflow, large finite inputs, and unchanged results");
    CHECK(ode_euler_step(huge, y, 1.0, out) == ODE_RANGE);
    CHECK(out[0] == 41 && out[1] == 42);
    CHECK(ode_bdf2_step(zero, other, y, 0.0, out) == ODE_RANGE);
    CHECK(out[0] == 41 && out[1] == 42);
    CHECK(ode_bdf1_step(zero, y, .2, out) == ODE_OK);
    CHECK(out[0] == DBL_MAX && out[1] == DBL_MAX);
}

static void test_aliasing(void)
{
    const double diag[2][2] = {{-2.0, 0.0}, {0.0, -3.0}};
    double y[2] = {1.0, 2.0}, previous[2] = {1.0, 2.0};
    double current[2] = {0.8, 1.3};
    start_group("Output may alias an input vector");
    CHECK(ode_euler_step(diag, y, 0.1, y) == ODE_OK);
    CHECK(vector_close(y, (double[2]){0.8, 1.4}, 2e-15, 1e-15));
    CHECK(ode_bdf1_step(diag, y, 0.1, y) == ODE_OK);
    CHECK(vector_close(y, (double[2]){0.8/1.2, 1.4/1.3}, 2e-15, 1e-15));
    CHECK(ode_bdf2_step(diag, previous, current, 0.1, current) == ODE_OK);
    CHECK(vector_close(current, (double[2]){2.2/3.4, 3.2/3.6}, 3e-15, 1e-15));
}

static void test_exact_validation(void)
{
    double init[2] = {1.0, 4.0}, bad[2] = {INFINITY, 4.0};
    double out[2] = {42.0, 43.0};
    start_group("Exact-solution domain and no partial writes");
    CHECK(ode_stiff_exact(-1.0, init, out) == ODE_BAD_ARGUMENT);
    CHECK(ode_stiff_exact(0.0, bad, out) == ODE_NONFINITE);
    CHECK(ode_stiff_exact(NAN, init, out) == ODE_NONFINITE);
    CHECK(ode_stiff_exact(0, NULL, out) == ODE_BAD_ARGUMENT);
    CHECK(ode_stiff_exact(0, init, NULL) == ODE_BAD_ARGUMENT);
    CHECK(out[0] == 42 && out[1] == 43);
}

static int integrate(double h, int steps, double *error_bdf1,
                     double *error_bdf2, double *euler_amplitude)
{
    int k;
    double initial[2] = {1.0+1e-12, 4.0};
    double previous[2] = {initial[0],initial[1]};
    double first[2] = {initial[0],initial[1]};
    double second[2] = {initial[0],initial[1]};
    double explicit[2] = {initial[0],initial[1]};
    double next[2], exact[2];
    ode_status rc;
    for (k=1; k<=steps; ++k) {
        rc = ode_euler_step(STIFF_A, explicit, h, next);
        if (rc != ODE_OK) return 0;
        explicit[0]=next[0]; explicit[1]=next[1];
        rc=ode_bdf1_step(STIFF_A, first, h, next);
        if (rc != ODE_OK) return 0;
        first[0]=next[0]; first[1]=next[1];
        if (k==1) {
            second[0]=first[0]; second[1]=first[1];
        } else {
            rc=ode_bdf2_step(STIFF_A, previous, second, h, next);
            if (rc!=ODE_OK) return 0;
            previous[0]=second[0]; previous[1]=second[1];
            second[0]=next[0]; second[1]=next[1];
        }
    }
    rc=ode_stiff_exact(h*(double)steps, initial, exact);
    if (rc!=ODE_OK) return 0;
    *error_bdf1=max_error(first,exact);
    *error_bdf2=max_error(second,exact);
    *euler_amplitude=fabs(explicit[0]);
    return 1;
}

static void test_stiff(void)
{
    double e1 = 0.0, e2 = 0.0, expl = 0.0;
    start_group("Stiff example h=0.004: explicit Euler diverges, BDF stable");
    CHECK(integrate(.004,50,&e1,&e2,&expl));
    CHECK(expl > 1e30);
    CHECK(e1 < 0.025 && e1 > 0.01);
    CHECK(e2 < 0.0005 && e2 > 0);
    CHECK(e2 < e1/30);
}

static void test_convergence(void)
{
    double e1a=0,e2a=0,exp_a=0, e1b=0,e2b=0,exp_b=0;
    start_group("Decreasing h improves BDF1 and BDF2 error");
    CHECK(integrate(.004,50,&e1a,&e2a,&exp_a));
    CHECK(integrate(.002,100,&e1b,&e2b,&exp_b));
    CHECK(e1b < e1a*0.55);
    CHECK(e2b < e2a*0.35);
    CHECK(e2b < e1b);
}

static void test_small_coefficients(void)
{
    const double a[2][2] = {{-1e-120,0},{0,-1e120}};
    double y[2] = {1.0,2.0}, out[2] = {0,0};
    start_group("Very different eigenvalue magnitudes");
    CHECK(ode_bdf1_step(a,y,1e-10,out) == ODE_OK);
    CHECK(close_enough(out[0],1.0,1e-15,0));
    CHECK(close_enough(out[1],2e-110,1e-14,0));
}


static unsigned int random_state = 20261203U;

static double random_unit(void)
{
    random_state = 1664525U * random_state + 1013904223U;
    return (double)(random_state >> 8) / 16777216.0;
}

static void test_random_linear_residuals(void)
{
    int k, i;
    start_group("200 reproducible systems: residual checks for BDF1/BDF2");
    for (k = 0; k < 200; ++k) {
        const double a[2][2] = {
            {-1.0 - 20.0 * random_unit(), 2.0 * random_unit() - 1.0},
            {2.0 * random_unit() - 1.0, -1.0 - 20.0 * random_unit()}
        };
        double previous[2] = {2.0 * random_unit() - 1.0,
                               2.0 * random_unit() - 1.0};
        double current[2] = {2.0 * random_unit() - 1.0,
                              2.0 * random_unit() - 1.0};
        double bdf1[2] = {0.0, 0.0}, bdf2[2] = {0.0, 0.0};
        double h = 0.001 + 0.02 * random_unit();
        CHECK(ode_bdf1_step(a, current, h, bdf1) == ODE_OK);
        CHECK(ode_bdf2_step(a, previous, current, h, bdf2) == ODE_OK);
        for (i = 0; i < 2; ++i) {
            long double a1 = (long double)a[i][0] * bdf1[0]
                           + (long double)a[i][1] * bdf1[1];
            long double a2 = (long double)a[i][0] * bdf2[0]
                           + (long double)a[i][1] * bdf2[1];
            long double r1 = (long double)bdf1[i] - (long double)h * a1
                           - (long double)current[i];
            long double r2 = 3.0L * bdf2[i] - 2.0L * (long double)h * a2
                           - (4.0L * current[i] - previous[i]);
            CHECK(fabsl(r1) <= 1e-12L * (1.0L + fabsl(current[i])));
            CHECK(fabsl(r2) <= 1e-12L * (1.0L + fabsl(current[i]) + fabsl(previous[i])));
        }
    }
}

static void test_messages(void)
{
    int i;
    start_group("Every status has a nonempty error message");
    for (i=ODE_OK; i<=ODE_RANGE; ++i) {
        const char *msg=ode_status_message((ode_status)i);
        CHECK(msg!=NULL && *msg!='\0');
    }
    CHECK(ode_status_message((ode_status)1234)!=NULL);
}

int main(void)
{
    test_eigenproblem();
    test_exact();
    test_exact_modes();
    test_euler();
    test_bdf1();
    test_bdf2();
    test_pivot_and_singular();
    test_validation();
    test_ranges();
    test_aliasing();
    test_exact_validation();
    test_stiff();
    test_convergence();
    test_small_coefficients();
    test_random_linear_residuals();
    test_messages();
    printf("Test groups: %u; checks: %u; failures: %u\n",
           groups, checks, failures);
    return failures == 0 ? 0 : 1;
}
