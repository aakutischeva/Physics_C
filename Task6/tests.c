#include "linal.h"

#include <errno.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static unsigned groups = 0U;
static unsigned checks = 0U;
static unsigned failures = 0U;

#define CHECK(test, message)                                                \
    do {                                                                    \
        ++checks;                                                           \
        if (!(test)) {                                                      \
            ++failures;                                                     \
            fprintf(stderr, "FAIL [%s:%d]: %s\n", __FILE__, __LINE__,     \
                    message);                                               \
        }                                                                   \
    } while (0)

static int close_to(double x, double expected, double tol)
{
    return isfinite(x) && fabs(x - expected) <= tol;
}

static void test_allocation_and_fill(void)
{
    ++groups;
    double **a = alloc2d(2, 3);
    CHECK(a != NULL, "2x3 allocation");
    if (a != NULL) {
        int zero = 1;
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 3; ++j)
                zero = zero && a[i][j] == 0.0;
        CHECK(zero, "matrix starts zero-initialized");

        fill(a, 2, 3, 2.5);
        int filled = 1;
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 3; ++j)
                filled = filled && a[i][j] == 2.5;
        CHECK(filled, "fill changes every element");

        fill(a, 2, 3, NAN);
        CHECK(errno == EDOM, "fill rejects NaN");
        CHECK(a[0][0] == 2.5 && a[1][2] == 2.5,
              "invalid fill does not modify matrix");
        free2d(a, 2, 3);
    }

    CHECK(alloc2d(0, 3) == NULL && errno == EINVAL,
          "zero row count rejected");
    CHECK(alloc2d(2, -1) == NULL && errno == EINVAL,
          "negative column count rejected");
    free2d(NULL, 0, 0);
    CHECK(1, "free2d(NULL) is a no-op");
}

static void test_vector_norm(void)
{
    ++groups;
    double a[2] = {3.0, 4.0};
    CHECK(close_to(vabs(a, 2), 5.0, 1e-15), "3-4-5 vector");

    double small[2] = {1e-300, 1e-300};
    CHECK(close_to(vabs(small, 2) / 1e-300, sqrt(2.0), 1e-14),
          "tiny components do not vanish when squared");

    double large[2] = {1e308, 1e308};
    CHECK(close_to(vabs(large, 2) / 1e308, sqrt(2.0), 1e-14),
          "large components do not overflow when squared");

    double overflow[2] = {DBL_MAX, DBL_MAX};
    CHECK(isnan(vabs(overflow, 2)) && errno == ERANGE,
          "out-of-range norm reported");

    double nan_vec[2] = {1.0, NAN};
    CHECK(isnan(vabs(nan_vec, 2)) && errno == EDOM,
          "NaN component rejected");
    CHECK(isnan(vabs(NULL, 2)) && errno == EINVAL,
          "NULL vector rejected");
    CHECK(isnan(vabs(a, 0)) && errno == EINVAL,
          "zero vector length rejected");

    double zeros[3] = {0, 0, 0};
    CHECK(vabs(zeros, 3) == 0.0, "zero vector norm");
}

static void test_scalar_product(void)
{
    ++groups;
    double a[3] = {1, 2, 3};
    double b[3] = {4, 5, 6};
    CHECK(scal_prod(a, b, 3) == 32.0, "three-component dot product");
    CHECK(scal_prod(a, a, 3) == 14.0, "vector squared norm");

    double cancel_a[3] = {1e16, 1, -1e16};
    double ones[3] = {1, 1, 1};
    CHECK(scal_prod(cancel_a, ones, 3) == 1.0,
          "compensated cancellation preserves small term");

    double huge[1] = {1e200};
    CHECK(isnan(scal_prod(huge, huge, 1)) && errno == ERANGE,
          "dot product overflow rejected");

    double nan_a[2] = {1.0, NAN};
    CHECK(isnan(scal_prod(nan_a, b, 2)) && errno == EDOM,
          "non-finite dot input rejected");
    CHECK(isnan(scal_prod(a, NULL, 3)) && errno == EINVAL,
          "NULL second vector rejected");
    CHECK(isnan(scal_prod(a, b, -1)) && errno == EINVAL,
          "negative length rejected");
}

static void test_matrix_product(void)
{
    ++groups;
    double **a = alloc2d(2, 3);
    double **b = alloc2d(3, 2);
    double **c = alloc2d(2, 2);
    CHECK(a != NULL && b != NULL && c != NULL,
          "rectangular product matrices allocated");
    if (a == NULL || b == NULL || c == NULL) {
        free2d(a, 2, 3); free2d(b, 3, 2); free2d(c, 2, 2);
        return;
    }

    const double av[2][3] = {{1, 2, 3}, {4, 5, 6}};
    const double bv[3][2] = {{7, 8}, {9, 10}, {11, 12}};
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 3; ++j)
            a[i][j] = av[i][j];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 2; ++j)
            b[i][j] = bv[i][j];

    matrix_prod(a, b, c, 2, 3);
    CHECK(errno == 0, "matrix_prod succeeds");
    CHECK(c[0][0] == 58 && c[0][1] == 64,
          "first result row correct");
    CHECK(c[1][0] == 139 && c[1][1] == 154,
          "second result row correct");

    fill(c, 2, 2, 42.0);
    matrix_prod(NULL, b, c, 2, 3);
    CHECK(errno == EINVAL, "NULL matrix rejected");
    CHECK(c[0][0] == 42.0 && c[1][1] == 42.0,
          "output unchanged after invalid input");

    a[1][1] = NAN;
    matrix_prod(a, b, c, 2, 3);
    CHECK(errno == EDOM, "non-finite matrix element rejected");
    CHECK(c[0][0] == 42.0 && c[1][1] == 42.0,
          "numeric error does not partially overwrite output");

    free2d(a, 2, 3);
    free2d(b, 3, 2);
    free2d(c, 2, 2);
}

static void test_general_rectangular_product(void)
{
    ++groups;
    double **a = alloc2d(2, 3);
    double **b = alloc2d(3, 4);
    double **c = alloc2d(2, 4);
    CHECK(a != NULL && b != NULL && c != NULL,
          "general rectangular matrices allocated");
    if (a == NULL || b == NULL || c == NULL) {
        free2d(a, 2, 3); free2d(b, 3, 4); free2d(c, 2, 4);
        return;
    }

    const double av[2][3] = {{1, 2, 3}, {4, 5, 6}};
    const double bv[3][4] = {{1, 0, 0, 0},
                             {0, 1, 0, 0},
                             {0, 0, 1, 1}};
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 3; ++j)
            a[i][j] = av[i][j];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 4; ++j)
            b[i][j] = bv[i][j];

    matrix_prod_rect(a, b, c, 2, 3, 4);
    CHECK(errno == 0, "general rectangular multiplication succeeds");
    int correct = 1;
    const double expected[2][4] = {{1, 2, 3, 3}, {4, 5, 6, 6}};
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 4; ++j)
            correct = correct && c[i][j] == expected[i][j];
    CHECK(correct, "2x3 times 3x4 gives 2x4");

    free2d(a, 2, 3);
    free2d(b, 3, 4);
    free2d(c, 2, 4);
}

static void test_in_place_product(void)
{
    ++groups;
    double **a = alloc2d(2, 2);
    double **b = alloc2d(2, 2);
    CHECK(a != NULL && b != NULL, "square matrices allocated");
    if (a == NULL || b == NULL) {
        free2d(a, 2, 2); free2d(b, 2, 2);
        return;
    }

    a[0][0]=1; a[0][1]=2; a[1][0]=3; a[1][1]=4;
    b[0][0]=5; b[0][1]=6; b[1][0]=7; b[1][1]=8;
    matrix_prod(a, b, a, 2, 2);
    CHECK(errno == 0, "in-place multiplication succeeds");
    CHECK(a[0][0]==19 && a[0][1]==22 && a[1][0]==43 && a[1][1]==50,
          "in-place output is correct");

    free2d(a, 2, 2);
    free2d(b, 2, 2);
}

static void test_matrix_edge_cases(void)
{
    ++groups;
    double **a = alloc2d(1, 1);
    double **b = alloc2d(1, 1);
    double **c = alloc2d(1, 1);
    CHECK(a != NULL && b != NULL && c != NULL,
          "1x1 matrices allocated");
    if (a == NULL || b == NULL || c == NULL) {
        free2d(a, 1, 1); free2d(b, 1, 1); free2d(c, 1, 1);
        return;
    }

    a[0][0] = -3.0;
    b[0][0] = 2.0;
    matrix_prod(a, b, c, 1, 1);
    CHECK(errno == 0 && c[0][0] == -6.0, "1x1 multiplication");

    b[0][0] = 0.0;
    matrix_prod(a, b, c, 1, 1);
    CHECK(errno == 0 && c[0][0] == 0.0, "multiplication by zero");

    c[0][0] = 17.0;
    matrix_prod_rect(a, b, c, 1, 0, 1);
    CHECK(errno == EINVAL && c[0][0] == 17.0,
          "invalid inner dimension preserves output");

    a[0][0] = 1e200;
    b[0][0] = 1e200;
    matrix_prod(a, b, c, 1, 1);
    CHECK(errno == ERANGE && c[0][0] == 17.0,
          "overflow preserves output");

    a[0][0] = 1e-200;
    b[0][0] = 1e-200;
    matrix_prod(a, b, c, 1, 1);
    CHECK(errno == ERANGE && c[0][0] == 17.0,
          "nonzero underflow preserves output");

    b[0][0] = INFINITY;
    matrix_prod(a, b, c, 1, 1);
    CHECK(errno == EDOM && c[0][0] == 17.0,
          "infinite element rejected without output change");

    show2d(NULL, 1, 1);
    CHECK(errno == EINVAL, "show2d rejects NULL");
    show2d(c, 1, 0);
    CHECK(errno == EINVAL, "show2d rejects invalid dimensions");

    free2d(a, 1, 1);
    free2d(b, 1, 1);
    free2d(c, 1, 1);
}

static void test_gauss_regular(void)
{
    ++groups;
    double r0[3] = {2, 1, -1};
    double r1[3] = {-3, -1, 2};
    double r2[3] = {-2, 1, 2};
    double *a[3] = {r0, r1, r2};
    double rhs[3] = {8, -11, -3};
    double x[3] = {111, 111, 111};

    CHECK(gauss(a, rhs, x, 3) == 0 && errno == 0,
          "unpivoted Gaussian elimination works");
    CHECK(close_to(x[0], 2, 1e-12) && close_to(x[1], 3, 1e-12)
          && close_to(x[2], -1, 1e-12), "unpivoted solution correct");

    CHECK(gauss_pivot(a, rhs, x, 3) == 0 && errno == 0,
          "partial-pivoting Gaussian elimination works");
    CHECK(close_to(x[0], 2, 1e-12) && close_to(x[1], 3, 1e-12)
          && close_to(x[2], -1, 1e-12), "pivoted solution correct");
    CHECK(r0[0] == 2 && r1[0] == -3 && r2[0] == -2
          && rhs[0] == 8 && rhs[2] == -3,
          "both dense solvers preserve inputs");
}

static void test_gauss_pivot_and_singular(void)
{
    ++groups;
    double r0[2] = {0, 2};
    double r1[2] = {1, 3};
    double *a[2] = {r0, r1};
    double rhs[2] = {4, 7};
    double x[2] = {77, 88};

    CHECK(gauss(a, rhs, x, 2) == -1 && errno == EDOM,
          "unpivoted solver rejects zero first pivot");
    CHECK(x[0] == 77 && x[1] == 88,
          "failure leaves the old result intact");
    CHECK(gauss_pivot(a, rhs, x, 2) == 0 && errno == 0,
          "pivoting handles initial zero pivot");
    CHECK(close_to(x[0], 1, 1e-15) && close_to(x[1], 2, 1e-15),
          "row swapping gives correct solution");

    double near0[2] = {1e-20, 1};
    double near1[2] = {1, 1};
    double *near[2] = {near0, near1};
    double near_rhs[2] = {1, 2};
    CHECK(gauss_pivot(near, near_rhs, x, 2) == 0
          && close_to(x[0], 1, 1e-12) && close_to(x[1], 1, 1e-12),
          "pivoting avoids very small leading element");

    double s0[2] = {1, 2};
    double s1[2] = {2, 4};
    double *singular[2] = {s0, s1};
    double srhs[2] = {3, 6};
    x[0] = 77;
    x[1] = 88;
    CHECK(gauss(singular, srhs, x, 2) == -1 && errno == EDOM,
          "unpivoted solver detects singular system");
    CHECK(gauss_pivot(singular, srhs, x, 2) == -1 && errno == EDOM,
          "pivoted solver detects singular system");
    CHECK(x[0] == 77 && x[1] == 88,
          "singular system leaves output unchanged");
}

static void test_gauss_later_zero_pivot(void)
{
    ++groups;
    double r0[3] = {1, 2, 0};
    double r1[3] = {2, 4, 1};
    double r2[3] = {3, 0, 1};
    double *a[3] = {r0, r1, r2};
    double rhs[3] = {5, 13, 6};
    double x[3] = {10, 20, 30};

    CHECK(gauss(a, rhs, x, 3) == -1 && errno == EDOM,
          "unpivoted elimination fails at a later zero pivot");
    CHECK(x[0] == 10 && x[1] == 20 && x[2] == 30,
          "later zero pivot does not overwrite output");
    CHECK(gauss_pivot(a, rhs, x, 3) == 0 && errno == 0,
          "partial pivoting swaps rows in a later iteration");
    CHECK(close_to(x[0], 1, 1e-12) && close_to(x[1], 2, 1e-12)
          && close_to(x[2], 3, 1e-12), "later pivoting roots correct");
}

static void test_gauss_special_inputs(void)
{
    ++groups;
    double row[1] = {4};
    double *a[1] = {row};
    double rhs[1] = {12};
    double x[1] = {42};

    CHECK(gauss(a, rhs, x, 1) == 0 && x[0] == 3,
          "one-equation system basic solver");
    CHECK(gauss_pivot(a, rhs, x, 1) == 0 && x[0] == 3,
          "one-equation system pivot solver");
    CHECK(gauss(a, rhs, x, 0) == -1 && errno == EINVAL,
          "invalid system size rejected");
    CHECK(gauss_pivot(NULL, rhs, x, 1) == -1 && errno == EINVAL,
          "NULL coefficient matrix rejected");
    CHECK(gauss(a, NULL, x, 1) == -1 && errno == EINVAL,
          "NULL right-hand side rejected");
    CHECK(gauss(a, rhs, NULL, 1) == -1 && errno == EINVAL,
          "NULL output rejected");

    row[0] = NAN;
    CHECK(gauss_pivot(a, rhs, x, 1) == -1 && errno == EDOM,
          "non-finite matrix coefficient rejected");
    row[0] = 4;
    rhs[0] = INFINITY;
    CHECK(gauss(a, rhs, x, 1) == -1 && errno == EDOM,
          "non-finite RHS rejected");
    CHECK(x[0] == 3, "invalid input does not overwrite solution");

    rhs[0] = 1e300;
    row[0] = 1e-300;
    CHECK(gauss_pivot(a, rhs, x, 1) == -1 && errno == ERANGE,
          "solution outside double range rejected");
    CHECK(x[0] == 3, "overflow does not overwrite solution");

    double rhs_alias[1] = {12};
    row[0] = 4;
    CHECK(gauss_pivot(a, rhs_alias, rhs_alias, 1) == 0
          && rhs_alias[0] == 3,
          "right-hand side may also be output");
}

static void test_tridiagonal_regular(void)
{
    ++groups;
    double lo[4] = {0, -1, -1, -1};
    double di[4] = {4, 4, 4, 4};
    double up[4] = {-1, -1, -1, 0};
    double d[4] = {2, 4, 6, 13};
    double x[4] = {0, 0, 0, 0};

    CHECK(tridiag_checked(lo, di, up, d, x, 4) == 0 && errno == 0,
          "tridiagonal method solves strictly dominant system");
    CHECK(close_to(x[0], 1, 1e-12) && close_to(x[1], 2, 1e-12)
          && close_to(x[2], 3, 1e-12) && close_to(x[3], 4, 1e-12),
          "tridiagonal solution matches known roots");
    CHECK(lo[0] == 0 && di[1] == 4 && up[3] == 0 && d[3] == 13,
          "tridiagonal input buffers remain unchanged");

    errno = EDOM; /* A successful solver call must clear an earlier error. */
    tridiag(lo, di, up, d, x, 4);
    CHECK(errno == 0 && close_to(x[2], 3, 1e-12),
          "textbook void tridiag wrapper works and clears errno");

    double lower[3] = {0, -1, -1};
    double diag[3] = {2, 2, 2};
    double upper[3] = {-1, -1, 0};
    double right[3] = {0, 0, 4};
    double result[3] = {0, 0, 0};
    CHECK(tridiag_checked(lower, diag, upper, right, result, 3) == 0
          && close_to(result[0], 1, 1e-12)
          && close_to(result[1], 2, 1e-12)
          && close_to(result[2], 3, 1e-12),
          "weakly diagonally dominant tridiagonal system works");
}

static void test_tridiagonal_small_and_scaled(void)
{
    ++groups;
    double lower1[1] = {0};
    double diag1[1] = {2};
    double upper1[1] = {0};
    double d1[1] = {8};
    double x1[1] = {0};
    CHECK(tridiag_checked(lower1, diag1, upper1, d1, x1, 1) == 0
          && x1[0] == 4, "n=1 tridiagonal system");

    double lo[2] = {0, -1};
    double di[2] = {2, 2};
    double up[2] = {-1, 0};
    double d[2] = {0, 3};
    double x[2] = {0, 0};
    CHECK(tridiag_checked(lo, di, up, d, x, 2) == 0
          && close_to(x[0], 1, 1e-12) && close_to(x[1], 2, 1e-12),
          "n=2 tridiagonal system");

    CHECK(tridiag_checked(lo, di, up, d, d, 2) == 0
          && close_to(d[0], 1, 1e-12) && close_to(d[1], 2, 1e-12),
          "tridiagonal output may alias RHS");

    double scale = 1e-300;
    double tiny_lo[2] = {0, -scale};
    double tiny_di[2] = {2*scale, 2*scale};
    double tiny_up[2] = {-scale, 0};
    double tiny_rhs[2] = {0, 3*scale};
    CHECK(tridiag_checked(tiny_lo, tiny_di, tiny_up, tiny_rhs, x, 2) == 0
          && close_to(x[0], 1, 1e-12) && close_to(x[1], 2, 1e-12),
          "tiny coefficients preserve relative solution accuracy");

    double big = 1e300;
    double large_lo[2] = {0, -big};
    double large_di[2] = {2*big, 2*big};
    double large_up[2] = {-big, 0};
    double large_rhs[2] = {big, big};
    CHECK(tridiag_checked(large_lo, large_di, large_up, large_rhs, x, 2) == 0
          && close_to(x[0], 1, 1e-12) && close_to(x[1], 1, 1e-12),
          "large coefficients do not overflow intermediates");
}

static void test_tridiagonal_errors(void)
{
    ++groups;
    double lo[2] = {0, -1};
    double di[2] = {2, 2};
    double up[2] = {-1, 0};
    double d[2] = {0, 3};
    double x[2] = {77, 88};

    CHECK(tridiag_checked(lo, di, up, d, x, 0) == -1 && errno == EINVAL,
          "tridiagonal size zero rejected");
    CHECK(tridiag_checked(lo, NULL, up, d, x, 2) == -1 && errno == EINVAL,
          "tridiagonal NULL input rejected");
    CHECK(tridiag_checked(lo, di, up, d, NULL, 2) == -1 && errno == EINVAL,
          "tridiagonal NULL output rejected");
    lo[0] = 1;
    CHECK(tridiag_checked(lo, di, up, d, x, 2) == -1 && errno == EINVAL,
          "unused lower[0] must be zero");
    lo[0] = 0;
    up[1] = 2;
    CHECK(tridiag_checked(lo, di, up, d, x, 2) == -1 && errno == EINVAL,
          "unused upper[n-1] must be zero");
    up[1] = 0;
    d[0] = NAN;
    CHECK(tridiag_checked(lo, di, up, d, x, 2) == -1 && errno == EDOM,
          "NaN RHS rejected");
    d[0] = 0;
    up[0] = -3;
    CHECK(tridiag_checked(lo, di, up, d, x, 2) == -1 && errno == ERANGE,
          "non-dominant system rejected as potentially unstable");
    up[0] = -1;

    double singular_di[2] = {1, 1};
    CHECK(tridiag_checked(lo, singular_di, up, d, x, 2) == -1
          && errno == EDOM,
          "zero sweep denominator rejected");
    CHECK(x[0] == 77 && x[1] == 88,
          "all rejected tridiagonal systems preserve output");

    double small_b[1] = {1e-320};
    double zero[1] = {0};
    double one[1] = {1};
    double out[1] = {42};
    CHECK(tridiag_checked(zero, small_b, zero, one, out, 1) == -1
          && errno == ERANGE, "tridiagonal output overflow rejected");
    CHECK(out[0] == 42, "tridiagonal overflow preserves output");
}

static unsigned next_random(unsigned *state)
{
    /* Reproducible pseudo-random numbers independent of rand() implementations. */
    *state ^= *state << 13;
    *state ^= *state >> 17;
    *state ^= *state << 5;
    return *state;
}

static void test_deterministic_stress(void)
{
    ++groups;
    enum { N = 6, REPEATS = 100 };
    double **dense = alloc2d(N, N);
    CHECK(dense != NULL, "stress test matrix allocation");
    if (dense == NULL)
        return;

    unsigned seed = 0x12345678U;
    int dense_good = 1;
    int tri_good = 1;
    for (int sample = 0; sample < REPEATS; ++sample) {
        double true_x[N];
        double rhs[N] = {0};
        double got[N] = {0};
        double a[N] = {0}, b[N] = {0}, c[N] = {0}, d[N] = {0};
        for (int i = 0; i < N; ++i) {
            true_x[i] = (double)((int)(next_random(&seed) % 11U) - 5);
            for (int j = 0; j < N; ++j) {
                int v = (int)(next_random(&seed) % 11U) - 5;
                dense[i][j] = (double)(i == j ? v + 40 : v);
            }
        }
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j)
                rhs[i] += dense[i][j] * true_x[j];

        if (gauss(dense, rhs, got, N) != 0)
            dense_good = 0;
        for (int i = 0; i < N; ++i)
            if (!close_to(got[i], true_x[i], 1e-11))
                dense_good = 0;

        if (gauss_pivot(dense, rhs, got, N) != 0)
            dense_good = 0;
        for (int i = 0; i < N; ++i)
            if (!close_to(got[i], true_x[i], 1e-11))
                dense_good = 0;

        for (int i = 0; i < N; ++i) {
            if (i > 0)
                a[i] = (double)((int)(next_random(&seed) % 5U) - 2);
            if (i + 1 < N)
                c[i] = (double)((int)(next_random(&seed) % 5U) - 2);
            b[i] = 10.0;
        }
        for (int i = 0; i < N; ++i) {
            d[i] = b[i] * true_x[i];
            if (i > 0)
                d[i] += a[i] * true_x[i - 1];
            if (i + 1 < N)
                d[i] += c[i] * true_x[i + 1];
        }
        if (tridiag_checked(a, b, c, d, got, N) != 0)
            tri_good = 0;
        for (int i = 0; i < N; ++i)
            if (!close_to(got[i], true_x[i], 1e-11))
                tri_good = 0;
    }

    CHECK(dense_good, "100 regular systems solve with both Gaussian methods");
    CHECK(tri_good, "100 diagonally dominant tridiagonal systems solve");
    free2d(dense, N, N);
}

int main(void)
{
    test_allocation_and_fill();
    test_vector_norm();
    test_scalar_product();
    test_matrix_product();
    test_general_rectangular_product();
    test_in_place_product();
    test_matrix_edge_cases();
    test_gauss_regular();
    test_gauss_pivot_and_singular();
    test_gauss_later_zero_pivot();
    test_gauss_special_inputs();
    test_tridiagonal_regular();
    test_tridiagonal_small_and_scaled();
    test_tridiagonal_errors();
    test_deterministic_stress();

    printf("Test groups: %u; checks: %u; failures: %u\n",
           groups, checks, failures);
    return failures == 0U ? EXIT_SUCCESS : EXIT_FAILURE;
}
