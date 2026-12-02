#include "linal.h"

#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    long double sum;
    long double correction;
} Accumulator;

static void add(Accumulator *acc, long double value)
{
    long double next = acc->sum + value;
    if (fabsl(acc->sum) >= fabsl(value))
        acc->correction += (acc->sum - next) + value;
    else
        acc->correction += (value - next) + acc->sum;
    acc->sum = next;
}

static long double total(const Accumulator *acc)
{
    return acc->sum + acc->correction;
}

static double checked_double(long double value)
{
    double result = (double)value;
    if (!isfinite(value) || !isfinite(result)
        || (value != 0.0L && result == 0.0)) {
        errno = ERANGE;
        return NAN;
    }
    return result;
}

static int valid_rows(double **a, int rows)
{
    if (a == NULL || rows <= 0)
        return 0;
    for (int i = 0; i < rows; ++i)
        if (a[i] == NULL)
            return 0;
    return 1;
}

double **alloc2d(int n1, int n2)
{
    if (n1 <= 0 || n2 <= 0) {
        errno = EINVAL;
        return NULL;
    }

    size_t rows = (size_t)n1;
    size_t cols = (size_t)n2;
    if (rows > SIZE_MAX / sizeof(double *)
        || cols > SIZE_MAX / sizeof(double)) {
        errno = ERANGE;
        return NULL;
    }

    double **matrix = calloc(rows, sizeof(*matrix));
    if (matrix == NULL) {
        errno = ENOMEM;
        return NULL;
    }

    for (size_t i = 0; i < rows; ++i) {
        matrix[i] = calloc(cols, sizeof(**matrix));
        if (matrix[i] == NULL) {
            for (size_t k = 0; k < i; ++k)
                free(matrix[k]);
            free(matrix);
            errno = ENOMEM;
            return NULL;
        }
    }

    errno = 0;
    return matrix;
}

void free2d(double **a, int n1, int n2)
{
    if (a == NULL)
        return;
    if (n1 <= 0 || n2 <= 0) {
        errno = EINVAL;
        return;
    }

    for (int i = 0; i < n1; ++i)
        free(a[i]);
    free(a);
    errno = 0;
}

/* Scaled sum of squares: avoids squaring a huge or tiny component. */
double vabs(double *a, int n)
{
    if (a == NULL || n <= 0) {
        errno = EINVAL;
        return NAN;
    }

    long double scale = 0.0L;
    long double ssq = 1.0L;
    for (int i = 0; i < n; ++i) {
        if (!isfinite(a[i])) {
            errno = EDOM;
            return NAN;
        }
        long double magnitude = fabsl((long double)a[i]);
        if (magnitude != 0.0L) {
            if (scale < magnitude) {
                long double ratio = scale / magnitude;
                ssq = 1.0L + ssq * ratio * ratio;
                scale = magnitude;
            } else {
                long double ratio = magnitude / scale;
                ssq += ratio * ratio;
            }
        }
    }

    errno = 0;
    return checked_double(scale == 0.0L ? 0.0L : scale * sqrtl(ssq));
}

double scal_prod(double *a, double *b, int n)
{
    if (a == NULL || b == NULL || n <= 0) {
        errno = EINVAL;
        return NAN;
    }

    Accumulator acc = {0.0L, 0.0L};
    for (int i = 0; i < n; ++i) {
        if (!isfinite(a[i]) || !isfinite(b[i])) {
            errno = EDOM;
            return NAN;
        }
        add(&acc, (long double)a[i] * (long double)b[i]);
    }

    errno = 0;
    return checked_double(total(&acc));
}

void fill(double **a, int n1, int n2, double x)
{
    if (n2 <= 0 || !valid_rows(a, n1)) {
        errno = EINVAL;
        return;
    }
    if (!isfinite(x)) {
        errno = EDOM;
        return;
    }

    for (int i = 0; i < n1; ++i)
        for (int j = 0; j < n2; ++j)
            a[i][j] = x;
    errno = 0;
}

void matrix_prod_rect(double **a, double **b, double **c,
                      int rows, int inner, int cols)
{
    if (rows <= 0 || inner <= 0 || cols <= 0
        || !valid_rows(a, rows) || !valid_rows(b, inner)
        || !valid_rows(c, rows)) {
        errno = EINVAL;
        return;
    }

    /* Compute into a temporary result first.  This ensures correct
       results for c == a/b when the shapes permit it, and prevents
       partial writes after a numeric error. */
    double **work = alloc2d(rows, cols);
    if (work == NULL)
        return;

    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < cols; ++j) {
            Accumulator acc = {0.0L, 0.0L};
            for (int k = 0; k < inner; ++k) {
                if (!isfinite(a[i][k]) || !isfinite(b[k][j])) {
                    free2d(work, rows, cols);
                    errno = EDOM;
                    return;
                }
                add(&acc, (long double)a[i][k] * (long double)b[k][j]);
            }
            work[i][j] = checked_double(total(&acc));
            if (!isfinite(work[i][j])) {
                free2d(work, rows, cols);
                errno = ERANGE;
                return;
            }
        }
    }

    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < cols; ++j)
            c[i][j] = work[i][j];
    free2d(work, rows, cols);
    errno = 0;
}

void matrix_prod(double **a, double **b, double **c, int n1, int n2)
{
    matrix_prod_rect(a, b, c, n1, n2, n1);
}

void show2d(double **a, int n1, int n2)
{
    if (n2 <= 0 || !valid_rows(a, n1)) {
        errno = EINVAL;
        return;
    }

    for (int i = 0; i < n1; ++i) {
        for (int j = 0; j < n2; ++j) {
            if (printf("% .9g%s", a[i][j], j + 1 == n2 ? "\n" : " ") < 0) {
                if (errno == 0)
                    errno = EIO;
                return;
            }
        }
    }
    errno = 0;
}

/* Dense Gaussian elimination with an optional partial-pivoting step.
   Work is kept in long double to reduce rounding during elimination.
   The original matrix, RHS and output stay intact on failure. */
static int solve_dense(double **a, const double *rhs, double *sol,
                       int n, int partial_pivoting)
{
    if (n <= 0 || rhs == NULL || sol == NULL || !valid_rows(a, n)) {
        errno = EINVAL;
        return -1;
    }

    size_t dim = (size_t)n;
    if (dim > SIZE_MAX / dim || dim * dim > SIZE_MAX / sizeof(long double)
        || dim > SIZE_MAX / sizeof(long double)
        || dim > SIZE_MAX / sizeof(double)) {
        errno = ERANGE;
        return -1;
    }

    long double *matrix = calloc(dim * dim, sizeof(*matrix));
    long double *right = calloc(dim, sizeof(*right));
    long double *roots = calloc(dim, sizeof(*roots));
    double *candidate = calloc(dim, sizeof(*candidate));
    int error_code = ENOMEM;
    int status = -1;

    if (matrix == NULL || right == NULL || roots == NULL || candidate == NULL)
        goto cleanup;

    for (int i = 0; i < n; ++i) {
        if (!isfinite(rhs[i])) {
            error_code = EDOM;
            goto cleanup;
        }
        right[i] = (long double)rhs[i];
        for (int j = 0; j < n; ++j) {
            if (!isfinite(a[i][j])) {
                error_code = EDOM;
                goto cleanup;
            }
            matrix[(size_t)i * dim + (size_t)j] = (long double)a[i][j];
        }
    }

    for (int k = 0; k < n; ++k) {
        if (partial_pivoting) {
            int best = k;
            for (int i = k + 1; i < n; ++i) {
                if (fabsl(matrix[(size_t)i * dim + (size_t)k])
                    > fabsl(matrix[(size_t)best * dim + (size_t)k]))
                    best = i;
            }
            if (best != k) {
                for (int j = 0; j < n; ++j) {
                    size_t p = (size_t)k * dim + (size_t)j;
                    size_t q = (size_t)best * dim + (size_t)j;
                    long double tmp = matrix[p];
                    matrix[p] = matrix[q];
                    matrix[q] = tmp;
                }
                long double tmp = right[k];
                right[k] = right[best];
                right[best] = tmp;
            }
        }

        long double pivot = matrix[(size_t)k * dim + (size_t)k];
        if (pivot == 0.0L) {
            error_code = EDOM; /* singular or a zero pivot in the basic method */
            goto cleanup;
        }
        for (int i = k + 1; i < n; ++i) {
            long double factor = matrix[(size_t)i * dim + (size_t)k] / pivot;
            if (!isfinite(factor)) {
                error_code = ERANGE;
                goto cleanup;
            }
            matrix[(size_t)i * dim + (size_t)k] = 0.0L;
            for (int j = k + 1; j < n; ++j) {
                size_t p = (size_t)i * dim + (size_t)j;
                matrix[p] -= factor * matrix[(size_t)k * dim + (size_t)j];
                if (!isfinite(matrix[p])) {
                    error_code = ERANGE;
                    goto cleanup;
                }
            }
            right[i] -= factor * right[k];
            if (!isfinite(right[i])) {
                error_code = ERANGE;
                goto cleanup;
            }
        }
    }

    for (int i = n - 1; i >= 0; --i) {
        Accumulator acc = {right[i], 0.0L};
        for (int j = i + 1; j < n; ++j)
            add(&acc, -matrix[(size_t)i * dim + (size_t)j] * roots[j]);

        long double diagonal = matrix[(size_t)i * dim + (size_t)i];
        if (diagonal == 0.0L) {
            error_code = EDOM;
            goto cleanup;
        }
        roots[i] = total(&acc) / diagonal;
        if (!isfinite(roots[i])) {
            error_code = ERANGE;
            goto cleanup;
        }
    }

    for (int i = 0; i < n; ++i) {
        candidate[i] = checked_double(roots[i]);
        if (isnan(candidate[i])) {
            error_code = ERANGE;
            goto cleanup;
        }
    }

    memcpy(sol, candidate, dim * sizeof(*candidate));
    error_code = 0;
    status = 0;

cleanup:
    free(candidate);
    free(roots);
    free(right);
    free(matrix);
    errno = error_code;
    return status;
}

int gauss(double **a, const double *rhs, double *sol, int n)
{
    return solve_dense(a, rhs, sol, n, 0);
}

int gauss_pivot(double **a, const double *rhs, double *sol, int n)
{
    return solve_dense(a, rhs, sol, n, 1);
}

/* Thomas (tridiagonal sweep) algorithm, equations (2.24)-(2.29).
   The diagonal-dominance condition is a sufficient condition for
   stability and is enforced here before starting the sweep. */
int tridiag_checked(const double *a, const double *b, const double *c,
                    const double *d, double *sol, int n)
{
    if (n <= 0 || a == NULL || b == NULL || c == NULL
        || d == NULL || sol == NULL) {
        errno = EINVAL;
        return -1;
    }

    size_t dim = (size_t)n;
    if (dim > SIZE_MAX / sizeof(long double)
        || dim > SIZE_MAX / sizeof(double)) {
        errno = ERANGE;
        return -1;
    }

    for (int i = 0; i < n; ++i) {
        if (!isfinite(a[i]) || !isfinite(b[i]) || !isfinite(c[i])
            || !isfinite(d[i])) {
            errno = EDOM;
            return -1;
        }
    }
    if (a[0] != 0.0 || c[n - 1] != 0.0) {
        errno = EINVAL;
        return -1;
    }
    for (int i = 0; i < n; ++i) {
        if (fabsl((long double)b[i])
            < fabsl((long double)a[i]) + fabsl((long double)c[i])) {
            errno = ERANGE;
            return -1;
        }
    }

    long double *upper = calloc(dim, sizeof(*upper));
    long double *right = calloc(dim, sizeof(*right));
    long double *roots = calloc(dim, sizeof(*roots));
    double *candidate = calloc(dim, sizeof(*candidate));
    int error_code = ENOMEM;
    int status = -1;
    if (upper == NULL || right == NULL || roots == NULL || candidate == NULL)
        goto cleanup;

    if (b[0] == 0.0) {
        error_code = EDOM;
        goto cleanup;
    }
    upper[0] = n == 1 ? 0.0L : (long double)c[0] / (long double)b[0];
    right[0] = (long double)d[0] / (long double)b[0];

    for (int i = 1; i < n; ++i) {
        long double pivot = (long double)b[i] - (long double)a[i] * upper[i - 1];
        if (pivot == 0.0L) {
            error_code = EDOM;
            goto cleanup;
        }
        upper[i] = i == n - 1 ? 0.0L : (long double)c[i] / pivot;
        right[i] = ((long double)d[i] - (long double)a[i] * right[i - 1]) / pivot;
        if (!isfinite(upper[i]) || !isfinite(right[i])) {
            error_code = ERANGE;
            goto cleanup;
        }
    }

    roots[n - 1] = right[n - 1];
    for (int i = n - 2; i >= 0; --i)
        roots[i] = right[i] - upper[i] * roots[i + 1];

    for (int i = 0; i < n; ++i) {
        candidate[i] = checked_double(roots[i]);
        if (isnan(candidate[i])) {
            error_code = ERANGE;
            goto cleanup;
        }
    }

    memcpy(sol, candidate, dim * sizeof(*candidate));
    error_code = 0;
    status = 0;

cleanup:
    free(candidate);
    free(roots);
    free(right);
    free(upper);
    errno = error_code;
    return status;
}

void tridiag(double *a, double *b, double *c,
             double *d, double *sol, int n)
{
    (void)tridiag_checked(a, b, c, d, sol, n);
}
