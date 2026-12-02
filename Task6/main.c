#include "linal.h"

#include <errno.h>
#include <stdio.h>
#include <stdlib.h>

static void print_solution(const char *title, const double *x, int n)
{
    printf("%s", title);
    for (int i = 0; i < n; ++i)
        printf(" x%d=%.10g", i, x[i]);
    putchar('\n');
}

int main(void)
{
    /* A*x=b, where the exact solution is (2, 3, -1). */
    double **a = alloc2d(3, 3);
    if (a == NULL) {
        fprintf(stderr, "Allocation failed.\n");
        return EXIT_FAILURE;
    }

    const double matrix[3][3] = {
        {2, 1, -1},
        {-3, -1, 2},
        {-2, 1, 2}
    };
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            a[i][j] = matrix[i][j];

    const double rhs[3] = {8, -11, -3};
    double solution[3] = {0, 0, 0};

    if (gauss(a, rhs, solution, 3) != 0) {
        fprintf(stderr, "Basic Gaussian elimination failed (errno=%d).\n", errno);
        free2d(a, 3, 3);
        return EXIT_FAILURE;
    }
    print_solution("Gaussian elimination:", solution, 3);

    if (gauss_pivot(a, rhs, solution, 3) != 0) {
        fprintf(stderr, "Partial-pivoting elimination failed (errno=%d).\n", errno);
        free2d(a, 3, 3);
        return EXIT_FAILURE;
    }
    print_solution("Gaussian elimination (partial pivoting):", solution, 3);
    free2d(a, 3, 3);

    /* A[0][0]=0: unpivoted elimination fails, pivoting succeeds. */
    double row0[2] = {0, 2};
    double row1[2] = {1, 3};
    double *zero_pivot[2] = {row0, row1};
    const double zero_rhs[2] = {4, 7};
    double zero_solution[2] = {0, 0};
    if (gauss(zero_pivot, zero_rhs, zero_solution, 2) != -1
        || errno != EDOM) {
        fprintf(stderr, "Expected the basic method to reject a zero pivot.\n");
        return EXIT_FAILURE;
    }
    puts("Zero first pivot: basic method rejected (expected).");
    if (gauss_pivot(zero_pivot, zero_rhs, zero_solution, 2) != 0) {
        fprintf(stderr, "Pivoting did not recover the zero-pivot system.\n");
        return EXIT_FAILURE;
    }
    print_solution("Zero first pivot: partial pivoting:", zero_solution, 2);

    /* Tridiagonal A: main diagonal 4, adjacent diagonals -1.
       The exact solution is (1, 2, 3, 4). */
    double lower[4] = {0, -1, -1, -1};
    double diag[4]  = {4, 4, 4, 4};
    double upper[4] = {-1, -1, -1, 0};
    double d[4] = {2, 4, 6, 13};
    double sweep_solution[4] = {0, 0, 0, 0};
    tridiag(lower, diag, upper, d, sweep_solution, 4);
    if (errno != 0) {
        fprintf(stderr, "Tridiagonal sweep failed (errno=%d).\n", errno);
        return EXIT_FAILURE;
    }
    print_solution("Tridiagonal sweep:", sweep_solution, 4);
    return EXIT_SUCCESS;
}
