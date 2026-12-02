#ifndef TASK9_NEWTON_H
#define TASK9_NEWTON_H

#include "linal.h"

/* Return nonzero on success, zero on an evaluation failure.
   Jacobian is row-major: jac[i*n + k] = dF_i/dx_k. */
typedef int (*system_func)(const double *x, double *f, int n, void *ctx);
typedef int (*jac_func)(const double *x, double *jac, int n, void *ctx);

typedef struct {
    int iterations;       /* Accepted Newton steps */
    int function_calls;   /* Calls of system_func */
    int jacobian_calls;   /* Analytic callback or finite-difference builds */
    int linear_solves;    /* Gaussian eliminations */
    int backtracks;       /* Rejected trial steps during line search */
    double residual_inf;  /* max |F_i(x)| at last accepted point */
} newton_stats;

/* Formula (2.42): forward differences. Does not alter jac on error.
   Values at x are computed once; total calls = n + 1 on success. */
num_status jacob(system_func f, void *ctx, const double *x,
                 int n, double *jac, int *function_calls);

/* If analytic_jac == NULL, jacob is used at every iteration.
   tolerance is an absolute infinity-norm tolerance on F(x).
   max_iterations >= 1. Damped line search protects against diverging
   full Newton steps, without changing formula J*delta=-F.
   answer is untouched on non-success. */
num_status newt(system_func f, jac_func analytic_jac, void *ctx,
                const double *initial, int n, double tolerance,
                int max_iterations, double *answer, newton_stats *stats);

#endif
