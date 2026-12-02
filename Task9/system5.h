#ifndef TASK9_SYSTEM5_H
#define TASK9_SYSTEM5_H

#include "newton.h"

/* The five-equation example from section 2.9 of Marenkov (2025). */
int system5(const double *x, double *f, int n, void *ctx);
int system5_analytic_jac(const double *x, double *jac, int n, void *ctx);

#endif
