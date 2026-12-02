#include "system5.h"
#include <math.h>

int system5(const double *x, double *f, int n, void *ctx)
{
    (void)ctx;
    if (!x || !f || n != 5) return 0;
    double sum = 0.0;
    double product = 1.0;
    for (int k = 0; k < 5; ++k) {
        if (!isfinite(x[k])) return 0;
        sum += x[k];
        product *= x[k];
    }
    for (int i = 0; i < 4; ++i)
        f[i] = sum + x[i] - 6.0;
    f[4] = product - 1.0;
    for (int i = 0; i < 5; ++i)
        if (!isfinite(f[i])) return 0;
    return 1;
}

int system5_analytic_jac(const double *x, double *jac, int n, void *ctx)
{
    (void)ctx;
    if (!x || !jac || n != 5) return 0;
    for (int k = 0; k < 5; ++k)
        if (!isfinite(x[k])) return 0;
    for (int i = 0; i < 4; ++i)
        for (int k = 0; k < 5; ++k)
            jac[i * 5 + k] = 1.0 + (i == k ? 1.0 : 0.0);
    /* Avoid division by x[k], which would fail for x[k] = 0. */
    for (int k = 0; k < 5; ++k) {
        double derivative = 1.0;
        for (int j = 0; j < 5; ++j)
            if (j != k) derivative *= x[j];
        if (!isfinite(derivative)) return 0;
        jac[4 * 5 + k] = derivative;
    }
    return 1;
}
