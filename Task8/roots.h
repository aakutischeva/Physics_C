#ifndef ROOTS_H
#define ROOTS_H

/* Section 2.8: scalar nonlinear equations, ISO C11. */
#define ROOTS_MAXIT 4096

typedef double (*root_func)(double);
typedef void (*root_funcd)(double, double *, double *);

enum root_status {
    ROOT_OK = 0,
    ROOT_MAX_ITER = 1,
    ROOT_BAD_ARGUMENT = 2,
    ROOT_NOT_BRACKETED = 3,
    ROOT_NONFINITE = 4,
    ROOT_ZERO_DERIVATIVE = 5,
    ROOT_OUT_OF_RANGE = 6,
    ROOT_STAGNATION = 7
};

typedef struct root_result {
    double root;
    int err;
    int iterations;
    int evaluations;
} root_result;

/* Signatures required in the manual (xacc is absolute accuracy). */
double rtbis(root_func func, double x1, double x2, double xacc, int *err);
double rtnewt(root_funcd funcd, double x1, double x2, double xacc, int *err);
double rtiter(root_func func, double x1, double xacc, int *err);

/* Extensions for comparing actual iteration/evaluation counts. */
root_result rtbis_info(root_func func, double x1, double x2, double xacc);
root_result rtnewt_info(root_funcd funcd, double x1, double x2, double xacc);
root_result rtiter_info(root_func func, double x1, double xacc);
const char *root_status_text(int err);

#endif
