#ifndef TASK9_LINAL_H
#define TASK9_LINAL_H

/* Shared status codes for the linear and nonlinear solvers. */
typedef enum {
    NUM_OK = 0,
    NUM_INVALID_ARGUMENT,
    NUM_NONFINITE,
    NUM_SINGULAR,
    NUM_NO_CONVERGENCE,
    NUM_ALLOCATION_FAILED,
    NUM_OUT_OF_RANGE,
    NUM_STAGNATION
} num_status;

/* A and b are unchanged; x is changed only on success.
   A is a contiguous n*n row-major array. Uses partial pivoting. */
num_status gauss_pivot(const double *a, const double *b, int n, double *x);
const char *num_status_message(num_status status);

/* Limit guards dense O(n^2) allocations and pathological user input. */
#define TASK9_MAX_N 128

#endif
