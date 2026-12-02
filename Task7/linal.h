#ifndef LINAL_H
#define LINAL_H

/*
 * A self-contained, checked implementation of the tridiagonal solver
 * from section 2.6. Arrays a,b,c,d have n elements; a[0],c[n-1] unused.
 */
typedef enum {
    LINAL_OK = 0,
    LINAL_INVALID_ARGUMENT = 1,
    LINAL_OUT_OF_MEMORY = 2,
    LINAL_SINGULAR = 3,
    LINAL_NUMERIC_ERROR = 4
} LinalStatus;

LinalStatus tridiag_checked(const double *a, const double *b,
                            const double *c, const double *d,
                            double *sol, int n);

/* The signature shown in section 2.6; on failure fills sol with NAN. */
void tridiag(double *a, double *b, double *c,
             double *d, double *sol, int n);

const char *linal_status_message(LinalStatus status);

#endif
