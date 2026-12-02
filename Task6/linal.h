#ifndef LINAL_H
#define LINAL_H

/* Functions specified in section 2.5 of Marenkov's textbook. */
double **alloc2d(int n1, int n2);
void free2d(double **a, int n1, int n2);
double vabs(double *a, int n);
double scal_prod(double *a, double *b, int n);
void fill(double **a, int n1, int n2, double x);

/* The original API has only two dimensions. Its explicit contract here:
   a[n1][n2] * b[n2][n1] -> c[n1][n1]. */
void matrix_prod(double **a, double **b, double **c, int n1, int n2);
void show2d(double **a, int n1, int n2);

/* Extension for a general rectangular product:
   a[rows][inner] * b[inner][cols] -> c[rows][cols]. */
void matrix_prod_rect(double **a, double **b, double **c,
                      int rows, int inner, int cols);

/* Section 2.6. Solve A*x=rhs, without pivoting and with partial pivoting.
   The inputs are not modified.  Both return 0 on success, -1 on error. */
int gauss(double **a, const double *rhs, double *sol, int n);
int gauss_pivot(double **a, const double *rhs, double *sol, int n);

/* The textbook's required tridiagonal-solver signature.
   a[0]=0, c[n-1]=0; b=main diagonal, d=right-hand side.
   Failure is reported through errno; sol stays unchanged. */
void tridiag(double *a, double *b, double *c,
             double *d, double *sol, int n);

/* Status-returning variant: 0 success, -1 failure.
   For the Thomas algorithm we require weak diagonal dominance. */
int tridiag_checked(const double *a, const double *b, const double *c,
                    const double *d, double *sol, int n);

/* Error convention: scalar functions return NAN; alloc2d returns NULL;
   void routines leave the output unchanged on invalid input whenever
   possible. Consult errno: EINVAL, EDOM, ERANGE, ENOMEM. */

#endif
