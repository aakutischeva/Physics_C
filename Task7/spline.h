#ifndef SPLINE_H
#define SPLINE_H

/* All input x values must be finite and strictly increasing. */
typedef enum {
    SPLINE_OK = 0,
    SPLINE_INVALID_ARGUMENT = 1,
    SPLINE_OUT_OF_MEMORY = 2,
    SPLINE_NUMERIC_ERROR = 3,
    SPLINE_OUT_OF_RANGE = 4
} SplineStatus;

/* Natural cubic spline: d2y[0] = d2y[size-1] = 0. */
SplineStatus spline_checked(const double *x, const double *y,
                            int size, double *d2y);

/* Exact signature requested in section 2.7; writes NANs on failure. */
void spline(double *x, double *y, int size, double *d2y);

/* Evaluate the spline on [x[0], x[size-1]], without extrapolation. */
SplineStatus spline_eval(const double *x, const double *y,
                         const double *d2y, int size,
                         double at, double *value);

const char *spline_status_message(SplineStatus status);

#endif
