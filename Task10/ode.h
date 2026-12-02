#ifndef TASK10_ODE_H
#define TASK10_ODE_H

/* One step of an initial-value problem y'=f(x,y), C11. */
typedef double (*func1d)(double x, double y);

typedef enum {
    ODE_OK = 0,
    ODE_INVALID_ARGUMENT,
    ODE_NONFINITE_FUNCTION,
    ODE_RESULT_OUT_OF_RANGE
} ode_status;

/* The functions requested by the textbook. Return NAN and set errno on failure. */
double euler(func1d f, double y, double x, double dx);
double midpoint(func1d f, double y, double x, double dx);

/* Safe variants: return status; *next_y stays unchanged on any error. */
ode_status euler_checked(func1d f, double y, double x, double dx,
                         double *next_y);
ode_status midpoint_checked(func1d f, double y, double x, double dx,
                            double *next_y);
const char *ode_status_message(ode_status status);

#endif
