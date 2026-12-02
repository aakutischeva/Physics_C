#ifndef ODE_SYSTEM_H
#define ODE_SYSTEM_H

/* One step for y' = A*y, where A is a constant real 2x2 matrix. */

typedef enum {
    ODE_OK = 0,
    ODE_BAD_ARGUMENT,
    ODE_NONFINITE,
    ODE_SINGULAR,
    ODE_RANGE
} ode_status;

extern const double STIFF_A[2][2];

ode_status ode_euler_step(const double a[2][2], const double y[2],
                          double h, double out[2]);

/* BDF1 / implicit Euler: (I - h*A)*y_next = y_current. */
ode_status ode_bdf1_step(const double a[2][2], const double current[2],
                         double h, double out[2]);

/* BDF2: (3*I - 2*h*A)*y_next = 4*y_current - y_previous. */
ode_status ode_bdf2_step(const double a[2][2], const double previous[2],
                         const double current[2], double h, double out[2]);

/* Exact solution for the specific matrix STIFF_A and t >= 0. */
ode_status ode_stiff_exact(double t, const double initial[2], double out[2]);

const char *ode_status_message(ode_status status);

#endif
