#include "ode.h"

#include <errno.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_STEPS 1000000UL

/* Parameters of f(x,y)=a*y+b; textbook initial value y(0)=0. */
static double coefficient_a = -2.0;
static double coefficient_b = 1.0;

static double linear_rhs(double x, double y)
{
    (void)x;
    return coefficient_a * y + coefficient_b;
}

static int parse_double(const char *text, double *value)
{
    char *end;
    double v;
    if (text == NULL || *text == '\0' || value == NULL)
        return 0;
    errno = 0;
    v = strtod(text, &end);
    if (errno == ERANGE || *end != '\0' || end == text || !isfinite(v))
        return 0;
    *value = v;
    return 1;
}

static int parse_steps(const char *text, unsigned long *value)
{
    char *end;
    unsigned long n;
    if (text == NULL || *text == '\0' || (*text < '0' || *text > '9'))
        return 0;
    errno = 0;
    n = strtoul(text, &end, 10);
    if (errno == ERANGE || *end != '\0' || end == text || n == 0 ||
        n > MAX_STEPS)
        return 0;
    *value = n;
    return 1;
}

static int exact_solution(double x, double *result)
{
    /* y(0)=0; for a!=0: y(x)=b*expm1(a*x)/a, avoiding cancellation. */
    long double t = (long double)coefficient_a * (long double)x;
    long double v;
    if (coefficient_a == 0.0) {
        v = (long double)coefficient_b * (long double)x;
    } else {
        v = ((long double)coefficient_b / (long double)coefficient_a)
            * expm1l(t);
    }
    if (!isfinite(v) || fabsl(v) > (long double)DBL_MAX)
        return 0;
    *result = (double)v;
    return isfinite(*result);
}

static void usage(const char *name)
{
    fprintf(stderr,
        "Usage: %s [a b x_end steps [output_file]]\n"
        "  Solves y'=a*y+b, y(0)=0, on [0,x_end].\n"
        "  Default: a=-2 b=1 x_end=2 steps=40 output_file=output.dat\n"
        "  steps must be an integer from 1 to %lu.\n", name, MAX_STEPS);
}

int main(int argc, char **argv)
{
    double x_end = 2.0;
    unsigned long steps = 40;
    const char *path = "output.dat";
    double h, ye = 0.0, ym = 0.0, exact = 0.0;
    unsigned long i;
    FILE *out;

    if (argc == 2 && strcmp(argv[1], "--help") == 0) {
        usage(argv[0]);
        return EXIT_SUCCESS;
    }
    if (argc != 1 && argc != 5 && argc != 6) {
        usage(argv[0]);
        return EXIT_FAILURE;
    }
    if (argc >= 5) {
        if (!parse_double(argv[1], &coefficient_a) ||
            !parse_double(argv[2], &coefficient_b) ||
            !parse_double(argv[3], &x_end) ||
            !parse_steps(argv[4], &steps) || x_end <= 0.0) {
            fputs("Invalid coefficients, final time, or steps.\n", stderr);
            return EXIT_FAILURE;
        }
        if (argc == 6) {
            if (argv[5][0] == '\0') {
                fputs("Output file name cannot be empty.\n", stderr);
                return EXIT_FAILURE;
            }
            path = argv[5];
        }
    }
    h = x_end / (double)steps;
    if (!(h > 0.0) || !isfinite(h)) {
        fputs("Step size is not representable.\n", stderr);
        return EXIT_FAILURE;
    }

    out = fopen(path, "w");
    if (out == NULL) {
        perror("Cannot open output file");
        return EXIT_FAILURE;
    }
    /* Columns 1..3 exactly match the plotting example in the textbook.
       Column 4 is an optional analytical reference for comparison. */
    for (i = 0; i <= steps; ++i) {
        double x = i == steps ? x_end : (double)((long double)i * h);
        double next_ye, next_ym;
        ode_status se, sm;
        if (!exact_solution(x, &exact)) {
            fprintf(stderr, "Analytic solution not representable at point %lu.\n", i);
            goto failure;
        }
        if (fprintf(out, "%.17g %.17g %.17g %.17g\n", x, ye, ym, exact) < 0) {
            perror("Error writing output");
            goto failure;
        }
        if (i == steps)
            break;
        if ((double)((long double)(i + 1UL) * h) <= x && i + 1UL < steps) {
            fputs("Grid points are indistinguishable in double precision.\n", stderr);
            goto failure;
        }
        se = euler_checked(linear_rhs, ye, x, h, &next_ye);
        sm = midpoint_checked(linear_rhs, ym, x, h, &next_ym);
        if (se != ODE_OK || sm != ODE_OK) {
            fprintf(stderr, "ODE step %lu failed: Euler: %s; midpoint: %s.\n",
                    i, ode_status_message(se), ode_status_message(sm));
            goto failure;
        }
        ye = next_ye;
        ym = next_ym;
    }
    if (fclose(out) != 0) {
        perror("Error closing output file");
        remove(path);
        return EXIT_FAILURE;
    }
    printf("Wrote %lu rows to %s (x, Euler, midpoint, exact).\n", steps + 1UL, path);
    printf("a=%.17g b=%.17g x_end=%.17g h=%.17g\n",
           coefficient_a, coefficient_b, x_end, h);
    printf("At x_end: exact=%.17g Euler=%.17g midpoint=%.17g\n", exact, ye, ym);
    printf("Absolute errors: Euler=%.8g midpoint=%.8g\n",
           fabs(ye-exact), fabs(ym-exact));
    return EXIT_SUCCESS;

failure:
    if (fclose(out) != 0)
        perror("Error closing incomplete output file");
    remove(path);
    return EXIT_FAILURE;
}
