#include "ode_system.h"

#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define DEFAULT_STEPS 50U
#define MAX_STEPS 200000U

static int parse_steps(const char *text, unsigned int *out)
{
    unsigned long n;
    char *end;
    const char *p;

    if (text == NULL || *text == '\0')
        return 0;
    for (p = text; *p != '\0'; ++p) {
        if (*p < '0' || *p > '9')
            return 0;
    }
    errno = 0;
    n = strtoul(text, &end, 10);
    if (errno == ERANGE || *end != '\0' || n == 0UL || n > MAX_STEPS)
        return 0;
    *out = (unsigned int)n;
    return 1;
}

static int parse_number(const char *text, double *out)
{
    char *end;
    double value;

    if (text == NULL || *text == '\0')
        return 0;
    errno = 0;
    value = strtod(text, &end);
    if (text == end || *end != '\0' || errno == ERANGE || !isfinite(value))
        return 0;
    *out = value;
    return 1;
}

static double max_error(const double got[2], const double exact[2])
{
    return fmax(fabs(got[0] - exact[0]), fabs(got[1] - exact[1]));
}

static int write_row(FILE *file, double t, const double euler[2],
                     int euler_ok, const double bdf1[2],
                     const double bdf2[2], const double exact[2])
{
    double ey0 = euler_ok ? euler[0] : NAN;
    double ey1 = euler_ok ? euler[1] : NAN;
    return fprintf(file,
        "%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
        t, ey0, bdf1[0], bdf2[0], exact[0], ey1, bdf1[1],
        bdf2[1], exact[1]) >= 0;
}

static void usage(const char *name)
{
    printf("Usage: %s [steps [step [delta [output_file]]]]\n", name);
    puts("Defaults: steps=50, step=0.004, delta=0, output_file=output.dat");
    puts("Initial state: (1+delta, 4). For a visible fast mode, use delta=1e-12.");
    puts("Columns: t Euler_y1 BDF1_y1 BDF2_y1 Exact_y1 Euler_y2 BDF1_y2 BDF2_y2 Exact_y2");
}

int main(int argc, char **argv)
{
    unsigned int steps = DEFAULT_STEPS, k;
    double h = 0.004, delta = 0.0, final_time;
    double initial[2], euler[2], bdf1[2], bdf2[2], older[2], exact[2];
    double scratch[2];
    int euler_ok = 1, euler_failed_step = -1;
    ode_status status;
    FILE *file;
    const char *path = "output.dat";

    if (argc == 2 && strcmp(argv[1], "--help") == 0) {
        usage(argv[0]);
        return EXIT_SUCCESS;
    }
    if (argc > 5 || (argc > 1 && !parse_steps(argv[1], &steps))
        || (argc > 2 && (!parse_number(argv[2], &h) || h <= 0.0))
        || (argc > 3 && !parse_number(argv[3], &delta))) {
        fprintf(stderr, "Invalid command-line arguments.\n");
        usage(argv[0]);
        return EXIT_FAILURE;
    }
    if (argc > 4) {
        path = argv[4];
        if (*path == '\0') {
            fprintf(stderr, "Output path cannot be empty.\n");
            return EXIT_FAILURE;
        }
    }
    final_time = (double)steps * h;
    if (!isfinite(final_time) || final_time <= 0.0 || !isfinite(1.0 + delta)) {
        fprintf(stderr, "Invalid time interval or initial condition.\n");
        return EXIT_FAILURE;
    }
    initial[0] = 1.0 + delta;
    initial[1] = 4.0;
    euler[0] = bdf1[0] = bdf2[0] = older[0] = initial[0];
    euler[1] = bdf1[1] = bdf2[1] = older[1] = initial[1];

    file = fopen(path, "w");
    if (file == NULL) {
        perror("Cannot open output file");
        return EXIT_FAILURE;
    }
    if (fprintf(file, "# t Euler_y1 BDF1_y1 BDF2_y1 Exact_y1 Euler_y2 BDF1_y2 BDF2_y2 Exact_y2\n") < 0
        || !write_row(file, 0.0, euler, euler_ok, bdf1, bdf2, initial)) {
        fprintf(stderr, "Error writing output file.\n");
        fclose(file);
        return EXIT_FAILURE;
    }

    for (k = 1; k <= steps; ++k) {
        double t = (double)k * h;
        if (euler_ok) {
            status = ode_euler_step(STIFF_A, euler, h, scratch);
            if (status == ODE_OK) {
                euler[0] = scratch[0];
                euler[1] = scratch[1];
            } else {
                euler_ok = 0;
                euler_failed_step = (int)k;
            }
        }
        status = ode_bdf1_step(STIFF_A, bdf1, h, scratch);
        if (status != ODE_OK) {
            fprintf(stderr, "BDF1 failed at step %u: %s\n", k, ode_status_message(status));
            fclose(file);
            return EXIT_FAILURE;
        }
        bdf1[0] = scratch[0];
        bdf1[1] = scratch[1];

        if (k == 1) {
            /* One implicit Euler step supplies the BDF2 starting value. */
            bdf2[0] = bdf1[0];
            bdf2[1] = bdf1[1];
        } else {
            status = ode_bdf2_step(STIFF_A, older, bdf2, h, scratch);
            if (status != ODE_OK) {
                fprintf(stderr, "BDF2 failed at step %u: %s\n", k, ode_status_message(status));
                fclose(file);
                return EXIT_FAILURE;
            }
            older[0] = bdf2[0];
            older[1] = bdf2[1];
            bdf2[0] = scratch[0];
            bdf2[1] = scratch[1];
        }
        if (k == 1) {
            /* For the next BDF2 step, y_(k-1) must still be y_0. */
            older[0] = initial[0];
            older[1] = initial[1];
        }
        status = ode_stiff_exact(t, initial, exact);
        if (status != ODE_OK) {
            fprintf(stderr, "Exact solution failed at step %u.\n", k);
            fclose(file);
            return EXIT_FAILURE;
        }
        if (!write_row(file, t, euler, euler_ok, bdf1, bdf2, exact)) {
            fprintf(stderr, "Error writing output at step %u.\n", k);
            fclose(file);
            return EXIT_FAILURE;
        }
    }
    if (fclose(file) != 0) {
        perror("Error closing output file");
        return EXIT_FAILURE;
    }

    printf("Time: %.12g; steps: %u; h: %.12g; delta: %.12g\n",
           final_time, steps, h, delta);
    printf("Exact: (%.12g, %.12g)\n", exact[0], exact[1]);
    if (euler_ok) {
        printf("Euler: (%.12g, %.12g); max_abs_error=%.6e\n",
               euler[0], euler[1], max_error(euler, exact));
    } else {
        printf("Euler: overflow/non-finite result at step %d\n", euler_failed_step);
    }
    printf("BDF1: (%.12g, %.12g); max_abs_error=%.6e\n",
           bdf1[0], bdf1[1], max_error(bdf1, exact));
    printf("BDF2: (%.12g, %.12g); max_abs_error=%.6e\n",
           bdf2[0], bdf2[1], max_error(bdf2, exact));
    printf("Saved %u steps to %s\n", steps, path);
    return EXIT_SUCCESS;
}
