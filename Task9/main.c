#include "newton.h"
#include "system5.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int print_solution(const char *label, const double *start,
                           jac_func jac)
{
    double result[5] = {NAN, NAN, NAN, NAN, NAN};
    newton_stats stats;
    num_status rc = newt(system5, jac, NULL, start, 5, 1e-11,
                         60, result, &stats);
    printf("%-25s : %s\n", label, num_status_message(rc));
    if (rc != NUM_OK) return 0;
    printf("  x = (%.15g, %.15g, %.15g, %.15g, %.15g)\n",
           result[0], result[1], result[2], result[3], result[4]);
    printf("  iterations=%d, F_calls=%d, J_calls=%d, linear_solves=%d, backtracks=%d, |F|_inf=%.3g\n",
           stats.iterations, stats.function_calls, stats.jacobian_calls,
           stats.linear_solves, stats.backtracks, stats.residual_inf);
    return 1;
}

int main(int argc, char **argv)
{
    double start_a[5] = {1.1, 1.1, 1.1, 1.1, 0.5};
    double start_b[5] = {0.88, 0.88, 0.88, 0.88, 1.6};

    if (argc > 2 || (argc == 2 && strcmp(argv[1], "--help") != 0)) {
        fprintf(stderr, "Usage: %s [--help]\n", argv[0]);
        return EXIT_FAILURE;
    }
    if (argc == 2) {
        puts("Compare analytical and numerical Jacobians for the textbook's 5x5 system.");
        return EXIT_SUCCESS;
    }
    puts("Section 2.9: multidimensional Newton method");
    puts("Textbook system: 4 linear equations + x1*x2*x3*x4*x5 = 1");
    puts("Case A (root near 1):");
    int ok = 1;
    if (!print_solution("analytic Jacobian", start_a, system5_analytic_jac)) ok = 0;
    if (!print_solution("numerical Jacobian", start_a, NULL)) ok = 0;
    puts("Case B (other positive root):");
    if (!print_solution("analytic Jacobian", start_b, system5_analytic_jac)) ok = 0;
    if (!print_solution("numerical Jacobian", start_b, NULL)) ok = 0;
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
