#include "roots.h"

#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Equation (2.35): x*exp(x)=1; the fixed-point form x=exp(-x). */
static double f(double x)
{
    return x * exp(x) - 1.0;
}

static void fd(double x, double *value, double *derivative)
{
    double e = exp(x);
    *value = x * e - 1.0;
    *derivative = (x + 1.0) * e;
}

static double g(double x)
{
    return exp(-x);
}

static int parse_accuracy(const char *text, double *xacc)
{
    char *end = NULL;
    errno = 0;
    double value = strtod(text, &end);
    if (errno == ERANGE || end == text || *end != '\0' ||
        !isfinite(value) || value <= 0.0)
        return 0;
    *xacc = value;
    return 1;
}

static void print_result(const char *method, root_result r)
{
    if (r.err == ROOT_OK) {
        printf("%-11s root=%.17g  iterations=%d  evaluations=%d  |f(root)|=%.3e\n",
               method, r.root, r.iterations, r.evaluations, fabs(f(r.root)));
    } else {
        printf("%-11s ERROR %d: %s\n", method, r.err,
               root_status_text(r.err));
    }
}

int main(int argc, char **argv)
{
    double xacc = 1e-10;
    if (argc == 2 && strcmp(argv[1], "--help") == 0) {
        puts("Usage: program.exe [absolute_accuracy]");
        return 0;
    }
    if (argc > 2 || (argc == 2 && !parse_accuracy(argv[1], &xacc))) {
        fputs("Usage: program.exe [positive finite absolute_accuracy]\n", stderr);
        return 2;
    }

    puts("Section 2.8: x*exp(x) = 1 (root = W(1))");
    printf("Absolute accuracy: %.12g\n", xacc);
    root_result bis = rtbis_info(f, 0.0, 1.0, xacc);
    root_result newt = rtnewt_info(fd, 0.0, 1.0, xacc);
    root_result iter = rtiter_info(g, 0.0, xacc);
    print_result("Bisection", bis);
    print_result("Newton", newt);
    print_result("Fixed-point", iter);
    if (bis.err || newt.err || iter.err)
        return 1;
    if (newt.iterations < bis.iterations)
        puts("Comparison: Newton required fewer iterations than bisection.");
    return 0;
}
