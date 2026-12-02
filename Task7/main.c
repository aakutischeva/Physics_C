#include "spline.h"

#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_KNOTS 100000
#define MAX_OUTPUT_POINTS 1000000
#define LINE_LENGTH 512

static int parse_double_token(char **cursor, double *value)
{
    char *start = *cursor;
    char *end;
    double v;
    errno = 0;
    v = strtod(start, &end);
    if (start == end || errno == ERANGE || !isfinite(v))
        return 0;
    *cursor = end;
    *value = v;
    return 1;
}

/* Read a full text line and reject embedded NUL or overlong records.
   1 = line available, 0 = EOF, -1 = malformed record / read error. */
static int read_line(FILE *f, char *line, int capacity)
{
    int length = 0;
    int ch;
    while ((ch = fgetc(f)) != EOF) {
        if (ch == '\0')
            return -1;
        if (ch == '\n') {
            line[length] = '\0';
            return 1;
        }
        if (length >= capacity - 1)
            return -1;
        line[length++] = (char)ch;
    }
    if (ferror(f))
        return -1;
    if (length == 0)
        return 0;
    line[length] = '\0';
    return 1;
}

static int read_points(const char *filename, double **px, double **py, int *pn)
{
    FILE *f = fopen(filename, "r");
    double *x = NULL, *y = NULL;
    int n = 0, cap = 0;
    char line[LINE_LENGTH];
    int line_no = 0;

    if (!f) {
        fprintf(stderr, "Cannot open input file: %s\n", filename);
        return 0;
    }
    for (;;) {
        int line_status = read_line(f, line, (int)sizeof(line));
        char *p = line;
        double xi, yi;
        if (line_status == 0)
            break;
        ++line_no;
        if (line_status < 0) {
            fprintf(stderr, "Malformed or too long input line %d\n", line_no);
            goto failure;
        }
        while (*p == ' ' || *p == '\t' || *p == '\r' || *p == '\n')
            ++p;
        if (*p == '#' || *p == '\0')
            continue;
        if (!parse_double_token(&p, &xi) || !parse_double_token(&p, &yi)) {
            fprintf(stderr, "Invalid numbers at input line %d\n", line_no);
            goto failure;
        }
        while (*p == ' ' || *p == '\t' || *p == '\r' || *p == '\n')
            ++p;
        if (*p != '\0' && *p != '#') {
            fprintf(stderr, "Unexpected third column at input line %d\n", line_no);
            goto failure;
        }
        if (n > 0 && !(xi > x[n - 1])) {
            fprintf(stderr, "x values must be strictly increasing (line %d)\n", line_no);
            goto failure;
        }
        if (n >= MAX_KNOTS) {
            fprintf(stderr, "Too many input points\n");
            goto failure;
        }
        if (n == cap) {
            int newcap = cap == 0 ? 16 : cap * 2;
            double *newx;
            double *newy;
            if (newcap > MAX_KNOTS)
                newcap = MAX_KNOTS;
            newx = realloc(x, (size_t)newcap * sizeof(*x));
            if (!newx) {
                fprintf(stderr, "Memory allocation failure\n");
                goto failure;
            }
            x = newx;
            newy = realloc(y, (size_t)newcap * sizeof(*y));
            if (!newy) {
                fprintf(stderr, "Memory allocation failure\n");
                goto failure;
            }
            y = newy;
            cap = newcap;
        }
        x[n] = xi;
        y[n] = yi;
        ++n;
    }
    if (ferror(f)) {
        fprintf(stderr, "Error reading input file\n");
        goto failure;
    }
    if (fclose(f) != 0) {
        fprintf(stderr, "Error closing input file\n");
        free(x);
        free(y);
        return 0;
    }
    if (n < 2) {
        fprintf(stderr, "At least two input knots are required\n");
        free(x);
        free(y);
        return 0;
    }
    *px = x;
    *py = y;
    *pn = n;
    return 1;

failure:
    fclose(f);
    free(x);
    free(y);
    return 0;
}

static int parse_count(const char *arg, int *count)
{
    long v;
    char *end;
    if (!arg || !*arg)
        return 0;
    errno = 0;
    v = strtol(arg, &end, 10);
    if (errno == ERANGE || *end != '\0' || v < 2 || v > MAX_OUTPUT_POINTS)
        return 0;
    *count = (int)v;
    return 1;
}

int main(int argc, char **argv)
{
    double *x = NULL, *y = NULL, *d2y = NULL;
    double *fine_x = NULL, *fine_y = NULL;
    int n = 0, nout, i;
    SplineStatus st;
    FILE *out;

    if (argc != 4 || !parse_count(argc > 3 ? argv[3] : NULL, &nout)) {
        fprintf(stderr, "Usage: %s input_points.txt output.dat point_count(2..%d)\n",
                argv[0], MAX_OUTPUT_POINTS);
        return EXIT_FAILURE;
    }
    if (strcmp(argv[1], argv[2]) == 0) {
        fprintf(stderr, "Input and output paths must be different\n");
        return EXIT_FAILURE;
    }
    if (!read_points(argv[1], &x, &y, &n))
        return EXIT_FAILURE;
    d2y = malloc((size_t)n * sizeof(*d2y));
    fine_x = malloc((size_t)nout * sizeof(*fine_x));
    fine_y = malloc((size_t)nout * sizeof(*fine_y));
    if (!d2y || !fine_x || !fine_y) {
        fprintf(stderr, "Memory allocation failure\n");
        goto failure;
    }
    st = spline_checked(x, y, n, d2y);
    if (st != SPLINE_OK) {
        fprintf(stderr, "Spline construction error: %s\n", spline_status_message(st));
        goto failure;
    }
    for (i = 0; i < nout; ++i) {
        long double t = (long double)i / (long double)(nout - 1);
        long double raw = (1.0L - t) * (long double)x[0] +
                          t * (long double)x[n - 1];
        double at = i == 0 ? x[0] : (i == nout - 1 ? x[n - 1] : (double)raw);
        if (!isfinite(at) || (i > 0 && !(at > fine_x[i - 1]))) {
            fprintf(stderr, "Requested output grid is too dense for double\n");
            goto failure;
        }
        st = spline_eval(x, y, d2y, n, at, &fine_y[i]);
        if (st != SPLINE_OK) {
            fprintf(stderr, "Spline evaluation error: %s\n", spline_status_message(st));
            goto failure;
        }
        fine_x[i] = at;
    }

    out = fopen(argv[2], "w");
    if (!out) {
        fprintf(stderr, "Cannot open output file: %s\n", argv[2]);
        goto failure;
    }
    for (i = 0; i < nout; ++i) {
        if (fprintf(out, "%.17g %.17g\n", fine_x[i], fine_y[i]) < 0) {
            fprintf(stderr, "Error writing output file\n");
            fclose(out);
            goto failure;
        }
    }
    if (fclose(out) != 0) {
        fprintf(stderr, "Error closing output file\n");
        goto failure;
    }
    printf("Spline: %d input knots, %d output points saved to %s\n",
           n, nout, argv[2]);
    free(fine_y);
    free(fine_x);
    free(d2y);
    free(y);
    free(x);
    return EXIT_SUCCESS;

failure:
    free(fine_y);
    free(fine_x);
    free(d2y);
    free(y);
    free(x);
    return EXIT_FAILURE;
}
