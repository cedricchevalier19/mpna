/* main.c — harness for MPNA Lab 3.
 *
 * Usage:
 *   ./eigen <matrix> power   [maxit] [tol]
 *   ./eigen <matrix> lanczos <k> [none|full]
 * <matrix> is poisson2d:<m>, poisson3d:<m> or a symmetric Matrix Market file.
 *
 * power   prints one line:  power,iterations,lambda,exact,rel_error,time_s
 *         and, on stderr, the convergence factor lambda_2 / lambda_1.
 * lanczos prints one CSV line per step j = 1..k:
 *         step,ritz_max,ritz_min,err_max,err_min,orth_loss
 *         where orth_loss = max_{i < j} |v_i . v_j| (computed when affordable).
 * For Poisson matrices the exact extreme eigenvalues are known:
 *   2D: 4 - 2 cos(p pi h) - 2 cos(q pi h),  h = 1/(m+1),  1 <= p, q <= m
 *   3D: 6 - 2 cos(p pi h) - 2 cos(q pi h) - 2 cos(r pi h)
 */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "eigen.h"

int not_implemented = 0;

static double now(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

/* Exact eigenvalues of the Poisson matrices (NAN for other matrices). */
typedef struct { double max, second, min; } spectrum_t;

static spectrum_t poisson_spectrum(int dim, int m)
{
    const double c1 = cos(M_PI / (m + 1)), c2 = cos(2.0 * M_PI / (m + 1));
    const double d = 2.0 * dim;
    spectrum_t s;
    s.max = d + 2.0 * dim * c1;                 /* all indices = m      */
    s.second = d + 2.0 * (dim - 1) * c1 + 2.0 * c2; /* one index = m-1  */
    s.min = d - 2.0 * dim * c1;                 /* all indices = 1      */
    return s;
}

int main(int argc, char **argv)
{
    if (argc < 3) {
        fprintf(stderr, "usage: %s <matrix> power [maxit] [tol]\n"
                        "       %s <matrix> lanczos <k> [none|full]\n", argv[0], argv[0]);
        return EXIT_FAILURE;
    }
    const char *name = argv[1], *method = argv[2];

    coo_t C;
    spectrum_t ex = {NAN, NAN, NAN};
    not_implemented = 0;
    if (!strncmp(name, "poisson2d:", 10)) {
        int m = atoi(name + 10);
        C = poisson2d_coo(m);
        ex = poisson_spectrum(2, m);
    } else if (!strncmp(name, "poisson3d:", 10)) {
        int m = atoi(name + 10);
        C = poisson3d_coo(m);
        ex = poisson_spectrum(3, m);
    } else if (mm_read(name, &C) != 0) {
        return EXIT_FAILURE;
    }
    if (not_implemented) {
        fprintf(stderr, "%s: generator not implemented (Lab 2)\n", name);
        return EXIT_FAILURE;
    }
    csr_t A = coo_to_csr(&C);
    coo_free(&C);
    if (not_implemented) {
        fprintf(stderr, "coo_to_csr not implemented (Lab 2)\n");
        return EXIT_FAILURE;
    }
    const int n = A.nrows;
    fprintf(stderr, "%s: n = %d, nnz = %d\n", name, n, A.nnz);

    /* reproducible random starting vector */
    double *v0 = malloc((size_t)n * sizeof(double));
    srand(7);
    for (int i = 0; i < n; i++) v0[i] = 2.0 * rand() / RAND_MAX - 1.0;

    if (!strcmp(method, "power")) {
        int maxit = argc > 3 ? atoi(argv[3]) : 100000;
        double tol = argc > 4 ? atof(argv[4]) : 1e-6;
        double lambda = NAN;
        double t0 = now();
        int it = power_iteration(&A, v0, tol, maxit, &lambda);
        double t = now() - t0;
        if (not_implemented) { fprintf(stderr, "power_iteration not implemented\n"); return EXIT_FAILURE; }
        if (!isnan(ex.max))
            fprintf(stderr, "lambda_2 / lambda_1 = %.8f  (error ~ (lambda_2/lambda_1)^(2k) for the Rayleigh quotient)\n",
                    ex.second / ex.max);
        printf("power,%d,%.12g,%.12g,%.3e,%.3f\n", it, lambda, ex.max,
               fabs(lambda - ex.max) / fabs(ex.max), t);
    } else if (!strcmp(method, "lanczos")) {
        int k = argc > 3 ? atoi(argv[3]) : 100;
        int reorth = argc > 4 && !strcmp(argv[4], "full");
        if (k < 1) { fprintf(stderr, "k must be >= 1\n"); return EXIT_FAILURE; }
        double *V = malloc((size_t)n * (k + 1) * sizeof(double));
        double *alpha = malloc((size_t)k * sizeof(double));
        double *beta = malloc((size_t)k * sizeof(double));
        if (!V || !alpha || !beta) { fprintf(stderr, "out of memory: reduce n or k\n"); return EXIT_FAILURE; }
        double t0 = now();
        int steps = lanczos(&A, v0, k, reorth, V, alpha, beta);
        double t = now() - t0;
        if (not_implemented) { fprintf(stderr, "lanczos not implemented\n"); return EXIT_FAILURE; }
        fprintf(stderr, "lanczos: %d steps, reorth = %s, %.3f s\n", steps, reorth ? "full" : "none", t);

        int check_orth = (double)n * steps * steps <= 2e10;
        double orth = 0.0;
        printf("step,ritz_max,ritz_min,err_max,err_min,orth_loss\n");
        for (int j = 1; j <= steps; j++) {
            if (check_orth) /* new vector v_{j-1} against all previous ones */
                for (int i = 0; i < j - 1; i++) {
                    double d = fabs(dot(n, V + (size_t)i * n, V + (size_t)(j - 1) * n));
                    if (d > orth) orth = d;
                }
            double rmax = tridiag_eig(j, alpha, beta, j - 1);
            double rmin = tridiag_eig(j, alpha, beta, 0);
            printf("%d,%.15g,%.15g,%.3e,%.3e,%.3e\n", j, rmax, rmin,
                   fabs(rmax - ex.max) / fabs(ex.max), fabs(rmin - ex.min) / fabs(ex.min),
                   check_orth ? orth : NAN);
        }
        if (!isnan(ex.max)) {
            double tolerance = 1e-8 * fabs(ex.max);
            int copies = steps - sturm_count(steps, alpha, beta, ex.max - tolerance);
            fprintf(stderr, "copies of lambda_max among the %d Ritz values: %d%s\n", steps, copies,
                    copies > 1 ? "  <-- ghost eigenvalues (loss of orthogonality)" : "");
        }
        free(V); free(alpha); free(beta);
    } else {
        fprintf(stderr, "unknown method '%s'\n", method);
        return EXIT_FAILURE;
    }
    free(v0);
    csr_free(&A);
    return EXIT_SUCCESS;
}
