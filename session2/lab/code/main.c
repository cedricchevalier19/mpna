/* main.c — harness for MPNA Lab 2.
 *
 * Usage:
 *   ./spmv poisson2d:<m>  [repetitions]   5-point Laplacian, n = m^2
 *   ./spmv poisson3d:<m>  [repetitions]   7-point Laplacian, n = m^3
 *   ./spmv <file.mtx>     [repetitions]   Matrix Market file
 *   ./spmv stream [n]                     memory bandwidth (triad)
 *
 * Output: one CSV line per SpMV variant:
 *   matrix,variant,nrows,nnz,time_s,gflops,gbytes_s,rel_error
 * gbytes_s uses the MINIMUM traffic of CSR SpMV:
 *   12 nnz + 4 (nrows + 1) + 8 ncols + 8 nrows bytes.
 */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "sparse.h"

int not_implemented = 0;

static double now(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

static double rel_error(int n, const double *y, const double *yref)
{
    double num = 0.0, den = 0.0;
    for (int i = 0; i < n; i++) {
        double d = y[i] - yref[i];
        num += d * d;
        den += yref[i] * yref[i];
    }
    return den > 0.0 ? sqrt(num / den) : sqrt(num);
}

typedef void (*spmv_fn)(const void *A, const double *x, double *y);

/* Time `fn` (best of reps) and print a CSV line. */
static void bench(const char *matrix, const char *variant, spmv_fn fn, const void *A,
                  int nrows, int ncols, int nnz, const double *x, const double *yref, int reps)
{
    double *y = malloc((size_t)nrows * sizeof(double));
    double best = INFINITY;
    for (int r = 0; r < reps; r++) {
        for (int i = 0; i < nrows; i++) y[i] = NAN; /* catch rows never written */
        not_implemented = 0;
        double t0 = now();
        fn(A, x, y);
        double t = now() - t0;
        if (not_implemented) {
            fprintf(stderr, "%s: not implemented yet, skipped\n", variant);
            free(y);
            return;
        }
        if (t < best) best = t;
    }
    double err = rel_error(nrows, y, yref);
    double bytes = 12.0 * nnz + 4.0 * (nrows + 1) + 8.0 * ncols + 8.0 * nrows;
    printf("%s,%s,%d,%d,%.3e,%.3f,%.3f,%.2e%s\n", matrix, variant, nrows, nnz, best,
           2.0 * nnz / best * 1e-9, bytes / best * 1e-9, err,
           !(err <= 1e-12) ? "  <-- WRONG RESULT?" : "");
    free(y);
}

static void csr_seq(const void *A, const double *x, double *y) { spmv_csr(A, x, y); }
static void csr_omp(const void *A, const double *x, double *y) { spmv_csr_omp(A, x, y); }
static void ell_seq(const void *A, const double *x, double *y) { spmv_ell(A, x, y); }

int main(int argc, char **argv)
{
    if (argc < 2) {
        fprintf(stderr, "usage: %s poisson2d:<m> | poisson3d:<m> | <file.mtx> [reps]\n"
                        "       %s stream [n]\n", argv[0], argv[0]);
        return EXIT_FAILURE;
    }
    if (!strcmp(argv[1], "stream")) {
        long n = argc > 2 ? atol(argv[2]) : 40000000L; /* 3 x 320 MB: well beyond caches */
        printf("stream_triad_gbs,%.2f\n", stream_triad_gbs(n, 10));
        return EXIT_SUCCESS;
    }
    const char *name = argv[1];
    int reps = argc > 2 ? atoi(argv[2]) : 20;

    coo_t A;
    not_implemented = 0;
    if (!strncmp(name, "poisson2d:", 10)) A = poisson2d_coo(atoi(name + 10));
    else if (!strncmp(name, "poisson3d:", 10)) A = poisson3d_coo(atoi(name + 10));
    else if (mm_read(name, &A) != 0) return EXIT_FAILURE;
    if (not_implemented) {
        fprintf(stderr, "%s: generator not implemented yet\n", name);
        return EXIT_FAILURE;
    }
    fprintf(stderr, "%s: %d x %d, nnz = %d (COO)\n", name, A.nrows, A.ncols, A.nnz);

    double *x = malloc((size_t)A.ncols * sizeof(double));
    double *yref = malloc((size_t)A.nrows * sizeof(double));
    srand(1);
    for (int j = 0; j < A.ncols; j++) x[j] = 2.0 * rand() / RAND_MAX - 1.0;
    spmv_coo(&A, x, yref);

    not_implemented = 0;
    csr_t B = coo_to_csr(&A);
    if (not_implemented) {
        fprintf(stderr, "coo_to_csr: not implemented yet\n");
        return EXIT_FAILURE;
    }
    if (B.row_ptr[B.nrows] != B.nnz)
        fprintf(stderr, "coo_to_csr: row_ptr[nrows] = %d but nnz = %d\n", B.row_ptr[B.nrows], B.nnz);
    fprintf(stderr, "CSR: nnz = %d after summing duplicates\n", B.nnz);

    bench(name, "csr", csr_seq, &B, B.nrows, B.ncols, B.nnz, x, yref, reps);
    bench(name, "csr_omp", csr_omp, &B, B.nrows, B.ncols, B.nnz, x, yref, reps);

    not_implemented = 0;
    ell_t E = csr_to_ell(&B);
    if (!not_implemented) {
        fprintf(stderr, "ELL: width = %d, padding overhead = %.1f %%\n", E.width,
                100.0 * ((double)E.width * E.nrows - B.nnz) / B.nnz);
        bench(name, "ell", ell_seq, &E, B.nrows, B.ncols, B.nnz, x, yref, reps);
        ell_free(&E);
    } else {
        fprintf(stderr, "ell: not implemented yet, skipped\n");
    }

    csr_free(&B);
    coo_free(&A);
    free(x);
    free(yref);
    return EXIT_SUCCESS;
}
