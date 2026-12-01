/* sparse_util.c — given code for MPNA Lab 2. Do not modify. */
#define _POSIX_C_SOURCE 200809L
#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "sparse.h"

static void *xmalloc(size_t bytes)
{
    void *p = NULL;
    if (bytes == 0) bytes = 1;
    if (posix_memalign(&p, 64, bytes) != 0) {
        fprintf(stderr, "out of memory (%zu bytes)\n", bytes);
        exit(EXIT_FAILURE);
    }
    return p;
}

coo_t coo_alloc(int nrows, int ncols, int nnz)
{
    coo_t A = {nrows, ncols, nnz, NULL, NULL, NULL};
    A.row = xmalloc((size_t)nnz * sizeof(int));
    A.col = xmalloc((size_t)nnz * sizeof(int));
    A.val = xmalloc((size_t)nnz * sizeof(double));
    return A;
}

void coo_free(coo_t *A)
{
    free(A->row); free(A->col); free(A->val);
    A->row = A->col = NULL; A->val = NULL;
}

csr_t csr_alloc(int nrows, int ncols, int nnz)
{
    csr_t A = {nrows, ncols, nnz, NULL, NULL, NULL};
    A.row_ptr = xmalloc((size_t)(nrows + 1) * sizeof(int));
    A.col_idx = xmalloc((size_t)nnz * sizeof(int));
    A.val = xmalloc((size_t)nnz * sizeof(double));
    return A;
}

void csr_free(csr_t *A)
{
    free(A->row_ptr); free(A->col_idx); free(A->val);
    A->row_ptr = A->col_idx = NULL; A->val = NULL;
}

void ell_free(ell_t *A)
{
    free(A->col_idx); free(A->val);
    A->col_idx = NULL; A->val = NULL;
}

void spmv_coo(const coo_t *A, const double *x, double *y)
{
    for (int i = 0; i < A->nrows; i++) y[i] = 0.0;
    for (int k = 0; k < A->nnz; k++) y[A->row[k]] += A->val[k] * x[A->col[k]];
}

static void lowercase(char *s) { for (; *s; s++) *s = (char)tolower((unsigned char)*s); }

int mm_read(const char *path, coo_t *A)
{
    FILE *f = fopen(path, "r");
    if (!f) { perror(path); return -1; }
    char line[1024], object[64], format[64], field[64], symmetry[64];
    if (!fgets(line, sizeof line, f) ||
        sscanf(line, "%%%%MatrixMarket %63s %63s %63s %63s", object, format, field, symmetry) != 4) {
        fprintf(stderr, "%s: not a Matrix Market file\n", path);
        fclose(f);
        return -1;
    }
    lowercase(object); lowercase(format); lowercase(field); lowercase(symmetry);
    int pattern = !strcmp(field, "pattern");
    int symmetric = !strcmp(symmetry, "symmetric");
    if (strcmp(object, "matrix") || strcmp(format, "coordinate") || !strcmp(field, "complex") ||
        !(symmetric || !strcmp(symmetry, "general"))) {
        fprintf(stderr, "%s: only real/integer/pattern coordinate general/symmetric is supported\n", path);
        fclose(f);
        return -1;
    }
    do { /* skip comments */
        if (!fgets(line, sizeof line, f)) { fclose(f); return -1; }
    } while (line[0] == '%');
    int m, n, nz;
    if (sscanf(line, "%d %d %d", &m, &n, &nz) != 3) { fclose(f); return -1; }

    *A = coo_alloc(m, n, symmetric ? 2 * nz : nz);
    int k = 0;
    for (int e = 0; e < nz; e++) {
        int i, j;
        double v = 1.0;
        if (fscanf(f, "%d %d", &i, &j) != 2 || (!pattern && fscanf(f, "%lf", &v) != 1)) {
            fprintf(stderr, "%s: truncated file\n", path);
            coo_free(A);
            fclose(f);
            return -1;
        }
        A->row[k] = i - 1; A->col[k] = j - 1; A->val[k] = v; k++;
        if (symmetric && i != j) { A->row[k] = j - 1; A->col[k] = i - 1; A->val[k] = v; k++; }
    }
    A->nnz = k;
    fclose(f);
    return 0;
}

static double now(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

double stream_triad_gbs(long n, int reps)
{
    double *a = xmalloc((size_t)n * sizeof(double));
    double *b = xmalloc((size_t)n * sizeof(double));
    double *c = xmalloc((size_t)n * sizeof(double));
#pragma omp parallel for schedule(static)
    for (long i = 0; i < n; i++) { a[i] = 0.0; b[i] = 1.0; c[i] = 2.0; } /* first touch */
    double best = INFINITY;
    for (int r = 0; r < reps; r++) {
        double t0 = now();
#pragma omp parallel for schedule(static)
        for (long i = 0; i < n; i++) a[i] = b[i] + 3.0 * c[i];
        double t = now() - t0;
        if (t < best) best = t;
    }
    double check = a[n / 2];
    free(a); free(b); free(c);
    if (check != 7.0) fprintf(stderr, "stream: wrong result\n");
    return 3.0 * 8.0 * (double)n / best * 1e-9; /* 2 reads + 1 write (no write-allocate counted) */
}
