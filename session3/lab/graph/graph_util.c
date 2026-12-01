/* graph_util.c — given code for MPNA Lab 3. Do not modify. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "graph.h"

coo_t grid_graph_coo(int mx, int my)
{
    coo_t A = coo_alloc(mx * my, mx * my, 4 * mx * my);
    int k = 0;
    for (int i = 0; i < mx; i++)
        for (int j = 0; j < my; j++) {
            const int p = i * my + j;
            if (i > 0)      { A.row[k] = p; A.col[k] = p - my; A.val[k++] = 1.0; }
            if (i < mx - 1) { A.row[k] = p; A.col[k] = p + my; A.val[k++] = 1.0; }
            if (j > 0)      { A.row[k] = p; A.col[k] = p - 1;  A.val[k++] = 1.0; }
            if (j < my - 1) { A.row[k] = p; A.col[k] = p + 1;  A.val[k++] = 1.0; }
        }
    A.nnz = k;
    return A;
}

int write_metis(const char *path, const csr_t *A)
{
    FILE *f = fopen(path, "w");
    if (!f) { perror(path); return -1; }
    long nnz = 0;
    for (int i = 0; i < A->nrows; i++)
        for (int k = A->row_ptr[i]; k < A->row_ptr[i + 1]; k++) nnz += A->col_idx[k] != i;
    fprintf(f, "%d %ld\n", A->nrows, nnz / 2);
    for (int i = 0; i < A->nrows; i++) {
        int first = 1;
        for (int k = A->row_ptr[i]; k < A->row_ptr[i + 1]; k++)
            if (A->col_idx[k] != i) {
                fprintf(f, first ? "%d" : " %d", A->col_idx[k] + 1);
                first = 0;
            }
        fputc('\n', f);
    }
    fclose(f);
    return 0;
}

int read_partition(const char *path, int n, int *part)
{
    FILE *f = fopen(path, "r");
    if (!f) { perror(path); return -1; }
    for (int i = 0; i < n; i++)
        if (fscanf(f, "%d", &part[i]) != 1) {
            fprintf(stderr, "%s: expected %d lines\n", path, n);
            fclose(f);
            return -1;
        }
    fclose(f);
    return 0;
}

/* Solve (T - shift I) z = r for tridiagonal T by Gaussian elimination with
 * partial pivoting (LAPACK dgttrf/dgttrs style), r overwritten by z. */
static void tridiag_solve(int k, const double *alpha, const double *beta, double shift, double *r)
{
    double *dl = malloc((size_t)k * sizeof(double)), *d = malloc((size_t)k * sizeof(double));
    double *du = malloc((size_t)k * sizeof(double)), *du2 = calloc((size_t)k, sizeof(double));
    int *piv = malloc((size_t)k * sizeof(int));
    for (int i = 0; i < k; i++) {
        d[i] = alpha[i] - shift;
        dl[i] = du[i] = i < k - 1 ? beta[i] : 0.0;
    }
    const double tiny = 1e-300;
    for (int i = 0; i < k - 1; i++) {
        if (fabs(d[i]) >= fabs(dl[i])) { /* no interchange */
            piv[i] = i;
            if (d[i] == 0.0) d[i] = tiny;
            const double l = dl[i] / d[i];
            dl[i] = l;
            d[i + 1] -= l * du[i];
        } else { /* swap rows i and i+1 */
            piv[i] = i + 1;
            const double l = d[i] / dl[i];
            d[i] = dl[i];
            dl[i] = l;
            const double t = du[i];
            du[i] = d[i + 1];
            d[i + 1] = t - l * du[i];
            if (i < k - 2) { du2[i] = du[i + 1]; du[i + 1] = -l * du2[i]; }
        }
    }
    if (d[k - 1] == 0.0) d[k - 1] = tiny;
    for (int i = 0; i < k - 1; i++) { /* L solve with interchanges */
        if (piv[i] != i) { const double t = r[i]; r[i] = r[i + 1]; r[i + 1] = t; }
        r[i + 1] -= dl[i] * r[i];
    }
    r[k - 1] /= d[k - 1]; /* U solve */
    if (k > 1) r[k - 2] = (r[k - 2] - du[k - 2] * r[k - 1]) / d[k - 2];
    for (int i = k - 3; i >= 0; i--) r[i] = (r[i] - du[i] * r[i + 1] - du2[i] * r[i + 2]) / d[i];
    free(dl); free(d); free(du); free(du2); free(piv);
}

void tridiag_eigvec(int k, const double *alpha, const double *beta, double lambda, double *s)
{
    double scale = 0.0;
    for (int i = 0; i < k; i++) scale = fmax(scale, fabs(alpha[i]) + (i < k - 1 ? fabs(beta[i]) : 0.0));
    const double shift = lambda + 1e-12 * scale; /* avoid an exactly singular system */
    for (int i = 0; i < k; i++) s[i] = 1.0 / sqrt((double)k) * (1.0 + 0.01 * (i % 7));
    for (int it = 0; it < 3; it++) {
        tridiag_solve(k, alpha, beta, shift, s);
        double nrm = 0.0;
        for (int i = 0; i < k; i++) nrm += s[i] * s[i];
        nrm = sqrt(nrm);
        for (int i = 0; i < k; i++) s[i] /= nrm;
    }
}
