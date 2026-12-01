/* sparse.h — MPNA Lab 2: sparse matrix formats and SpMV
 *
 * Indices are 0-based, int (32-bit): enough for this lab (nnz < 2^31).
 */
#ifndef MPNA_SPARSE_H
#define MPNA_SPARSE_H

/* Coordinate format: nnz triplets (row[k], col[k], val[k]), any order. */
typedef struct {
    int nrows, ncols, nnz;
    int *row, *col;
    double *val;
} coo_t;

/* Compressed Sparse Row: the entries of row i are k = row_ptr[i] .. row_ptr[i+1]-1,
 * with column col_idx[k] and value val[k]. row_ptr has nrows + 1 entries. */
typedef struct {
    int nrows, ncols, nnz;
    int *row_ptr, *col_idx;
    double *val;
} csr_t;

/* ELLPACK: every row padded to `width` entries; stored COLUMN-MAJOR:
 * entry j of row i is at index j * nrows + i. Padding: col_idx = -1, val = 0. */
typedef struct {
    int nrows, ncols, width;
    int *col_idx;
    double *val;
} ell_t;

/* ---- given (sparse_util.c) ------------------------------------------- */
coo_t coo_alloc(int nrows, int ncols, int nnz);
void coo_free(coo_t *A);
csr_t csr_alloc(int nrows, int ncols, int nnz);
void csr_free(csr_t *A);
void ell_free(ell_t *A);
/* Read a Matrix Market file (coordinate real/integer/pattern, general or
 * symmetric; symmetric matrices are expanded). Returns 0 on success. */
int mm_read(const char *path, coo_t *A);
/* Reference y = A x on COO (slow but obviously correct). */
void spmv_coo(const coo_t *A, const double *x, double *y);
/* STREAM-like triad a = b + s*c, returns best bandwidth in GB/s. */
double stream_triad_gbs(long n, int reps);

/* ---- your work (sparse_student.c) ------------------------------------- */
/* 5-point Laplacian on an m x m grid (n = m^2 unknowns), Dirichlet boundary:
 * 4 on the diagonal, -1 for each of the (up to) 4 neighbours. */
coo_t poisson2d_coo(int m);
/* 7-point Laplacian on an m x m x m grid: 6 on the diagonal, -1 per neighbour. */
coo_t poisson3d_coo(int m);
/* Conversion; duplicate (i, j) entries must be SUMMED (finite-element assembly). */
csr_t coo_to_csr(const coo_t *A);
/* y = A x */
void spmv_csr(const csr_t *A, const double *x, double *y);
void spmv_csr_omp(const csr_t *A, const double *x, double *y);
/* Optional */
ell_t csr_to_ell(const csr_t *A);
void spmv_ell(const ell_t *A, const double *x, double *y);

/* Set to 1 by a function that is not implemented yet (see sparse_student.c). */
extern int not_implemented;

#endif
