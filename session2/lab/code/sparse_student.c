/* sparse_student.c — your implementations for MPNA Lab 2.
 *
 * A function is "not implemented" while its NOT_IMPLEMENTED marker is
 * present: main.c then reports it and skips what depends on it.
 * Remove the marker once you have written the function.
 */
#include <stdlib.h>
#include "sparse.h"

#define NOT_IMPLEMENTED() do { not_implemented = 1; } while (0)

/* Step 1 — 2D Poisson matrix in COO.
 * Unknown (i, j) of the m x m grid has index p = i * m + j.
 * Count the entries first (or bound them by 5 m^2), allocate with
 * coo_alloc, fill, then set A.nnz to the exact count. */
coo_t poisson2d_coo(int m)
{
    (void)m;
    NOT_IMPLEMENTED();
    coo_t A = {0};
    return A;
}

/* Step 1 (bis) — 3D Poisson, 7-point stencil, p = (i * m + j) * m + k. */
coo_t poisson3d_coo(int m)
{
    (void)m;
    NOT_IMPLEMENTED();
    coo_t A = {0};
    return A;
}

/* Step 2 — COO -> CSR in O(nnz + nrows), without sorting the triplets:
 *   1. count the entries of each row            -> row_ptr (histogram)
 *   2. exclusive prefix sum                     -> row_ptr
 *   3. scatter each triplet to its row          (counting sort)
 *   4. sort the columns inside each row and SUM duplicates; then
 *      compact the arrays and update row_ptr / nnz.
 * Use csr_alloc(nrows, ncols, A->nnz) and free nothing from A. */
csr_t coo_to_csr(const coo_t *A)
{
    (void)A;
    NOT_IMPLEMENTED();
    csr_t B = {0};
    return B;
}

/* Step 3 — y = A x, sequential. */
void spmv_csr(const csr_t *A, const double *x, double *y)
{
    (void)A; (void)x; (void)y;
    NOT_IMPLEMENTED();
}

/* Step 4 — y = A x with OpenMP. Is there a race on y? Which schedule? */
void spmv_csr_omp(const csr_t *A, const double *x, double *y)
{
    (void)A; (void)x; (void)y;
    NOT_IMPLEMENTED();
}

/* Step 6 (optional) — ELLPACK, column-major, padding col_idx = -1, val = 0.
 * Allocate col_idx and val with malloc (they are released by ell_free). */
ell_t csr_to_ell(const csr_t *A)
{
    (void)A;
    NOT_IMPLEMENTED();
    ell_t E = {0};
    return E;
}

void spmv_ell(const ell_t *A, const double *x, double *y)
{
    (void)A; (void)x; (void)y;
    NOT_IMPLEMENTED();
}
