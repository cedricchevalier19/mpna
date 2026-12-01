/* graph_student.c — your implementations for MPNA Lab 3.
 * You may reuse your part A Lanczos code from ../eigen (copy it here and adapt it).
 * Remove the NOT_IMPLEMENTED marker once a function is written.
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "graph.h"

#define NOT_IMPLEMENTED() do { not_implemented = 1; } while (0)

/* Step 1 — L = D - A (see graph.h). Two passes over A: count the
 * off-diagonal entries of each row to size row_ptr (+1 for the diagonal),
 * then fill: -1 for each neighbour, the degree on the diagonal. */
csr_t graph_laplacian(const csr_t *A)
{
    (void)A;
    NOT_IMPLEMENTED();
    csr_t L = {0};
    return L;
}

/* Step 2 — Fiedler vector by deflated Lanczos on M = sigma I - L.
 *   sigma = 2 * max degree           (so that M is positive semi-definite)
 *   v_0   = random vector, minus its mean, normalized
 *   for j = 0, 1, ...:
 *     w = M v_j  (= sigma v_j - L v_j), then w -= mean(w)     <- deflation
 *     Lanczos recurrence + full re-orthogonalization (as in part A)
 *     every 10 steps: theta = largest eigenvalue of T_j (tridiag_eig),
 *       s = tridiag_eigvec(...) ; stop if |beta_j * s[j-1]| <= tol * sigma
 *   lambda_2 = sigma - theta ;  x = V s  (Ritz vector)                     */
int fiedler(const csr_t *L, int kmax, double tol, double *lambda2, double *x)
{
    (void)L; (void)kmax; (void)tol; (void)lambda2; (void)x;
    NOT_IMPLEMENTED();
    return 0;
}

/* Step 3 — split at the median of x (hint: sort the indices by x with qsort). */
void bisect_median(int n, const double *x, int *part)
{
    (void)n; (void)x; (void)part;
    NOT_IMPLEMENTED();
}

/* Step 3 — edge cut */
int edge_cut(const csr_t *A, const int *part)
{
    (void)A; (void)part;
    NOT_IMPLEMENTED();
    return 0;
}

/* Step 5 — PageRank by the power method (see graph.h).
 * Hint: y = A^T z is a scatter over the rows of A: y[col] += z[row]. */
int pagerank(const csr_t *A, double alpha, double tol, int maxit, double *x)
{
    (void)A; (void)alpha; (void)tol; (void)maxit; (void)x;
    NOT_IMPLEMENTED();
    return 0;
}
