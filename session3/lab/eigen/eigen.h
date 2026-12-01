/* eigen.h — MPNA Lab 3: eigenvalue problems
 *
 * Builds on Lab 2: the CSR type and spmv_csr / spmv_csr_omp come from
 * session2/lab/code (see the Makefile).
 * Vectors are double arrays of length n; a set of k vectors is stored
 * column after column: vector j of V starts at V + (size_t)j * n.
 */
#ifndef MPNA_EIGEN_H
#define MPNA_EIGEN_H

#include <stddef.h>
#include "sparse.h"

/* ---- given (eigen_util.c) --------------------------------------------- */
double dot(int n, const double *x, const double *y);           /* x . y      */
double nrm2(int n, const double *x);                           /* ||x||_2    */
void axpy(int n, double a, const double *x, double *y);        /* y += a x   */
void scal(int n, double a, double *x);                         /* x *= a     */
void copy(int n, const double *x, double *y);                  /* y = x      */

/* Symmetric tridiagonal T (k x k): diagonal alpha[0..k-1],
 * off-diagonal beta[0..k-2].
 * sturm_count: number of eigenvalues of T strictly smaller than x.
 * tridiag_eig: eigenvalue number `index` in ascending order (0 = smallest),
 * computed by bisection on the Sturm count. */
int sturm_count(int k, const double *alpha, const double *beta, double x);
double tridiag_eig(int k, const double *alpha, const double *beta, int index);

/* ---- your work (eigen_student.c) -------------------------------------- */

/* Step 1 — Power iteration.
 * x: on input the starting vector, on output the normalized eigenvector.
 * Stop when ||A x - lambda x|| <= tol * |lambda| or after maxit iterations.
 * Returns the number of iterations; *lambda receives the Rayleigh quotient. */
int power_iteration(const csr_t *A, double *x, double tol, int maxit, double *lambda);

/* Step 2 — Lanczos for a SYMMETRIC matrix.
 * Runs k steps from v0 (normalized inside). On output:
 *   V      n x (k+1) Lanczos vectors v_0 .. v_k (column after column)
 *   alpha  k diagonal entries of T_k
 *   beta   k entries: beta[j] = ||w_j|| at step j, so T_k has off-diagonal
 *          beta[0..k-2] and A V_k = V_k T_k + beta[k-1] v_k e_k^T
 * reorth = 0: plain three-term recurrence
 * reorth = 1: full re-orthogonalization of w_j against v_0 .. v_j
 * Returns the number of steps done (less than k if beta becomes ~0). */
int lanczos(const csr_t *A, const double *v0, int k, int reorth,
            double *V, double *alpha, double *beta);

#endif
