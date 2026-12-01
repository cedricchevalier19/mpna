/* eigen_student.c — your implementations for MPNA Lab 3.
 * Use spmv_csr_omp (your Lab 2 code) and the helpers of eigen_util.c.
 * Remove the NOT_IMPLEMENTED marker once a function is written.
 */
#include <math.h>
#include <stdlib.h>
#include "eigen.h"

#define NOT_IMPLEMENTED() do { not_implemented = 1; } while (0)

/* Step 1 — Power iteration.
 *   normalize x
 *   repeat: y = A x;  lambda = x . y;  r = || y - lambda x ||
 *           stop if r <= tol |lambda|;  x = y / ||y||                      */
int power_iteration(const csr_t *A, double *x, double tol, int maxit, double *lambda)
{
    (void)A; (void)x; (void)tol; (void)maxit; (void)lambda;
    NOT_IMPLEMENTED();
    return 0;
}

/* Step 2 — Lanczos.
 *   v_0 = v0 / ||v0||
 *   for j = 0 .. k-1:
 *     w = A v_j - beta_{j-1} v_{j-1}        (no second term for j = 0)
 *     alpha_j = w . v_j ;  w -= alpha_j v_j
 *     if reorth: for i = 0..j: w -= (w . v_i) v_i     (Gram-Schmidt again)
 *     beta_j = ||w|| ;  stop if beta_j is tiny ;  v_{j+1} = w / beta_j      */
int lanczos(const csr_t *A, const double *v0, int k, int reorth,
            double *V, double *alpha, double *beta)
{
    (void)A; (void)v0; (void)k; (void)reorth; (void)V; (void)alpha; (void)beta;
    NOT_IMPLEMENTED();
    return 0;
}
