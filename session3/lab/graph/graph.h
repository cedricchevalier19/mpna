/* graph.h — MPNA Lab 3: graphs and the Laplacian
 *
 * Builds on Lab 2 (CSR, sparse.h) and Lab 3 (vector helpers and tridiagonal
 * eigenvalues, eigen.h). A graph with n vertices is stored as the CSR pattern
 * of its n x n adjacency matrix: the neighbours of vertex i are
 * col_idx[row_ptr[i] .. row_ptr[i+1]-1]. Vertices are numbered from 0.
 */
#ifndef MPNA_GRAPH_H
#define MPNA_GRAPH_H

#include "sparse.h"
#include "eigen.h"

/* ---- given (graph_util.c) --------------------------------------------- */
/* Adjacency matrix (COO, values 1) of the mx x my grid graph:
 * vertex (i, j) has number i * my + j, edges between grid neighbours. */
coo_t grid_graph_coo(int mx, int my);
/* Write the graph of the off-diagonal pattern of A in METIS format
 * (for gpmetis, or Scotch through its METIS reader). Returns 0 on success. */
int write_metis(const char *path, const csr_t *A);
/* Read a partition file: one part number per line (METIS .part format). */
int read_partition(const char *path, int n, int *part);
/* Eigenvector s (length k, ||s||_2 = 1) of the symmetric tridiagonal matrix
 * (alpha, beta) for its eigenvalue lambda, by inverse iteration. */
void tridiag_eigvec(int k, const double *alpha, const double *beta, double lambda, double *s);

/* ---- your work (graph_student.c) -------------------------------------- */

/* Step 1 — graph Laplacian L = D - A of the UNDIRECTED graph whose edges
 * are the off-diagonal non-zeros of A (values and diagonal of A ignored,
 * every edge has weight 1). Assumes a symmetric pattern. */
csr_t graph_laplacian(const csr_t *A);

/* Step 2 — Fiedler vector of a CONNECTED graph from its Laplacian L.
 * Lanczos (with full re-orthogonalization) on M = sigma I - L, sigma = 2 max
 * degree, restricted to the subspace orthogonal to the constant vector:
 * after each product, remove the mean of the vector.
 * Runs at most kmax steps; returns the number of steps, the eigenvalue
 * lambda_2 of L in *lambda2 and the Fiedler vector (norm 1) in x. */
int fiedler(const csr_t *L, int kmax, double tol, double *lambda2, double *x);

/* Step 3 — spectral bisection: part[i] = 0 for the n/2 vertices with the
 * smallest x[i], 1 for the others (split at the median). */
void bisect_median(int n, const double *x, int *part);

/* Step 3 — number of edges {i, j} with part[i] != part[j] (each edge once). */
int edge_cut(const csr_t *A, const int *part);

/* Step 5 — PageRank of a DIRECTED graph: row i of A lists the out-links of i.
 * x = alpha P^T x + (1 - alpha)/n 1, with P = D_out^{-1} A and the mass of
 * dangling vertices (no out-link) spread uniformly. Start from x = 1/n,
 * stop when ||x_new - x||_1 <= tol. Returns the number of iterations. */
int pagerank(const csr_t *A, double alpha, double tol, int maxit, double *x);

#endif
