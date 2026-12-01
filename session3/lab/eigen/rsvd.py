"""rsvd.py — MPNA Lab 3, part C: randomized SVD (Python / NumPy prototype).

Usage: python3 rsvd.py
Fill in the two TODO functions, then answer the questions of the lab sheet.
"""
import time

import matplotlib.pyplot as plt
import numpy as np

rng = np.random.default_rng(0)


def test_matrix(m, n, decay="poly"):
    """m x n matrix with known singular values sigma and random singular vectors."""
    r = min(m, n)
    U, _ = np.linalg.qr(rng.standard_normal((m, r)))
    V, _ = np.linalg.qr(rng.standard_normal((n, r)))
    i = np.arange(1, r + 1)
    sigma = i ** -2.0 if decay == "poly" else np.exp(-i / 4.0)
    if decay == "slow":
        sigma = i ** -0.5
    return (U * sigma) @ V.T, sigma


def truncated_svd(A, k):
    """Best rank-k approximation (Eckart-Young) with the full LAPACK SVD."""
    U, s, Vt = np.linalg.svd(A, full_matrices=False)
    return U[:, :k], s[:k], Vt[:k]


def randomized_svd(A, k, p=10, q=0):
    """Rank-k approximation by the randomized range finder (Halko, Martinsson, Tropp 2011).

    1. Omega: n x (k + p) Gaussian random matrix
    2. Y = A Omega, then q power iterations Y = A (A^T Y),
       re-orthonormalizing with QR between products for stability
    3. Q = orthonormal basis of Y (np.linalg.qr)
    4. B = Q^T A  (small: (k + p) x n), SVD of B = Ub s Vt
    5. U = Q Ub; return the first k triplets
    """
    # TODO
    raise NotImplementedError


def error2(A, U, s, Vt):
    """Spectral norm of A - U diag(s) Vt."""
    return np.linalg.norm(A - (U * s) @ Vt, 2)


if __name__ == "__main__":
    m, n, k = 2000, 1000, 20
    for decay in ("poly", "exp", "slow"):
        A, sigma = test_matrix(m, n, decay)
        t0 = time.perf_counter()
        U, s, Vt = truncated_svd(A, k)
        t_svd = time.perf_counter() - t0
        print(f"[{decay}] sigma_(k+1) = {sigma[k]:.3e}   full SVD: error {error2(A, U, s, Vt):.3e}, {t_svd:.3f} s")
        for p, q in ((0, 0), (5, 0), (10, 0), (10, 1), (10, 2)):
            try:
                t0 = time.perf_counter()
                U, s, Vt = randomized_svd(A, k, p, q)
                t = time.perf_counter() - t0
            except NotImplementedError:
                print("  randomized_svd: not implemented yet")
                break
            print(f"  p = {p:2d}, q = {q}: error {error2(A, U, s, Vt):.3e}, {t:.3f} s")

    # TODO (question 3.3): plot the error of randomized_svd as a function of k
    # for the three decays, together with sigma_(k+1), and save it as rsvd.png
