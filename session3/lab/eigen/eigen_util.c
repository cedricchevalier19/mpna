/* eigen_util.c — given code for MPNA Lab 3. Do not modify. */
#include <math.h>
#include "eigen.h"

double dot(int n, const double *x, const double *y)
{
    double s = 0.0;
#pragma omp parallel for reduction(+ : s) schedule(static)
    for (int i = 0; i < n; i++) s += x[i] * y[i];
    return s;
}

double nrm2(int n, const double *x) { return sqrt(dot(n, x, x)); }

void axpy(int n, double a, const double *x, double *y)
{
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; i++) y[i] += a * x[i];
}

void scal(int n, double a, double *x)
{
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; i++) x[i] *= a;
}

void copy(int n, const double *x, double *y)
{
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; i++) y[i] = x[i];
}

/* Number of negative pivots of T - x I = L D L^T (Sylvester's law of inertia). */
int sturm_count(int k, const double *alpha, const double *beta, double x)
{
    int count = 0;
    double q = 1.0;
    for (int i = 0; i < k; i++) {
        double b2 = i > 0 ? beta[i - 1] * beta[i - 1] : 0.0;
        q = alpha[i] - x - (i > 0 ? b2 / q : 0.0);
        if (q == 0.0) q = -1e-300;   /* perturb an exact zero pivot */
        if (q < 0.0) count++;
    }
    return count;
}

double tridiag_eig(int k, const double *alpha, const double *beta, int index)
{
    /* Gershgorin interval */
    double lo = INFINITY, hi = -INFINITY;
    for (int i = 0; i < k; i++) {
        double r = (i > 0 ? fabs(beta[i - 1]) : 0.0) + (i < k - 1 ? fabs(beta[i]) : 0.0);
        if (alpha[i] - r < lo) lo = alpha[i] - r;
        if (alpha[i] + r > hi) hi = alpha[i] + r;
    }
    double scale = fmax(fabs(lo), fabs(hi));
    /* invariant: count(lo) <= index < count(hi) */
    while (hi - lo > 4e-16 * scale + 1e-300) {
        double mid = 0.5 * (lo + hi);
        if (mid <= lo || mid >= hi) break;
        if (sturm_count(k, alpha, beta, mid) > index) hi = mid;
        else lo = mid;
    }
    return 0.5 * (lo + hi);
}
