/* main.c — harness for MPNA Lab 3.
 *
 * <graph> is grid:<mx>x<my> (grid graph), poisson2d:<m> (Lab 2 matrix,
 * off-diagonal pattern) or a Matrix Market file.
 *
 *   ./graph <graph> info               degrees, check L 1 = 0
 *   ./graph <graph> fiedler [kmax]     lambda_2, Fiedler vector, spectral bisection
 *                                      writes fiedler.txt and part.txt
 *   ./graph <graph> cut <partfile>     edge cut and balance of a partition (e.g. METIS)
 *   ./graph <graph> metis <file>       write the graph in METIS format
 *   ./graph <graph> pagerank [alpha]   PageRank (rows = out-links), top 10 vertices
 */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "graph.h"

int not_implemented = 0;

static double now(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

static int load(const char *name, csr_t *A, int *mx, int *my)
{
    coo_t C;
    *mx = *my = 0;
    not_implemented = 0;
    if (!strncmp(name, "grid:", 5)) {
        if (sscanf(name + 5, "%dx%d", mx, my) != 2) { fprintf(stderr, "use grid:<mx>x<my>\n"); return -1; }
        C = grid_graph_coo(*mx, *my);
    } else if (!strncmp(name, "poisson2d:", 10)) {
        *mx = *my = atoi(name + 10);
        C = poisson2d_coo(*mx);
    } else if (mm_read(name, &C) != 0) {
        return -1;
    }
    if (not_implemented) { fprintf(stderr, "Lab 2 generator not implemented\n"); return -1; }
    *A = coo_to_csr(&C);
    coo_free(&C);
    if (not_implemented) { fprintf(stderr, "Lab 2 coo_to_csr not implemented\n"); return -1; }
    return 0;
}

static void report_partition(const csr_t *A, const int *part, const char *label)
{
    int count[2] = {0, 0}, other = 0;
    for (int i = 0; i < A->nrows; i++) {
        if (part[i] == 0 || part[i] == 1) count[part[i]]++;
        else other++;
    }
    not_implemented = 0;
    int cut = edge_cut(A, part);
    if (not_implemented) { fprintf(stderr, "edge_cut not implemented\n"); return; }
    printf("%s,cut=%d,part0=%d,part1=%d%s\n", label, cut, count[0], count[1],
           other ? ",WARNING: parts other than 0/1" : "");
}

static int cmp_desc(const void *a, const void *b)
{
    const double *x = a, *y = b;
    return (x[0] < y[0]) - (x[0] > y[0]);
}

int main(int argc, char **argv)
{
    if (argc < 3) {
        fprintf(stderr, "usage: %s <graph> info|fiedler [kmax]|cut <file>|metis <file>|pagerank [alpha]\n", argv[0]);
        return EXIT_FAILURE;
    }
    const char *name = argv[1], *mode = argv[2];
    csr_t A;
    int mx, my;
    if (load(name, &A, &mx, &my) != 0) return EXIT_FAILURE;
    const int n = A.nrows;

    if (!strcmp(mode, "metis")) {
        if (argc < 4) { fprintf(stderr, "metis <file>\n"); return EXIT_FAILURE; }
        return write_metis(argv[3], &A) ? EXIT_FAILURE : EXIT_SUCCESS;
    }

    if (!strcmp(mode, "pagerank")) {
        double alpha = argc > 3 ? atof(argv[3]) : 0.85;
        double *x = malloc((size_t)n * sizeof(double));
        not_implemented = 0;
        double t0 = now();
        int it = pagerank(&A, alpha, 1e-10, 1000, x);
        double t = now() - t0;
        if (not_implemented) { fprintf(stderr, "pagerank not implemented\n"); return EXIT_FAILURE; }
        double s = 0.0;
        for (int i = 0; i < n; i++) s += x[i];
        printf("pagerank,n=%d,links=%d,alpha=%.2f,iterations=%d,time_s=%.3f,sum=%.12f\n", n, A.nnz, alpha, it, t, s);
        double *pairs = malloc((size_t)2 * n * sizeof(double));
        for (int i = 0; i < n; i++) { pairs[2 * i] = x[i]; pairs[2 * i + 1] = i; }
        qsort(pairs, (size_t)n, 2 * sizeof(double), cmp_desc);
        for (int r = 0; r < 10 && r < n; r++)
            printf("  rank %2d: vertex %d (1-based %d), score %.6e\n", r + 1, (int)pairs[2 * r + 1],
                   (int)pairs[2 * r + 1] + 1, pairs[2 * r]);
        free(pairs); free(x);
        return EXIT_SUCCESS;
    }

    not_implemented = 0;
    csr_t L = graph_laplacian(&A);
    if (not_implemented) { fprintf(stderr, "graph_laplacian not implemented\n"); return EXIT_FAILURE; }

    if (!strcmp(mode, "info")) {
        int dmin = n, dmax = 0;
        long edges2 = 0;
        double res = 0.0;
        for (int i = 0; i < n; i++) {
            double s = 0.0, diag = 0.0;
            for (int k = L.row_ptr[i]; k < L.row_ptr[i + 1]; k++) {
                s += L.val[k];
                if (L.col_idx[k] == i) diag = L.val[k];
            }
            int d = (int)diag;
            dmin = d < dmin ? d : dmin;
            dmax = d > dmax ? d : dmax;
            edges2 += d;
            res = fmax(res, fabs(s));
        }
        printf("info,n=%d,edges=%ld,degree_min=%d,degree_max=%d,degree_mean=%.2f,max|L*1|=%.1e\n",
               n, edges2 / 2, dmin, dmax, (double)edges2 / n, res);
    } else if (!strcmp(mode, "fiedler")) {
        int kmax = argc > 3 ? atoi(argv[3]) : 500;
        double *x = malloc((size_t)n * sizeof(double));
        int *part = malloc((size_t)n * sizeof(int));
        double lambda2 = NAN;
        not_implemented = 0;
        double t0 = now();
        int steps = fiedler(&L, kmax, 1e-8, &lambda2, x);
        double t = now() - t0;
        if (not_implemented) { fprintf(stderr, "fiedler not implemented\n"); return EXIT_FAILURE; }
        double exact = NAN;
        int best_cut = -1;
        if (mx > 0 && !strncmp(name, "grid:", 5)) {
            int big = mx > my ? mx : my;
            exact = 2.0 - 2.0 * cos(M_PI / big);
            best_cut = mx > my ? my : mx;
        }
        printf("fiedler,n=%d,steps=%d,time_s=%.3f,lambda2=%.10g,exact=%.10g\n", n, steps, t, lambda2, exact);
        FILE *f = fopen("fiedler.txt", "w");
        for (int i = 0; i < n; i++) fprintf(f, "%.10g\n", x[i]);
        fclose(f);
        not_implemented = 0;
        bisect_median(n, x, part);
        if (not_implemented) { fprintf(stderr, "bisect_median not implemented\n"); return EXIT_FAILURE; }
        f = fopen("part.txt", "w");
        for (int i = 0; i < n; i++) fprintf(f, "%d\n", part[i]);
        fclose(f);
        report_partition(&A, part, "spectral_bisection");
        if (best_cut >= 0 && mx != my) printf("optimal bisection cut of this grid: %d\n", best_cut);
        free(x); free(part);
    } else if (!strcmp(mode, "cut")) {
        if (argc < 4) { fprintf(stderr, "cut <partfile>\n"); return EXIT_FAILURE; }
        int *part = malloc((size_t)n * sizeof(int));
        if (read_partition(argv[3], n, part) != 0) return EXIT_FAILURE;
        report_partition(&A, part, argv[3]);
        free(part);
    } else {
        fprintf(stderr, "unknown mode '%s'\n", mode);
        return EXIT_FAILURE;
    }
    csr_free(&L);
    csr_free(&A);
    return EXIT_SUCCESS;
}
