// lab3.typ -- MPNA Lab 3: eigenvalues, SVD and graphs
// Compile from the project root:  make   (or: typst compile --root . session3/lab/lab3.typ)

#import "../../common/mpna.typ": *
#show: mpna-lab.with(session: 3, title: [Eigenvalues, SVD and graphs])

*Goal.* Compute extreme eigenvalues of large sparse symmetric matrices with the power method and the Lanczos algorithm, built on your Lab 2 SpMV, and observe the convergence rates and the loss of orthogonality predicted in the lecture (part A). Then use Lanczos on the Laplacian of a graph to compute its Fiedler vector and bisect the graph (part B), and prototype a randomized SVD in Python (part C). Parts B and C are independent: start with the one you prefer once part A is done.

*Starting point.* The C code reuses your Lab 2 files: the Makefiles compile `session2/lab/code/sparse_student.c` (CSR, Poisson generators, `spmv_csr_omp`, #sw("Matrix Market") reader). If your Lab 2 is not finished, ask for a reference implementation and build with `make LAB2=<file>`.

*Files* (in `session3/lab/`):
#table(
  columns: (auto, 1fr),
  stroke: none,
  inset: (x: 6pt, y: 3pt),
  [`eigen/eigen.h`], [prototypes; vectors of a basis stored one after the other: $v_j$ at `V + j*n`],
  [`eigen/eigen_util.c`], [given: `dot`, `nrm2`, `axpy`, `scal`, `copy` (OpenMP), eigenvalues of a tridiagonal matrix by bisection],
  [`eigen/eigen_student.c`], [*your work* (part A): `power_iteration`, `lanczos`],
  [`eigen/main.c`], [harness: `./eigen <matrix> power [maxit] [tol]`, `./eigen <matrix> lanczos <k> [none|full]`],
  [`eigen/plot.py`], [Lanczos convergence and orthogonality plot],
  [`eigen/rsvd.py`], [*your work* (part C): randomized SVD in #sw("NumPy")],
  [`graph/graph_util.c`], [given: grid graphs, #sw("METIS") export, partition reader, eigenvector of a tridiagonal matrix (`tridiag_eigvec`)],
  [`graph/graph_student.c`], [*your work* (part B): `graph_laplacian`, `fiedler`, `bisect_median`, `edge_cut`, `pagerank` (optional)],
  [`graph/main.c`], [harness: `./graph <graph> info | fiedler [kmax] | cut <file> | metis <file> | pagerank [alpha]`],
  [`graph/plot.py`], [Fiedler vector and bisection of a grid #sym.arrow.r `fiedler.png`],
)

*Exact eigenvalues.* For the 2D Poisson matrix on an $m times m$ grid, with $h = 1\/(m+1)$,
$ lambda_(p,q) = 4 - 2 cos(p pi h) - 2 cos(q pi h), quad 1 lt.eq p, q lt.eq m, $
and similarly in 3D with three cosines. The harness uses them to report errors.

= Part A --- Power iteration and Lanczos (`eigen/`)

== Power iteration --- `power_iteration`

Implement the power method with the Rayleigh quotient $lambda = x^T A x$ (for $norm(x)_2 = 1$) and the stopping test $norm(A x - lambda x)_2 lt.eq "tol" dot |lambda|$.

```sh
cd session3/lab/eigen && make
./eigen poisson2d:30 power              # tol = 1e-6
./eigen poisson2d:30 power 100000 1e-10
```

#question[
  Give $lambda_1$ (largest) and $lambda_2$ (second largest) of the 2D Poisson matrix as functions of $m$, and show that $lambda_2 \/ lambda_1 = 1 - O(h^2)$. Measure the number of iterations for $m in {10, 20, 30, 50, 100}$ and explain its growth. With `tol` $= 10^(-6)$ the relative error on $lambda$ is much smaller than $10^(-6)$: why? (Compare the error of the eigenvector and of the Rayleigh quotient.) What is the cost of one iteration in bytes moved, and the expected time for $m = 1000$ from your Lab 2 measurements?
]

== Lanczos --- `lanczos`

Implement $k$ steps of Lanczos for a symmetric matrix:
$ w = A v_j - beta_(j-1) v_(j-1), quad alpha_j = w^T v_j, quad w arrow.l w - alpha_j v_j, quad beta_j = norm(w)_2, quad v_(j+1) = w \/ beta_j. $
With `reorth = 1`, re-orthogonalize $w$ against all previous vectors $v_0, dots, v_j$ before computing $beta_j$. The harness computes the extreme eigenvalues of the tridiagonal matrix $T_j$ (the *Ritz values*) after each step $j$, their errors, and $max_(i < j) |v_i^T v_j|$.

```sh
./eigen poisson2d:30 lanczos 300 none > none.csv
./eigen poisson2d:30 lanczos 300 full > full.csv
python3 plot.py none.csv full.csv      # -> lanczos.png
```

#question[
  How many Lanczos steps are needed to get $lambda_1$ to $10^(-10)$ for $m = 30$? Compare with the number of power iterations. Explain why Lanczos is so much faster (which polynomial does each method use?). Why does the smallest eigenvalue converge too, and why is it slower than the largest one for Poisson?
]

#question[
  Without re-orthogonalization, describe the curve of $max_(i<j) |v_i^T v_j|$. At which step does orthogonality get lost, and what happens to $lambda_1$ at the same moment? The harness reports the number of copies of $lambda_1$ among the final Ritz values: explain these *ghost* eigenvalues (Paige's theory). Repeat with `full`: what is the cost of full re-orthogonalization in flops and memory for $k$ steps?
]

= Part B --- Graphs and the Laplacian (`graph/`)

The code reuses your Lab 2 files and the helpers of part A (`dot`, `nrm2`, `axpy`, `scal`, `tridiag_eig`). Your `lanczos` is the model for `fiedler`: copy it into `graph_student.c` and adapt it. `<graph>` is `grid:<mx>x<my>` (the $m_x times m_y$ grid graph), `poisson2d:<m>` (pattern of your Lab 2 matrix) or a #sw("Matrix Market") file.

== The Laplacian --- `graph_laplacian`

Build $L = D - A$ in CSR from the off-diagonal pattern of a symmetric matrix: $-1$ for each neighbour, the degree on the diagonal (values and diagonal of the input are ignored).

```sh
cd ../graph && make
./graph grid:60x30 info
./graph poisson2d:50 info
```

#question[
  Check that $L bb(1) = 0$ (the harness prints $max_i |(L bb(1))_i|$). Explain why the Poisson matrix of Lab 2 is *not* the Laplacian of its graph: on which rows do they differ, and what does it change for the constant vector? Prove that $x^T L x = sum_({i,j} in E) (x_i - x_j)^2$.
]

== Fiedler vector --- `fiedler`

Implement the deflated Lanczos method of the lecture: Lanczos with full re-orthogonalization on $M = sigma I - L$ with $sigma = 2 d_max$, removing the mean of every new vector so that the iteration stays orthogonal to $bb(1)$. Every 10 steps, compute the largest eigenvalue $theta$ of $T_j$ (`tridiag_eig`) and its eigenvector $s$ (`tridiag_eigvec`), and stop when $|beta_j s_j| <= "tol" dot sigma$. Return $lambda_2 = sigma - theta$ and the Ritz vector $x = V_j s$.

```sh
./graph grid:60x30 fiedler       # writes fiedler.txt and part.txt
python3 plot.py 60 30            # -> fiedler.png
```

#question[
  For the grid $m_x times m_y$ with $m_x > m_y$, the harness compares $lambda_2$ with $2 - 2 cos(pi \/ m_x)$. Explain this value and the shape of the Fiedler vector (`fiedler.png`). Why does the method target the *largest* eigenvalues of $sigma I - L$ instead of the smallest of $L$, and why is the deflation of $bb(1)$ necessary? Remove it and observe what happens. How does the number of Lanczos steps grow from `grid:60x30` to `grid:200x100`, and what happens for the square `grid:50x50`?
]

== Spectral bisection --- `bisect_median`, `edge_cut`

Split the vertices at the median of the Fiedler vector (`qsort` on the indices) and count the cut edges.

#question[
  For rectangular grids the harness prints the optimal cut: does spectral bisection find it? Compare the median split with the sign split ($x_i < 0$) in terms of cut and balance.
]

== _(Optional)_ Comparison with a multilevel partitioner

Download two or three graphs of the #sw("DIMACS10") group of the #sw("SuiteSparse") collection (#link("https://sparse.tamu.edu/DIMACS10")), e.g. a Delaunay triangulation, a road network and a social or citation network, with $10^4$ to $10^6$ vertices. Export them and partition them with #sw("METIS") (or #sw("Scotch")):

```sh
./graph delaunay.mtx metis delaunay.graph
gpmetis delaunay.graph 2                     # writes delaunay.graph.part.2
./graph delaunay.mtx cut delaunay.graph.part.2
./graph delaunay.mtx fiedler 1000
```

#question[
  Compare the cut, the balance and the run time of spectral bisection and of #sw("METIS") for each graph. On which kind of graph does spectral bisection do well, and where does it fail? Explain the principle of the multilevel method (coarsening, initial partition, refinement) and why it is faster.
]

== _(Optional)_ PageRank --- `pagerank`

Implement the power method of the lecture for a *directed* graph whose rows are the out-links, including dangling vertices. Test it first on the 6-vertex graph of the slides (write it as a small `.mtx` file), then on a web graph of the #sw("SNAP") group (e.g. `web-Stanford` or `web-Google`).

```sh
./graph web-Google.mtx pagerank          # alpha = 0.85
./graph web-Google.mtx pagerank 0.99
```

#question[
  Check that $sum_i x_i = 1$ at every iteration. Plot the number of iterations against $alpha in {0.5, 0.7, 0.85, 0.95, 0.99}$ and compare with $log("tol") \/ log(alpha)$. What limits the speed of one iteration (bytes per edge)? Why is the scatter $y_j mono(+=) z_i$ hard to parallelize, and how would you avoid it?
]

= Part C --- Randomized SVD (Python) --- `rsvd.py`

Implement `randomized_svd(A, k, p, q)` following the docstring (Halko, Martinsson, Tropp, 2011), then run `python3 rsvd.py` (in `eigen/`). The test matrices have prescribed singular values $sigma_i$: `poly` ($i^(-2)$), `exp` ($e^(-i\/4)$) and `slow` ($i^(-1\/2)$).

#question[
  By the Eckart--Young theorem, what is the smallest possible error $norm(A - A_k)_2$ for a rank-$k$ approximation? Compare it with the errors of the truncated full SVD and of `randomized_svd` for the oversampling $p in {0, 5, 10}$ and power iterations $q in {0, 1, 2}$. When are power iterations necessary? Plot the error against $k$ for the three decays with $sigma_(k+1)$ (`rsvd.png`) and compare the run time with `np.linalg.svd`: which operations dominate, and why do they run fast (Lab 1)?
]

#deliver[
  A report of *at most 2 pages* (PDF), your `eigen_student.c`, `graph_student.c` and `rsvd.py`:
  - power method: iterations vs $m$, and the explanation with $lambda_2 \/ lambda_1$;
  - the Lanczos plot (`lanczos.png`) with and without re-orthogonalization, and your analysis of the ghost eigenvalues;
  - $lambda_2$ and the Lanczos steps on grids, the plot `fiedler.png` and the cuts of spectral bisection;
  - the randomized SVD plot (`rsvd.png`) and timings;
  - (optional) the comparison with #sw("METIS") and the PageRank study.
]

#v(1em)
#text(size: 10pt, fill: luma(90))[
  *References.* Y. Saad, _Numerical Methods for Large Eigenvalue Problems_, 2nd ed., SIAM, 2011. #sym.dot.c C. Paige, _Accuracy and effectiveness of the Lanczos algorithm for the symmetric eigenproblem_, Linear Algebra Appl. 34, 1980. #sym.dot.c M. Fiedler, _Algebraic connectivity of graphs_, Czechoslovak Math. J. 23, 1973. #sym.dot.c A. Pothen, H. Simon, K.-P. Liou, _Partitioning sparse matrices with eigenvectors of graphs_, SIAM J. Matrix Anal. Appl. 11(3), 1990. #sym.dot.c D. A. Spielman, _Spectral and Algebraic Graph Theory_, book draft, Yale University, 2019, #link("http://cs-www.cs.yale.edu/homes/spielman/sagt/"). #sym.dot.c D. A. Spielman, S.-H. Teng, _Spectral partitioning works: planar graphs and finite element meshes_, Linear Algebra Appl. 421, 2007. #sym.dot.c G. Karypis, V. Kumar, _A fast and high quality multilevel scheme for partitioning irregular graphs_, SIAM J. Sci. Comput. 20(1), 1998. #sym.dot.c N. Halko, P.-G. Martinsson, J. Tropp, _Finding structure with randomness_, SIAM Review 53(2), 2011.
]

#v(0.6em)
#text(size: 10pt, weight: "bold")[Software cited]
#software-list()
