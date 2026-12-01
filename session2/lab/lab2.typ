// lab2.typ -- MPNA Lab 2: sparse matrices and SpMV
// Compile from the project root:  make   (or: typst compile --root . session2/lab/lab2.typ)

#import "../../common/mpna.typ": *
#show: mpna-lab.with(session: 2, title: [Sparse matrices and SpMV])

*Goal.* Build sparse matrices from a PDE discretization and from real applications, store them in COO, CSR and ELL, and write a sparse matrix--vector product (SpMV) whose speed you can explain with the memory bandwidth of the machine. This code is reused in the following labs (eigensolvers, relaxation, Krylov, multigrid): make it correct and keep it clean.

*Conventions.* 0-based `int` indices, `double` values. Formats are defined in `sparse.h`. You only edit `sparse_student.c`; every SpMV is checked against a reference COO product (relative error $lt.eq 10^(-12)$).

*Files* (in `session2/lab/code/`):
#table(
  columns: (auto, 1fr),
  stroke: none,
  inset: (x: 6pt, y: 3pt),
  [`sparse.h`], [the three formats and all prototypes],
  [`sparse_util.c`], [given: allocation, #sw("Matrix Market") reader, reference COO SpMV, #sw("STREAM") triad],
  [`sparse_student.c`], [*your work*: generators, COO #sym.arrow.r CSR, SpMV (sequential, OpenMP), ELL],
  [`main.c`], [harness: `./spmv poisson2d:<m> | poisson3d:<m> | file.mtx [reps]`, `./spmv stream`],
  [`sweep.sh`, `plot.py`], [sizes #sym.times threads #sym.arrow.r `results.csv` #sym.arrow.r `spmv.png`],
)
Output columns: `matrix,variant,nrows,nnz,time_s,gflops,gbytes_s,rel_error`, where `gbytes_s` uses the *minimum* traffic of a CSR SpMV, $12 "nnz" + 4(n+1) + 8n + 8n$ bytes.

= Setup and memory bandwidth

```sh
cd session2/lab/code
make
OMP_NUM_THREADS=1 ./spmv stream
OMP_NUM_THREADS=<cores> OMP_PROC_BIND=close OMP_PLACES=cores ./spmv stream
```

#question[
  Report the triad bandwidth for 1 thread and for all cores. Using the peak flop/s of Lab 1, compute the machine balance. If SpMV has an arithmetic intensity of about $1\/6$ flop/byte, what is the best GFlop/s you can hope for on this node?
]

= Poisson matrices in COO --- `poisson2d_coo`, `poisson3d_coo`

The 5-point finite-difference Laplacian on an $m times m$ grid with Dirichlet boundary conditions has $4$ on the diagonal and $-1$ for each neighbour of grid point $(i, j)$, numbered $p = i m + j$. The 3D version has $6$ on the diagonal and up to six neighbours, $p = (i m + j) m + k$.

#question[
  Give the exact number of non-zeros of both matrices as a function of $m$, and check it against the harness output. For $n = 10^6$ unknowns, compare the memory needed by the dense matrix, COO and CSR. What is the structure (bandwidth, number of diagonals) of each matrix?
]

= COO #sym.arrow.r CSR --- `coo_to_csr`

Implement the conversion in $O("nnz" + n)$ with a counting sort: histogram of the rows, exclusive prefix sum into `row_ptr`, scatter of the triplets. Then sort the columns inside each row and *sum duplicate entries*.

Test with a small hand-written #sw("Matrix Market") file containing a duplicate entry and a symmetric matrix (`%%MatrixMarket matrix coordinate real symmetric`), and check the result by hand.

#question[
  Why can a finite-element assembly produce duplicates, and why must they be summed? What is the cost of your conversion? Why is it preferable to sorting the triplets with `qsort`?
]

= Sequential SpMV --- `spmv_csr`

#question[
  Count the bytes loaded and stored per row and per non-zero, and derive the arithmetic intensity of CSR SpMV for the 2D and 3D Poisson matrices, assuming each element of $x$ is loaded only once. Measure `csr` on `poisson2d:m` for $m in {100, 300, 1000, 2000}$ and `poisson3d:m` for $m in {20, 50, 100}$. Plot the effective bandwidth against the memory footprint and explain the shape of the curve using the cache sizes. Compare the large cases with the 1-thread #sw("STREAM") bandwidth.
]

= Parallel SpMV --- `spmv_csr_omp`

Parallelize the loop over rows with OpenMP and run `./sweep.sh` (it uses 1, 2, 4, ... threads).

#question[
  Is there a race condition on $y$? Which `schedule` did you choose, and when would `dynamic` or a partition balanced on the number of non-zeros be better? Plot the bandwidth vs the number of threads and compare it with #sw("STREAM"). Why does SpMV stop scaling before all cores are used?
]

#question[
  The matrix is created and converted by a single thread. On a multi-socket node, explain the *first-touch* policy and why this can halve the bandwidth of the parallel SpMV. Modify `coo_to_csr` (or copy the CSR arrays in a parallel loop) so that each thread touches first the rows it will process, and measure the effect.
]

= Real matrices

Download two or three matrices in #sw("Matrix Market") format from the #sw("SuiteSparse") Matrix Collection (#link("https://sparse.tamu.edu")): for example one from a finite-element problem (groups `GHS_psdef` or `Boeing`) and one graph from a web or social network (group `SNAP`). Choose matrices with $10^5$ to $10^7$ rows.

#question[
  For each matrix, report $n$, nnz, the minimum, mean and maximum row length, and the SpMV bandwidth (1 thread and all threads). Why are graph matrices much slower than Poisson? Think about the accesses to $x$ and the load balance between threads.
]

*Prototyping in Python.* Reordering is easy to try with #sw("SciPy"): `scipy.io.mmread`, `scipy.sparse.csgraph.reverse_cuthill_mckee`, then `scipy.io.mmwrite` the permuted matrix $P A P^T$. Measure SpMV on the original and reordered matrices, and on a randomly permuted Poisson matrix. Explain the differences.

= ELLPACK (optional) --- `csr_to_ell`, `spmv_ell`

Store every row padded to the maximal row length, *column-major*: entry $j$ of row $i$ at index $j n + i$; padding has column $-1$ and value $0$.

#question[
  Give the padding overhead for Poisson and for your graph matrix (the harness prints it). When is ELL faster than CSR, and why is it popular on GPUs and with SIMD? Explain how SELL-$C$-$sigma$ (Kreutzer _et al._, 2014) limits the padding.
]

#deliver[
  A report of *at most 2 pages* (PDF) and your `sparse_student.c`:
  - the #sw("STREAM") bandwidth and the SpMV performance bound of the lab machine;
  - the traffic model of CSR SpMV and the measured effective bandwidth vs matrix size;
  - the OpenMP scaling plot, with #sw("STREAM") as reference;
  - the results on real matrices and one paragraph explaining them.
]

#v(1em)
#text(size: 10pt, fill: luma(90))[
  *References.* Y. Saad, _Iterative Methods for Sparse Linear Systems_, 2nd ed., SIAM, 2003, chapter 3. #sym.dot.c T. Davis, Y. Hu, _The University of Florida Sparse Matrix Collection_, ACM TOMS 38(1), 2011. #sym.dot.c M. Kreutzer, G. Hager, G. Wellein, H. Fehske, A. Bishop, _A unified sparse matrix data format for efficient general sparse matrix-vector multiplication on modern processors with wide SIMD units_, SIAM J. Sci. Comput. 36(5), 2014.
]

#v(0.6em)
#text(size: 10pt, weight: "bold")[Software cited]
#software-list()
