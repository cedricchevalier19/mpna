# MPNA Lab 2 — Sparse matrices and SpMV

```sh
make
./spmv poisson2d:1000          # 10^6 unknowns, 5-point stencil
./spmv poisson3d:100           # 10^6 unknowns, 7-point stencil
./spmv matrix.mtx              # any Matrix Market file (SuiteSparse collection)
./spmv stream                  # memory bandwidth reference
./sweep.sh && python3 plot.py --stream <GB/s>
```

Write your code in `sparse_student.c`. The instructions are in the lab sheet (`../lab2.pdf`).
