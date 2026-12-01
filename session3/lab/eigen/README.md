# MPNA Lab 3, parts A and C — Eigenvalue problems and randomized SVD

Builds on Lab 2: the Makefile compiles your `session2/lab/code/sparse_student.c`.

```sh
make
./eigen poisson2d:100 power                     # power iteration
./eigen poisson2d:300 lanczos 300 none > none.csv
./eigen poisson2d:300 lanczos 300 full > full.csv
python3 plot.py none.csv full.csv               # -> lanczos.png
python3 rsvd.py                                 # part C: randomized SVD
```

Write your C code in `eigen_student.c` and your Python code in `rsvd.py`. Instructions: `../lab3.pdf`.

With Docker, from the repository root: `docker compose run --rm lab3-eigen` opens a shell in this folder with every tool installed (see `docker/README.md`).
