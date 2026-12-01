# MPNA Lab 3, part B — Graphs and the Laplacian

Builds on Lab 2 (CSR) and part A (`../eigen`: vector helpers, tridiagonal eigenvalues).

```sh
make
./graph grid:60x30 info
./graph grid:60x30 fiedler          # writes fiedler.txt, part.txt
python3 plot.py 60 30               # -> fiedler.png
./graph grid:60x30 metis grid.graph && gpmetis grid.graph 2
./graph grid:60x30 cut grid.graph.part.2
./graph web-Google.mtx pagerank     # SNAP graph from the SuiteSparse collection
```

Write your code in `graph_student.c`. Instructions: `../lab3.pdf`.

With Docker, from the repository root: `docker compose run --rm lab3-graph` opens a shell in this folder with every tool installed (see `docker/README.md`).
