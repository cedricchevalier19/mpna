#!/bin/sh
# sweep.sh — SpMV on Poisson 2D/3D of growing size, 1..max threads -> results.csv
# Usage: ./sweep.sh [extra .mtx files...]
MAXT=${MAXT:-$(nproc 2>/dev/null || getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4)}
OUT=results.csv
echo "threads,matrix,variant,nrows,nnz,time_s,gflops,gbytes_s,rel_error" > "$OUT"
MATRICES="poisson2d:100 poisson2d:300 poisson2d:1000 poisson2d:2000 poisson3d:20 poisson3d:50 poisson3d:100 $*"
t=1
while [ "$t" -le "$MAXT" ]; do
  for M in $MATRICES; do
    OMP_NUM_THREADS=$t ./spmv "$M" 20 2>/dev/null | sed "s/^/$t,/" >> "$OUT"
  done
  t=$((t * 2))
done
echo "stream (all threads): $(OMP_NUM_THREADS=$MAXT ./spmv stream | cut -d, -f2) GB/s"
echo "wrote $OUT"
