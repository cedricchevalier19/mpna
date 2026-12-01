# MPNA Lab 3 — eigenvalue problems
#
# Reuses your Lab 2 code (CSR, Poisson generators, SpMV):
#   make                         uses ../../../session2/lab/code/sparse_student.c
#   make LAB2=path/to/file.c     uses another Lab 2 implementation
#   make STUDENT=...             another Lab 3 implementation
#   make clean

CC      ?= gcc
CFLAGS  = -O3 -march=native -fopenmp -std=c11 -Wall -Wextra $(CFLAGS_EXTRA)
LDLIBS  = -lm

LAB2DIR ?= ../../../session2/lab/code
LAB2    ?= $(LAB2DIR)/sparse_student.c
STUDENT ?= eigen_student.c
OBJS = main.o eigen_util.o student.o sparse_util.o lab2.o

eigen: $(OBJS)
	$(CC) $(CFLAGS) -o $@ $(OBJS) $(LDLIBS)

main.o: main.c eigen.h
	$(CC) $(CFLAGS) -D_DEFAULT_SOURCE -I$(LAB2DIR) -c $< -o $@

eigen_util.o: eigen_util.c eigen.h
	$(CC) $(CFLAGS) -I$(LAB2DIR) -c $< -o $@

student.o: $(STUDENT) eigen.h
	$(CC) $(CFLAGS) -I. -I$(LAB2DIR) -c $(STUDENT) -o $@

sparse_util.o: $(LAB2DIR)/sparse_util.c
	$(CC) $(CFLAGS) -I$(LAB2DIR) -c $< -o $@

lab2.o: $(LAB2)
	$(CC) $(CFLAGS) -I$(LAB2DIR) -c $(LAB2) -o $@

clean:
	rm -f eigen $(OBJS)

.PHONY: clean
