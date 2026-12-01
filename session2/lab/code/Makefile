# MPNA Lab 2 — sparse formats and SpMV
#
#   make                build ./spmv
#   make STUDENT=...    build with another implementation file
#   make clean

CC      ?= gcc
CFLAGS  = -O3 -march=native -fopenmp -std=c11 -Wall -Wextra $(CFLAGS_EXTRA)
LDLIBS  = -lm

STUDENT ?= sparse_student.c
OBJS = main.o sparse_util.o student.o

spmv: $(OBJS)
	$(CC) $(CFLAGS) -o $@ $(OBJS) $(LDLIBS)

%.o: %.c sparse.h
	$(CC) $(CFLAGS) -c $<

student.o: $(STUDENT) sparse.h
	$(CC) $(CFLAGS) -I. -c $(STUDENT) -o $@

clean:
	rm -f spmv $(OBJS)

.PHONY: clean
