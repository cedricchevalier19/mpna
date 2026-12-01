# MPNA Lab 3 — graphs and the Laplacian
#
# Reuses Lab 2 (CSR, generators) and the given helpers of Lab 3:
#   make                         uses ../../../session2/lab/code/sparse_student.c
#   make LAB2=path/to/file.c     another Lab 2 implementation
#   make STUDENT=...             another Lab 3 implementation
#   make clean

CC      ?= gcc
CFLAGS  = -O3 -march=native -fopenmp -std=c11 -Wall -Wextra $(CFLAGS_EXTRA)
LDLIBS  = -lm

LAB2DIR ?= ../../../session2/lab/code
LAB3DIR ?= ../../../session3/lab/eigen
LAB2    ?= $(LAB2DIR)/sparse_student.c
STUDENT ?= graph_student.c
INC     = -I. -I$(LAB2DIR) -I$(LAB3DIR)
OBJS = main.o graph_util.o student.o sparse_util.o lab2.o eigen_util.o

graph: $(OBJS)
	$(CC) $(CFLAGS) -o $@ $(OBJS) $(LDLIBS)

main.o: main.c graph.h
	$(CC) $(CFLAGS) -D_DEFAULT_SOURCE $(INC) -c $< -o $@

graph_util.o: graph_util.c graph.h
	$(CC) $(CFLAGS) $(INC) -c $< -o $@

student.o: $(STUDENT) graph.h
	$(CC) $(CFLAGS) $(INC) -c $(STUDENT) -o $@

sparse_util.o: $(LAB2DIR)/sparse_util.c
	$(CC) $(CFLAGS) $(INC) -c $< -o $@

lab2.o: $(LAB2)
	$(CC) $(CFLAGS) $(INC) -c $(LAB2) -o $@

eigen_util.o: $(LAB3DIR)/eigen_util.c
	$(CC) $(CFLAGS) $(INC) -c $< -o $@

clean:
	rm -f graph $(OBJS)

.PHONY: clean
