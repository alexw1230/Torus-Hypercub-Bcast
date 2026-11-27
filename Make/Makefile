SCC     = gcc
CFLAGS  = -O3 -march=native -std=c11 -Wall -Wextra
LDLIBS  = -lm

SRC   = src

all: graphs

#Serial analysis, no MPI needed
graphs: $(SRC)/graphs.c $(SRC)/topo.c $(SRC)/topo.h
	$(SCC) $(CFLAGS) -o $@ $(SRC)/graphs.c $(SRC)/topo.c $(LDLIBS)

clean:
	rm -rf graphs

.PHONY: all clean
