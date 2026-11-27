CC      = mpicc
SCC     = gcc
CFLAGS  = -O3 -march=native -std=c11 -Wall -Wextra
LDLIBS  = -lm

SRC   = src
BUILD = build
OBJS  = $(BUILD)/main.o $(BUILD)/mybcast.o $(BUILD)/placement.o $(BUILD)/topo.o

all: bcast graphs

bcast: $(OBJS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

#Serial analysis, no MPI needed
graphs: $(SRC)/graphs.c $(SRC)/topo.c $(SRC)/topo.h
	$(SCC) $(CFLAGS) -o $@ $(SRC)/graphs.c $(SRC)/topo.c $(LDLIBS)

$(BUILD)/%.o: $(SRC)/%.c | $(BUILD)
	$(CC) $(CFLAGS) -c $< -o $@

$(BUILD):
	mkdir -p $@

$(BUILD)/main.o:      $(SRC)/main.c $(SRC)/mybcast.h $(SRC)/placement.h $(SRC)/topo.h
$(BUILD)/mybcast.o:   $(SRC)/mybcast.c $(SRC)/mybcast.h $(SRC)/topo.h
$(BUILD)/placement.o: $(SRC)/placement.c $(SRC)/placement.h $(SRC)/topo.h
$(BUILD)/topo.o:      $(SRC)/topo.c $(SRC)/topo.h

clean:
	rm -rf bcast graphs $(BUILD)

.PHONY: all clean