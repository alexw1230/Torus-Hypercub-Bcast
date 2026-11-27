#ifndef PLACEMENT_H
#define PLACEMENT_H

#include "topo.h"

//Where every rank physically runs (filled on rank 0)
typedef struct {
    char host[NV][64];
    int node[NV];
    int cpu[NV];
    int socket[NV];
    int l3[NV];
} placement_t;

//Tree edges by the slowest hardware boundary they cross
typedef struct {
    int same_l3;
    int cross_l3;       //Same socket, different L3 (CCD)
    int cross_socket;   //Same node, different socket
    int cross_node;
    int max_slow_hops;  //Most cross-socket + cross-node hops on any root-to-leaf path
} edge_class_t;

void placement_gather(placement_t *P);
void placement_write(const placement_t *P, const char *path);
void placement_classify(const placement_t *P, const tree_t *T, edge_class_t *ec);

#endif