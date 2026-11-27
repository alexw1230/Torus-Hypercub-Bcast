#ifndef TOPO_H
#define TOPO_H

//All three networks have 64 vertices and degree at most 6
#define NV 64
#define MAXDEG 6

typedef enum {
    G_TORUS2D = 0,   //G1: 8 x 8 torus
    G_TORUS3D = 1,   //G2: 4 x 4 x 4 torus
    G_HYPERCUBE = 2  //G3: Q6
} graph_id_t;

typedef struct {
    graph_id_t id;
    const char *name;
    const char *desc;
    int deg[NV];
    int nbr[NV][MAXDEG];
} graph_t;

void graph_build(graph_id_t id, graph_t *g);
int graph_is_edge(const graph_t *g, int u, int v);

//Gray code bijection G2 -> G3, (a, b, c) -> g(a) g(b) g(c)
int gray2(int a);
int phi(int r);
int phi_inv(int label);

#endif