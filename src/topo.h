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

typedef enum {
    T_OPT = 0,       //Round-optimal tree (dimension-ordered / binomial)
    T_CHAIN = 1      //Hamiltonian path from the root, for pipelining
} tree_id_t;

typedef struct {
    tree_id_t id;
    int root;
    int parent[NV];          //-1 for the root
    int nchild[NV];
    int child[NV][MAXDEG];   //In send order, slowest subtree first
    int level[NV];           //Hops from the root
    int depth;               //Rounds if a node can send to all children at once
    int rounds;              //Rounds if a node sends one message per round
} tree_t;

void tree_build(const graph_t *g, tree_id_t t, int root, tree_t *T);
int tree_check(const graph_t *g, const tree_t *T);
const char *tree_name(tree_id_t t);

#endif