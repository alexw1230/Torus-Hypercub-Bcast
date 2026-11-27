#include "topo.h"
#include <stdio.h>
#include <string.h>

//Rank layouts
//G1: r = 8x + y,          (x, y) in Z8 x Z8
//G2: r = 16a + 4b + c,    (a, b, c) in Z4^3
//G3: r = the 6-bit label itself

static int mod(int a, int n) {
    return ((a % n) + n) % n;
}

static void add_edge(graph_t *g, int u, int v) {
    g->nbr[u][g->deg[u]++] = v;
}

void graph_build(graph_id_t id, graph_t *g) {
    memset(g, 0, sizeof(*g));
    g->id = id;

    if (id == G_TORUS2D) {
        g->name = "G1";
        g->desc = "8x8 torus";
        for (int x = 0; x < 8; x++) {
            for (int y = 0; y < 8; y++) {
                int r = 8 * x + y;
                add_edge(g, r, 8 * mod(x + 1, 8) + y);
                add_edge(g, r, 8 * mod(x - 1, 8) + y);
                add_edge(g, r, 8 * x + mod(y + 1, 8));
                add_edge(g, r, 8 * x + mod(y - 1, 8));
            }
        }
    } else if (id == G_TORUS3D) {
        g->name = "G2";
        g->desc = "4x4x4 torus";
        for (int a = 0; a < 4; a++) {
            for (int b = 0; b < 4; b++) {
                for (int c = 0; c < 4; c++) {
                    int r = 16 * a + 4 * b + c;
                    add_edge(g, r, 16 * mod(a + 1, 4) + 4 * b + c);
                    add_edge(g, r, 16 * mod(a - 1, 4) + 4 * b + c);
                    add_edge(g, r, 16 * a + 4 * mod(b + 1, 4) + c);
                    add_edge(g, r, 16 * a + 4 * mod(b - 1, 4) + c);
                    add_edge(g, r, 16 * a + 4 * b + mod(c + 1, 4));
                    add_edge(g, r, 16 * a + 4 * b + mod(c - 1, 4));
                }
            }
        }
    } else {
        g->name = "G3";
        g->desc = "6D hypercube";
        for (int r = 0; r < NV; r++) {
            for (int d = 0; d < 6; d++) {
                add_edge(g, r, r ^ (1 << d));
            }
        }
    }
}

int graph_is_edge(const graph_t *g, int u, int v) {
    for (int i = 0; i < g->deg[u]; i++) {
        if (g->nbr[u][i] == v) {
            return 1;
        }
    }
    return 0;
}

//0 -> 00, 1 -> 01, 2 -> 11, 3 -> 10. On 2 bits this map is its own inverse
int gray2(int a) {
    return a ^ (a >> 1);
}

//G2 rank 16a + 4b + c -> G3 label g(a) g(b) g(c)
int phi(int r) {
    int a = (r >> 4) & 3;
    int b = (r >> 2) & 3;
    int c = r & 3;
    return (gray2(a) << 4) | (gray2(b) << 2) | gray2(c);
}

//Decode each 2-bit block back to its Z4 coordinate
int phi_inv(int label) {
    int a = gray2((label >> 4) & 3);
    int b = gray2((label >> 2) & 3);
    int c = gray2(label & 3);
    return 16 * a + 4 * b + c;
}

const char *tree_name(tree_id_t t) {
    return (t == T_OPT) ? "opt" : "chain";
}

//Next hop toward 0 on an n-ring. Offsets up to n/2 go back down, the rest go up
static int ring_parent(int d, int n) {
    if (d <= n / 2) {
        return d - 1;
    }
    return mod(d + 1, n);
}

//Binomial tree on Q6 in labels relative to the root: the parent clears the
//lowest set bit, so the root sends across bit 5 first, then 4, ..., then 0
static int binomial_parent(int w) {
    return w & (w - 1);
}

static int opt_parent(const graph_t *g, int v, int root) {
    if (g->id == G_TORUS2D) {
        int dx = mod((v / 8) - (root / 8), 8);
        int dy = mod((v % 8) - (root % 8), 8);

        //Spread along x around the root's row first, then every column along y
        if (dy != 0) {
            dy = ring_parent(dy, 8);
        } else {
            dx = ring_parent(dx, 8);
        }
        return 8 * mod(root / 8 + dx, 8) + mod(root % 8 + dy, 8);
    }
    if (g->id == G_HYPERCUBE) {
        return binomial_parent(v ^ root) ^ root;
    }

    //G2: the same binomial tree, carried over through phi
    int w = phi(v) ^ phi(root);
    return phi_inv(binomial_parent(w) ^ phi(root));
}

//k-th vertex of a Hamiltonian path that starts at the root
static int chain_vertex(const graph_t *g, int k, int root) {
    if (g->id == G_TORUS2D) {
        //Snake: row x left to right, next row right to left
        int x = k / 8;
        int y = (x % 2 == 0) ? (k % 8) : (7 - k % 8);
        return 8 * mod(root / 8 + x, 8) + mod(root % 8 + y, 8);
    }

    //Reflected Gray code, one bit flips per step; G2 takes it through phi
    int label = k ^ (k >> 1);
    if (g->id == G_HYPERCUBE) {
        return label ^ root;
    }
    return phi_inv(label ^ phi(root));
}

void tree_build(const graph_t *g, tree_id_t t, int root, tree_t *T) {
    memset(T, 0, sizeof(*T));
    T->id = t;
    T->root = root;

    if (t == T_OPT) {
        for (int v = 0; v < NV; v++) {
            T->parent[v] = (v == root) ? -1 : opt_parent(g, v, root);
        }
    } else {
        T->parent[root] = -1;
        for (int k = 1; k < NV; k++) {
            T->parent[chain_vertex(g, k, root)] = chain_vertex(g, k - 1, root);
        }
    }
    for (int v = 0; v < NV; v++) {
        int p = T->parent[v];
        if (p >= 0) {
            T->child[p][T->nchild[p]++] = v;
        }
    }

    //BFS order from the root gives every level
    int order[NV];
    int head = 0;
    int tail = 0;
    order[tail++] = root;
    T->level[root] = 0;
    while (head < tail) {
        int v = order[head++];
        for (int i = 0; i < T->nchild[v]; i++) {
            int c = T->child[v][i];
            T->level[c] = T->level[v] + 1;
            if (T->level[c] > T->depth) {
                T->depth = T->level[c];
            }
            order[tail++] = c;
        }
    }

    //Single-port: a node sends to one child per round, so it serves the child
    //with the slowest subtree first. Then, with children in that order,
    //  time(v) = max_i (i + time(c_i)),  i = 1, 2, ...,  time(leaf) = 0
    int time[NV];
    for (int k = tail - 1; k >= 0; k--) {
        int v = order[k];
        int n = T->nchild[v];
        int *c = T->child[v];

        //Insertion sort, slowest subtree first, ties by rank
        for (int i = 1; i < n; i++) {
            int x = c[i];
            int j = i - 1;
            while (j >= 0 && (time[c[j]] < time[x] ||
                              (time[c[j]] == time[x] && c[j] > x))) {
                c[j + 1] = c[j];
                j--;
            }
            c[j + 1] = x;
        }

        time[v] = 0;
        for (int i = 0; i < n; i++) {
            if (i + 1 + time[c[i]] > time[v]) {
                time[v] = i + 1 + time[c[i]];
            }
        }
    }
    T->rounds = time[root];
}

//0 if every tree edge is a graph edge and the tree spans all 64 vertices
int tree_check(const graph_t *g, const tree_t *T) {
    for (int v = 0; v < NV; v++) {
        int p = T->parent[v];
        if (v == T->root) {
            if (p != -1) {
                return 1;
            }
            continue;
        }
        if (p < 0 || p >= NV || !graph_is_edge(g, p, v)) {
            fprintf(stderr, "%s %s tree: %d -> %d is not an edge\n",
                    g->name, tree_name(T->id), p, v);
            return 1;
        }
    }

    //Walk every vertex up to the root, which also rules out cycles
    for (int v = 0; v < NV; v++) {
        int u = v;
        int steps = 0;
        while (u != T->root && steps <= NV) {
            u = T->parent[u];
            steps++;
        }
        if (u != T->root) {
            return 1;
        }
    }
    return 0;
}