#include "topo.h"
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
