//Serial analysis
//Task 1: adjacency and distance matrices of G1, G2, G3, and each graph's
//degree, diameter and average distance
//Task 2: brute-force check that phi is an isomorphism G2 -> G3
//Task 4: broadcast trees from vertex 0 against the round lower bounds

#include "topo.h"
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

static void bfs(const graph_t *g, int src, int *dist) {
    int q[NV];
    int head = 0;
    int tail = 0;
    for (int v = 0; v < NV; v++) {
        dist[v] = -1;
    }
    dist[src] = 0;
    q[tail++] = src;
    while (head < tail) {
        int u = q[head++];
        for (int i = 0; i < g->deg[u]; i++) {
            int v = g->nbr[u][i];
            if (dist[v] < 0) {
                dist[v] = dist[u] + 1;
                q[tail++] = v;
            }
        }
    }
}

//Plays the single-port schedule round by round, separately from the formula in
//tree_build: every node that held the message before round r sends to its next
//child in round r. Returns the number of rounds; when[v] = round v was informed
static int simulate_single_port(const tree_t *T, int *when) {
    int next[NV] = {0};
    int informed = 1;
    int r = 0;
    for (int v = 0; v < NV; v++) {
        when[v] = -1;
    }
    when[T->root] = 0;

    while (informed < NV) {
        r++;
        for (int v = 0; v < NV; v++) {
            if (when[v] >= 0 && when[v] < r && next[v] < T->nchild[v]) {
                when[T->child[v][next[v]++]] = r;
                informed++;
            }
        }
        if (r > NV) {
            return -1;
        }
    }
    return r;
}

static FILE *open_out(const char *dir, const char *name) {
    char path[512];
    snprintf(path, sizeof(path), "%s/%s", dir, name);
    FILE *f = fopen(path, "w");
    if (!f) {
        perror(path);
        exit(1);
    }
    return f;
}

static void write_matrix(const char *dir, const char *name, int m[NV][NV]) {
    FILE *f = open_out(dir, name);
    for (int u = 0; u < NV; u++) {
        for (int v = 0; v < NV; v++) {
            fprintf(f, "%d%c", m[u][v], (v == NV - 1) ? '\n' : ',');
        }
    }
    fclose(f);
}

int main(int argc, char **argv) {
    const char *dir = (argc > 1) ? argv[1] : "results/graphs";
    if (mkdir(dir, 0755) != 0 && errno != EEXIST) {
        perror(dir);
        return 1;
    }

    static int adj[3][NV][NV];
    static int dist[3][NV][NV];
    graph_t g[3];

    FILE *fs = open_out(dir, "summary.csv");
    fprintf(fs, "graph,desc,vertices,edges,degree,diameter,avg_dist_63,avg_dist_64,dist_hist\n");

    printf("Task 1: degree, diameter, average distance\n");
    printf("%-4s %-12s %6s %6s %8s %12s %12s   %s\n", "G", "network", "edges", "degree",
           "diameter", "avg (u!=v)", "avg (all)", "vertices at distance k from 0");

    for (int k = 0; k < 3; k++) {
        graph_build((graph_id_t)k, &g[k]);
        for (int u = 0; u < NV; u++) {
            for (int v = 0; v < NV; v++) {
                adj[k][u][v] = graph_is_edge(&g[k], u, v);
            }
            bfs(&g[k], u, dist[k][u]);
        }

        //Undirected and regular, so the matrix must be symmetric with equal row sums
        int deg = g[k].deg[0];
        int edges = 0;
        int diam = 0;
        long sum = 0;
        for (int u = 0; u < NV; u++) {
            int du = 0;
            for (int v = 0; v < NV; v++) {
                du += adj[k][u][v];
                if (adj[k][u][v] != adj[k][v][u]) {
                    fprintf(stderr, "%s: adjacency not symmetric\n", g[k].name);
                    return 1;
                }
                if (dist[k][u][v] < 0) {
                    fprintf(stderr, "%s: not connected\n", g[k].name);
                    return 1;
                }
                if (dist[k][u][v] > diam) {
                    diam = dist[k][u][v];
                }
                sum += dist[k][u][v];
            }
            if (du != deg) {
                fprintf(stderr, "%s: not regular\n", g[k].name);
                return 1;
            }
            edges += du;
        }
        edges /= 2;

        //Reported value is over ordered pairs u != v; the all-pairs mean is kept for reference
        double avg63 = (double)sum / (NV * (NV - 1));
        double avg64 = (double)sum / (NV * NV);

        int hist[NV] = {0};
        for (int v = 0; v < NV; v++) {
            hist[dist[k][0][v]]++;
        }
        char hs[256] = "";
        for (int d = 0; d <= diam; d++) {
            char buf[16];
            snprintf(buf, sizeof(buf), "%s%d", d ? " " : "", hist[d]);
            strcat(hs, buf);
        }

        printf("%-4s %-12s %6d %6d %8d %12.4f %12.4f   %s\n", g[k].name, g[k].desc,
               edges, deg, diam, avg63, avg64, hs);
        fprintf(fs, "%s,%s,%d,%d,%d,%d,%.6f,%.6f,%s\n", g[k].name, g[k].desc, NV,
                edges, deg, diam, avg63, avg64, hs);

        char name[64];
        snprintf(name, sizeof(name), "%s_adj.csv", g[k].name);
        write_matrix(dir, name, adj[k]);
        snprintf(name, sizeof(name), "%s_dist.csv", g[k].name);
        write_matrix(dir, name, dist[k]);
    }
    fclose(fs);

    //Task 2: phi must be one-to-one, and u ~ v in G2 iff phi(u) ~ phi(v) in G3
    int seen[NV] = {0};
    int bij_err = 0;
    for (int r = 0; r < NV; r++) {
        seen[phi(r)]++;
        if (phi_inv(phi(r)) != r) {
            bij_err++;
        }
    }
    for (int s = 0; s < NV; s++) {
        if (seen[s] != 1) {
            bij_err++;
        }
    }

    //G2 is g[1], G3 is g[2]; distances are checked too, not just edges
    int edge_err = 0;
    int dist_err = 0;
    for (int u = 0; u < NV; u++) {
        for (int v = 0; v < NV; v++) {
            if (adj[1][u][v] != adj[2][phi(u)][phi(v)]) {
                edge_err++;
            }
            if (dist[1][u][v] != dist[2][phi(u)][phi(v)]) {
                dist_err++;
            }
        }
    }
    int iso = (bij_err == 0 && edge_err == 0 && dist_err == 0);

    printf("\nTask 2: phi(a,b,c) = g(a) g(b) g(c), checked over all %d x %d pairs\n", NV, NV);
    printf("bijection errors %d, edge mismatches %d, distance mismatches %d -> %s\n",
           bij_err, edge_err, dist_err, iso ? "G2 and G3 are isomorphic" : "FAIL");

    FILE *fp = open_out(dir, "phi.csv");
    fprintf(fp, "g2_rank,a,b,c,g3_label,g3_bits\n");
    for (int r = 0; r < NV; r++) {
        int s = phi(r);
        char bits[7];
        for (int b = 0; b < 6; b++) {
            bits[b] = ((s >> (5 - b)) & 1) ? '1' : '0';
        }
        bits[6] = '\0';
        fprintf(fp, "%d,%d,%d,%d,%d,%s\n", r, r >> 4, (r >> 2) & 3, r & 3, s, bits);
    }
    fclose(fp);

    //Task 4: lower bound = max(diameter, log2 64 = 6), diameter = eccentricity of 0
    printf("\nTask 4: broadcast trees from vertex 0\n");
    printf("%-4s %-5s %10s %6s %10s %12s %12s\n", "G", "tree", "root sends", "depth",
           "1-port rnds", "simulated", "lower bound");

    FILE *ft = open_out(dir, "trees.csv");
    fprintf(ft, "graph,tree,vertex,parent,level,round_informed,children\n");
    int trees_ok = 1;
    int g1_when[NV];
    for (int k = 0; k < 3; k++) {
        int ecc = 0;
        for (int v = 0; v < NV; v++) {
            if (dist[k][0][v] > ecc) {
                ecc = dist[k][0][v];
            }
        }
        int lb = (ecc > 6) ? ecc : 6;

        //The optimal tree must meet the bound exactly; the chain only has to be valid
        for (int t = 0; t < 2; t++) {
            tree_t T;
            int when[NV];
            tree_build(&g[k], (tree_id_t)t, 0, &T);
            int sim = simulate_single_port(&T, when);
            if (tree_check(&g[k], &T) != 0 || sim != T.rounds ||
                (t == T_OPT && T.rounds != lb)) {
                trees_ok = 0;
            }
            printf("%-4s %-5s %10d %6d %10d %12d %12d\n", g[k].name, tree_name(T.id),
                   T.nchild[0], T.depth, T.rounds, sim, lb);

            for (int v = 0; v < NV; v++) {
                fprintf(ft, "%s,%s,%d,%d,%d,%d,", g[k].name, tree_name(T.id), v,
                        T.parent[v], T.level[v], when[v]);
                for (int i = 0; i < T.nchild[v]; i++) {
                    fprintf(ft, "%s%d", i ? " " : "", T.child[v][i]);
                }
                fprintf(ft, "\n");
            }
            if (k == 0 && t == T_OPT) {
                memcpy(g1_when, when, sizeof(when));
            }
        }
    }
    fclose(ft);
    printf("trees %s\n", trees_ok ? "valid, simulation matches, bounds met" : "FAIL");

    //Round in which each vertex of G1 is informed, laid out as the 8 x 8 torus
    printf("\nG1 single-port schedule, round informed (row = x, column = y):\n");
    for (int x = 0; x < 8; x++) {
        for (int y = 0; y < 8; y++) {
            printf("%3d", g1_when[8 * x + y]);
        }
        printf("\n");
    }

    printf("\nwrote G*_adj.csv, G*_dist.csv, summary.csv, phi.csv and trees.csv to %s/\n", dir);
    return (iso && trees_ok) ? 0 : 1;
}