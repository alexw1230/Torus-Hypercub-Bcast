//Task 1 (serial): adjacency and distance matrices of G1, G2, G3, and each
//graph's degree, diameter and average distance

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

    printf("\nwrote G*_adj.csv, G*_dist.csv and summary.csv to %s/\n", dir);
    return 0;
}
