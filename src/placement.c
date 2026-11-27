#define _GNU_SOURCE
#include "placement.h"
#include <mpi.h>
#include <sched.h>
#include <stdio.h>
#include <string.h>

static int read_int(const char *path) {
    FILE *f = fopen(path, "r");
    int v = -1;
    if (f) {
        if (fscanf(f, "%d", &v) != 1) {
            v = -1;
        }
        fclose(f);
    }
    return v;
}

void placement_gather(placement_t *P) {
    char host[MPI_MAX_PROCESSOR_NAME];
    char name[64];
    int len;
    char path[128];
    int mine[3];

    MPI_Get_processor_name(host, &len);
    memset(name, 0, sizeof(name));
    snprintf(name, sizeof(name), "%.63s", host);

    //Ranks are bound to cores, so the cpu does not move during the run
    mine[0] = sched_getcpu();
    snprintf(path, sizeof(path),
             "/sys/devices/system/cpu/cpu%d/topology/physical_package_id", mine[0]);
    mine[1] = read_int(path);
    snprintf(path, sizeof(path), "/sys/devices/system/cpu/cpu%d/cache/index3/id", mine[0]);
    mine[2] = read_int(path);

    int all[3 * NV];
    MPI_Gather(name, 64, MPI_CHAR, P->host, 64, MPI_CHAR, 0, MPI_COMM_WORLD);
    MPI_Gather(mine, 3, MPI_INT, all, 3, MPI_INT, 0, MPI_COMM_WORLD);

    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    if (rank != 0) {
        return;
    }

    //Number hosts in order of first appearance
    int nhosts = 0;
    for (int r = 0; r < NV; r++) {
        P->cpu[r] = all[3 * r];
        P->socket[r] = all[3 * r + 1];
        P->l3[r] = all[3 * r + 2];
        P->node[r] = -1;
        for (int q = 0; q < r; q++) {
            if (strcmp(P->host[q], P->host[r]) == 0) {
                P->node[r] = P->node[q];
                break;
            }
        }
        if (P->node[r] < 0) {
            P->node[r] = nhosts++;
        }
    }
}

void placement_write(const placement_t *P, const char *path) {
    FILE *f = fopen(path, "w");
    if (!f) {
        perror(path);
        return;
    }
    fprintf(f, "rank,host,node,cpu,socket,l3\n");
    for (int r = 0; r < NV; r++) {
        fprintf(f, "%d,%s,%d,%d,%d,%d\n", r, P->host[r], P->node[r], P->cpu[r],
                P->socket[r], P->l3[r]);
    }
    fclose(f);
}

//0 same L3, 1 cross L3, 2 cross socket, 3 cross node
static int edge_kind(const placement_t *P, int u, int v) {
    if (P->node[u] != P->node[v]) {
        return 3;
    }
    if (P->socket[u] != P->socket[v]) {
        return 2;
    }
    if (P->l3[u] != P->l3[v]) {
        return 1;
    }
    return 0;
}

void placement_classify(const placement_t *P, const tree_t *T, edge_class_t *ec) {
    memset(ec, 0, sizeof(*ec));
    for (int v = 0; v < NV; v++) {
        int p = T->parent[v];
        if (p < 0) {
            continue;
        }
        int k = edge_kind(P, p, v);
        if (k == 0) {
            ec->same_l3++;
        } else if (k == 1) {
            ec->cross_l3++;
        } else if (k == 2) {
            ec->cross_socket++;
        } else {
            ec->cross_node++;
        }

        //Slow hops (cross socket or node) on the path from the root down to v
        int hops = 0;
        for (int u = v; T->parent[u] >= 0; u = T->parent[u]) {
            if (edge_kind(P, T->parent[u], u) >= 2) {
                hops++;
            }
        }
        if (hops > ec->max_slow_hops) {
            ec->max_slow_hops = hops;
        }
    }
}