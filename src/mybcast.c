#include "mybcast.h"
#include <stdio.h>
#include <stdlib.h>

#define BCAST_TAG 530

MPI_Comm graph_comm_create(const graph_t *g) {
    int index[NV];
    int edges[NV * MAXDEG];
    int ne = 0;

    //index[v] = total degree of vertices 0..v, edges = all neighbor lists back to back
    for (int v = 0; v < NV; v++) {
        for (int i = 0; i < g->deg[v]; i++) {
            edges[ne++] = g->nbr[v][i];
        }
        index[v] = ne;
    }

    MPI_Comm gcomm;
    MPI_Graph_create(MPI_COMM_WORLD, NV, index, edges, 0, &gcomm);
    return gcomm;
}

static int is_neighbor(const int *nbrs, int count, int v) {
    for (int i = 0; i < count; i++) {
        if (nbrs[i] == v) {
            return 1;
        }
    }
    return 0;
}

int tree_verify_neighbors(const tree_t *T, MPI_Comm gcomm) {
    int me;
    int count;
    int nbrs[MAXDEG];
    MPI_Comm_rank(gcomm, &me);
    MPI_Graph_neighbors_count(gcomm, me, &count);
    if (count > MAXDEG) {
        return 1;
    }
    MPI_Graph_neighbors(gcomm, me, count, nbrs);

    if (T->parent[me] >= 0 && !is_neighbor(nbrs, count, T->parent[me])) {
        return 1;
    }
    for (int i = 0; i < T->nchild[me]; i++) {
        if (!is_neighbor(nbrs, count, T->child[me][i])) {
            return 1;
        }
    }
    return 0;
}

int My_Bcast(double *buf, int n, const tree_t *T, int chunk, MPI_Comm gcomm) {
    int me;
    MPI_Comm_rank(gcomm, &me);

    if (n <= 0) {
        return MPI_SUCCESS;
    }
    if (chunk <= 0 || chunk > n) {
        chunk = n;
    }
    int nchunks = (n + chunk - 1) / chunk;
    int parent = T->parent[me];
    int nc = T->nchild[me];
    const int *kids = T->child[me];

    MPI_Request *rreq = NULL;
    MPI_Request *sreq = NULL;
    if (parent >= 0) {
        rreq = malloc((size_t)nchunks * sizeof(MPI_Request));
    }
    if (nc > 0) {
        sreq = malloc((size_t)nchunks * nc * sizeof(MPI_Request));
    }
    if ((parent >= 0 && !rreq) || (nc > 0 && !sreq)) {
        fprintf(stderr, "rank %d: request allocation failed\n", me);
        MPI_Abort(MPI_COMM_WORLD, 3);
    }

    //Post every receive up front so chunks land directly in buf. Messages from
    //one sender with one tag arrive in order, so chunk k matches receive k
    if (parent >= 0) {
        for (int k = 0; k < nchunks; k++) {
            int off = k * chunk;
            int len = (off + chunk <= n) ? chunk : n - off;
            MPI_Irecv(buf + off, len, MPI_DOUBLE, parent, BCAST_TAG, gcomm, &rreq[k]);
        }
    }

    //Forward chunk k to every child as soon as it has arrived, slowest subtree first
    for (int k = 0; k < nchunks; k++) {
        int off = k * chunk;
        int len = (off + chunk <= n) ? chunk : n - off;
        if (parent >= 0) {
            MPI_Wait(&rreq[k], MPI_STATUS_IGNORE);
        }
        for (int i = 0; i < nc; i++) {
            MPI_Isend(buf + off, len, MPI_DOUBLE, kids[i], BCAST_TAG, gcomm,
                      &sreq[(size_t)k * nc + i]);
        }
    }
    if (nc > 0) {
        MPI_Waitall(nchunks * nc, sreq, MPI_STATUSES_IGNORE);
    }

    free(rreq);
    free(sreq);
    return MPI_SUCCESS;
}