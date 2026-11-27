#include "mybcast.h"
#include "placement.h"
#include "topo.h"

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CSV_HEADER "label,P,N,bytes,method,graph,tree,chunk,nchunks,rep,t_max,t_avg,errors"
#define EDGE_HEADER "label,graph,tree,depth,rounds,same_l3,cross_l3,cross_socket," \
                    "cross_node,max_slow_hops"
#define MAX_CHUNKS 16

typedef struct {
    int N;
    int reps;
    int nchunk;
    int chunks[MAX_CHUNKS];
    const char *label;
    const char *csv;
    const char *place;   //Prefix for placement files, NULL to skip
} args_t;

typedef struct {
    int mpi;             //1 = MPI_Bcast on MPI_COMM_WORLD
    int graph;
    tree_id_t tree;
    int chunk;           //0 = whole message
} variant_t;

static int parse_chunks(const char *s, args_t *a) {
    char tmp[256];
    snprintf(tmp, sizeof(tmp), "%s", s);
    a->nchunk = 0;
    for (char *t = strtok(tmp, ","); t; t = strtok(NULL, ",")) {
        if (a->nchunk == MAX_CHUNKS) {
            return -1;
        }
        a->chunks[a->nchunk++] = atoi(t);
    }
    return 0;
}

static int parse_args(int argc, char **argv, args_t *a) {
    a->N = 0;
    a->reps = 5;
    a->label = "run";
    a->csv = "bcast.csv";
    a->place = NULL;
    parse_chunks("8192,65536,524288", a);

    for (int i = 1; i < argc; i++) {
        const char *s = argv[i];
        int has_val = (i + 1 < argc);
        if (!strcmp(s, "-n") && has_val) {
            a->N = atoi(argv[++i]);
        } else if (!strcmp(s, "-r") && has_val) {
            a->reps = atoi(argv[++i]);
        } else if (!strcmp(s, "-c") && has_val) {
            if (parse_chunks(argv[++i], a) != 0) {
                return -1;
            }
        } else if (!strcmp(s, "-l") && has_val) {
            a->label = argv[++i];
        } else if (!strcmp(s, "-o") && has_val) {
            a->csv = argv[++i];
        } else if (!strcmp(s, "-p") && has_val) {
            a->place = argv[++i];
        } else {
            return -1;
        }
    }
    if (a->N < 1 || a->reps < 1) {
        return -1;
    }
    return 0;
}

static FILE *open_csv(const char *path, const char *header) {
    FILE *f = fopen(path, "a");
    if (!f) {
        perror(path);
        return NULL;
    }
    fseek(f, 0, SEEK_END);
    if (ftell(f) == 0) {
        fprintf(f, "%s\n", header);
    }
    return f;
}

//Exact in double, so receivers can compare with ==
static double pattern(long i) {
    return (double)(i % 4096) + 0.5;
}

static int cmp_double(const void *x, const void *y) {
    double a = *(const double *)x;
    double b = *(const double *)y;
    return (a > b) - (a < b);
}

static void run_variant(const args_t *a, const variant_t *v, double *buf,
                        const graph_t *g, const tree_t trees[3][2],
                        const MPI_Comm gcomm[3], FILE *f) {
    int rank;
    int P;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &P);

    const tree_t *T = v->mpi ? NULL : &trees[v->graph][v->tree];
    int root = v->mpi ? 0 : T->root;
    const char *method = v->mpi ? "MPI_Bcast" : "My_Bcast";
    const char *gname = v->mpi ? "world" : g[v->graph].name;
    const char *tname = v->mpi ? "-" : tree_name(v->tree);
    int chunk = (v->chunk > 0 && v->chunk < a->N) ? v->chunk : 0;
    int nchunks = (chunk > 0) ? (a->N + chunk - 1) / chunk : 1;
    double *tmax = malloc((size_t)a->reps * sizeof(double));

    //rep = -1 is an untimed warmup
    for (int rep = -1; rep < a->reps; rep++) {
        if (rank != root) {
            memset(buf, 0, (size_t)a->N * sizeof(double));
        }

        MPI_Barrier(MPI_COMM_WORLD);
        double t0 = MPI_Wtime();
        if (v->mpi) {
            MPI_Bcast(buf, a->N, MPI_DOUBLE, root, MPI_COMM_WORLD);
        } else {
            My_Bcast(buf, a->N, T, chunk, gcomm[v->graph]);
        }
        double t_local = MPI_Wtime() - t0;

        //Every receiver checks every value, outside the timed region
        long errors = 0;
        if (rank != root) {
            for (long i = 0; i < a->N; i++) {
                if (buf[i] != pattern(i)) {
                    errors++;
                }
            }
        }

        double t_max;
        double t_sum;
        long err_sum;
        MPI_Reduce(&t_local, &t_max, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
        MPI_Reduce(&t_local, &t_sum, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
        MPI_Reduce(&errors, &err_sum, 1, MPI_LONG, MPI_SUM, 0, MPI_COMM_WORLD);

        if (rank == 0 && rep >= 0) {
            tmax[rep] = t_max;
            if (err_sum != 0) {
                fprintf(stderr, "ERROR: %ld wrong values (%s %s %s chunk %d)\n", err_sum,
                        method, gname, tname, chunk);
            }
            if (f) {
                fprintf(f, "%s,%d,%d,%ld,%s,%s,%s,%d,%d,%d,%.9e,%.9e,%ld\n", a->label, P,
                        a->N, (long)a->N * (long)sizeof(double), method, gname, tname,
                        chunk, nchunks, rep, t_max, t_sum / P, err_sum);
                fflush(f);
            }
        }
    }

    if (rank == 0) {
        qsort(tmax, (size_t)a->reps, sizeof(double), cmp_double);
        printf("%-9s %-5s %-5s chunk %-8d median %.6e s  min %.6e s\n", method, gname,
               tname, chunk, tmax[a->reps / 2], tmax[0]);
        fflush(stdout);
    }
    free(tmax);
}

int main(int argc, char **argv) {
    MPI_Init(&argc, &argv);

    int rank;
    int P;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &P);

    args_t a;
    if (parse_args(argc, argv, &a) != 0 || P != NV) {
        if (rank == 0) {
            fprintf(stderr, "usage: mpirun -np 64 ./bcast -n N [-r reps] [-c c1,c2,...] "
                            "[-l label] [-o out.csv] [-p placement_prefix]\n");
        }
        MPI_Finalize();
        return 1;
    }

    //Same networks and trees on every rank, root = vertex 0
    graph_t g[3];
    tree_t trees[3][2];
    MPI_Comm gcomm[3];
    int bad = 0;
    for (int k = 0; k < 3; k++) {
        graph_build((graph_id_t)k, &g[k]);
        gcomm[k] = graph_comm_create(&g[k]);

        int grank;
        MPI_Comm_rank(gcomm[k], &grank);
        if (grank != rank) {
            bad = 1;
        }
        for (int t = 0; t < 2; t++) {
            tree_build(&g[k], (tree_id_t)t, 0, &trees[k][t]);
            if (tree_check(&g[k], &trees[k][t]) != 0 ||
                tree_verify_neighbors(&trees[k][t], gcomm[k]) != 0) {
                bad = 1;
            }
        }
    }
    int any_bad;
    MPI_Reduce(&bad, &any_bad, 1, MPI_INT, MPI_MAX, 0, MPI_COMM_WORLD);
    if (rank == 0 && any_bad) {
        fprintf(stderr, "tree or graph communicator check failed\n");
        MPI_Abort(MPI_COMM_WORLD, 4);
    }

    //Where every rank runs, and which hardware boundaries the tree edges cross (Task 5)
    if (a.place) {
        placement_t pl;
        placement_gather(&pl);
        if (rank == 0) {
            char path[512];
            snprintf(path, sizeof(path), "%s_ranks.csv", a.place);
            placement_write(&pl, path);

            snprintf(path, sizeof(path), "%s_edges.csv", a.place);
            FILE *fe = open_csv(path, EDGE_HEADER);
            for (int k = 0; k < 3; k++) {
                for (int t = 0; t < 2; t++) {
                    edge_class_t ec;
                    placement_classify(&pl, &trees[k][t], &ec);
                    printf("%s %-5s tree edges: same L3 %2d, cross L3 %2d, cross socket %2d, "
                           "cross node %2d, worst path %d slow hops\n",
                           g[k].name, tree_name((tree_id_t)t), ec.same_l3, ec.cross_l3,
                           ec.cross_socket, ec.cross_node, ec.max_slow_hops);
                    if (fe) {
                        fprintf(fe, "%s,%s,%s,%d,%d,%d,%d,%d,%d,%d\n", a.label, g[k].name,
                                tree_name((tree_id_t)t), trees[k][t].depth,
                                trees[k][t].rounds, ec.same_l3, ec.cross_l3,
                                ec.cross_socket, ec.cross_node, ec.max_slow_hops);
                    }
                }
            }
            if (fe) {
                fclose(fe);
            }
        }
    }

    double *buf = malloc((size_t)a.N * sizeof(double));
    if (!buf) {
        fprintf(stderr, "rank %d: cannot allocate %d doubles\n", rank, a.N);
        MPI_Abort(MPI_COMM_WORLD, 2);
    }
    if (rank == 0) {
        for (long i = 0; i < a.N; i++) {
            buf[i] = pattern(i);
        }
    }

    FILE *f = NULL;
    if (rank == 0) {
        f = open_csv(a.csv, CSV_HEADER);
        printf("\n[%s] P = %d, N = %d doubles (%.3f MB), %d reps\n", a.label, P, a.N,
               a.N * 8.0 / 1e6, a.reps);
    }

    //Per network: optimal tree whole, optimal tree pipelined, chain pipelined.
    //Chunks >= N are skipped (they equal the whole message), and so is the
    //unpipelined chain, which is just 63 full sends in a row
    for (int k = 0; k < 3; k++) {
        variant_t v = {0, k, T_OPT, 0};
        run_variant(&a, &v, buf, g, trees, gcomm, f);

        for (int t = 0; t < 2; t++) {
            for (int c = 0; c < a.nchunk; c++) {
                if (a.chunks[c] <= 0 || a.chunks[c] >= a.N) {
                    continue;
                }
                variant_t w = {0, k, (tree_id_t)t, a.chunks[c]};
                run_variant(&a, &w, buf, g, trees, gcomm, f);
            }
        }
    }
    variant_t m = {1, 0, T_OPT, 0};
    run_variant(&a, &m, buf, g, trees, gcomm, f);

    if (f) {
        fclose(f);
    }
    free(buf);
    for (int k = 0; k < 3; k++) {
        MPI_Comm_free(&gcomm[k]);
    }
    MPI_Finalize();
    return 0;
}