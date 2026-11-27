#include "mybcast.h"
#include "topo.h"

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CSV_HEADER "label,P,N,bytes,method,graph,tree,rep,t_max,t_avg,errors"

typedef struct {
    int N;
    int reps;
    const char *label;
    const char *csv;
} args_t;

typedef struct {
    int mpi;             //1 = MPI_Bcast on MPI_COMM_WORLD
    int graph;
    tree_id_t tree;
} variant_t;

static int parse_args(int argc, char **argv, args_t *a) {
    a->N = 0;
    a->reps = 5;
    a->label = "run";
    a->csv = "bcast.csv";

    for (int i = 1; i < argc; i++) {
        const char *s = argv[i];
        int has_val = (i + 1 < argc);
        if (!strcmp(s, "-n") && has_val) {
            a->N = atoi(argv[++i]);
        } else if (!strcmp(s, "-r") && has_val) {
            a->reps = atoi(argv[++i]);
        } else if (!strcmp(s, "-l") && has_val) {
            a->label = argv[++i];
        } else if (!strcmp(s, "-o") && has_val) {
            a->csv = argv[++i];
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
                        const graph_t *g, const tree_t trees[3],
                        const MPI_Comm gcomm[3], FILE *f) {
    int rank;
    int P;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &P);

    const tree_t *T = v->mpi ? NULL : &trees[v->graph];
    int root = v->mpi ? 0 : T->root;
    const char *method = v->mpi ? "MPI_Bcast" : "My_Bcast";
    const char *gname = v->mpi ? "world" : g[v->graph].name;
    const char *tname = v->mpi ? "-" : tree_name(v->tree);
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
            My_Bcast(buf, a->N, T, gcomm[v->graph]);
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
                fprintf(stderr, "ERROR: %ld wrong values (%s %s)\n", err_sum, method, gname);
            }
            if (f) {
                fprintf(f, "%s,%d,%d,%ld,%s,%s,%s,%d,%.9e,%.9e,%ld\n", a->label, P, a->N,
                        (long)a->N * (long)sizeof(double), method, gname, tname, rep,
                        t_max, t_sum / P, err_sum);
                fflush(f);
            }
        }
    }

    if (rank == 0) {
        qsort(tmax, (size_t)a->reps, sizeof(double), cmp_double);
        printf("%-9s %-5s %-5s median %.6e s  min %.6e s\n", method, gname, tname,
               tmax[a->reps / 2], tmax[0]);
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
            fprintf(stderr, "usage: mpirun -np 64 ./bcast -n N [-r reps] [-l label] [-o out.csv]\n");
        }
        MPI_Finalize();
        return 1;
    }

    //Same networks and trees on every rank, root = vertex 0
    graph_t g[3];
    tree_t trees[3];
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
        tree_build(&g[k], T_OPT, 0, &trees[k]);
        if (tree_check(&g[k], &trees[k]) != 0 ||
            tree_verify_neighbors(&trees[k], gcomm[k]) != 0) {
            bad = 1;
        }
    }
    int any_bad;
    MPI_Reduce(&bad, &any_bad, 1, MPI_INT, MPI_MAX, 0, MPI_COMM_WORLD);
    if (rank == 0 && any_bad) {
        fprintf(stderr, "tree or graph communicator check failed\n");
        MPI_Abort(MPI_COMM_WORLD, 4);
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

    for (int k = 0; k < 3; k++) {
        variant_t v = {0, k, T_OPT};
        run_variant(&a, &v, buf, g, trees, gcomm, f);
    }
    variant_t m = {1, 0, T_OPT};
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