#ifndef MYBCAST_H
#define MYBCAST_H

#include "topo.h"
#include <mpi.h>

//Graph communicator for one network, built with MPI_Graph_create (no reorder,
//so graph rank = world rank and every network runs on the same cores)
MPI_Comm graph_comm_create(const graph_t *g);

//Checks that this rank's tree parent and children are graph neighbors in gcomm
int tree_verify_neighbors(const tree_t *T, MPI_Comm gcomm);

//Broadcast n doubles from T->root. Messages only travel along tree edges,
//which are edges of the network behind gcomm. chunk > 0 splits the message
//into pieces of chunk doubles that are forwarded as soon as they arrive
//(pipelining); chunk = 0 sends the whole message at once
int My_Bcast(double *buf, int n, const tree_t *T, int chunk, MPI_Comm gcomm);

#endif