# Broadcasting on Three 64-Node Networks #

AMS 530 Project 5, Stony Brook Graduate School

Supervisor: Professor Yuefan Deng, AMS Department, Stony Brook University

## Project Description ##
This project compares broadcasting on three 64-node networks: the 8×8 torus, the 4×4×4 torus and the 6D hypercube. It is written in C with MPI and runs on the SeaWulf supercomputer cluster.

I built each network's adjacency and distance matrices, proved that the 4×4×4 torus and the hypercube are the same graph, and wrote `My_Bcast()`, which sends only along the network's edges using `MPI_Graph_create`, `MPI_Isend` and `MPI_Irecv`. I timed it against `MPI_Bcast` for N = 10⁶, 10⁷ and 10⁸ doubles, plus N = 10³ to isolate latency, with all 64 ranks on one node and with 32 ranks on each of two nodes. I also tested pipelining, and measured where every rank physically ran to explain why the two identical networks don't time the same.

## Problem Statement ##
Problem 5.3: Broadcasting on Three 64-Node Networks.

A network is a graph G = (V, E). Consider three networks with |V| = 64:

- $G_1$, the 8 × 8 torus: $V = \mathbb{Z}_8 \times \mathbb{Z}_8$, with $\{u, v\} \in E$ iff $v = u \pm e_k$ for some k.
- $G_2$, the 4 × 4 × 4 torus: $V = \mathbb{Z}_4^3$, with the same rule.
- $G_3$, the 6D hypercube $Q_6$: $V = \{0,1\}^6$, with $\{u, v\} \in E$ iff u and v differ in exactly one bit.

Tasks:

(1) Build the adjacency and distance matrices of all three graphs, and report each graph's degree, diameter and average distance.

(2) A surprise: show that $G_2 \cong G_3$ by writing down an explicit bijection that preserves edges. (Hint: the 4-cycle $\mathbb{Z}_4$ is itself the square $\{0,1\}^2$, via the Gray code 0 → 00, 1 → 01, 2 → 11, 3 → 10.)

(3) Write `My_Bcast()` for each network using only `MPI_Graph_create()`, `MPI_Isend()`, `MPI_Irecv()` and a few supporting functions, and broadcast N doubles from vertex 0. Time it, and time `MPI_Bcast()` on the same cores.

(4) Prove two lower bounds on the number of communication rounds: the diameter, and $\log_2 64 = 6$ when each node sends one message at a time. For large N, split the message into chunks and pipeline them. Does it help?

(5) Since $G_2 \cong G_3$, their timings should match. Do they? If not, explain why (hint: where your ranks sit on the real machine).

## Algorithm Design ##

### Networks ###
Vertex v runs on MPI rank v:

| Network | Vertex | Rank | Neighbors |
| -------- | -------- | -------- | -------- |
| $G_1$ | $(x, y) \in \mathbb{Z}_8^2$ | $8x + y$ | $\pm 1$ in one coordinate |
| $G_2$ | $(a, b, c) \in \mathbb{Z}_4^3$ | $16a + 4b + c$ | $\pm 1$ in one coordinate |
| $G_3$ | $s \in \{0,1\}^6$ | $s$ as a binary number | $s \oplus 2^d,\ d = 0, \dots, 5$ |

The same neighbor lists feed both the analysis and `MPI_Graph_create`, so the two always agree.
- **Graph communicators:** each network gets one with `reorder = 0`, so graph rank equals world rank. All three networks then run on the same cores, and only the communication pattern changes.
- **Distance matrices:** computed by a breadth-first search from every vertex.

### Isomorphism $G_2 \cong G_3$ ###
Each axis of $G_2$ is a ring of 4 points, 0–1–2–3–0. Every point has two neighbors and isn't connected to the point across from it. The 2-bit strings 00, 01, 11, 10 form the same ring if two strings are neighbors when they differ in one bit: 00 is next to 01 and 10, but not 11. The Gray code $g(a) = a \oplus \lfloor a/2 \rfloor$ lines the two rings up:

| a | 0 | 1 | 2 | 3 |
| -------- | -------- | -------- | -------- | -------- |
| g(a) | 00 | 01 | 11 | 10 |

Moving one step around the ring, including the wrap from 3 back to 0, flips exactly one bit, and jumping across it (0 and 2, 1 and 3) flips two. Plain binary doesn't work, since 1 = 01 and 2 = 10 are neighbors on the ring but differ in two bits.

To map all of $G_2$, I Gray-code each coordinate and glue the three codes together into one 6-bit label. I call this map $\varphi$:

$$\varphi(a, b, c) = g(a)\, g(b)\, g(c).$$

For example, $\varphi(3, 1, 2) = 10\,01\,11$, so $G_2$ rank 54 maps to $G_3$ rank 39.

Two vertices are neighbors in $G_2$ when one coordinate moves one step around its ring and the other two stay the same. That flips one bit in that coordinate's block and leaves the other blocks alone, so the labels differ in exactly one bit and are neighbors in $Q_6$. Going the other way, if two labels differ in one bit, that bit sits in one block. The other two coordinates are equal and the changed one moved one step, so the vertices were neighbors in $G_2$. Since the Gray code gives 0–3 four different codes, every vertex gets its own label and all 64 labels are used, so $\varphi$ is a bijection that keeps exactly the same edges. ∎

Distances match too, since both graphs count steps coordinate by coordinate. `graphs.c` checks all 64 × 64 pairs. Just keeping the rank number (G2 rank r → G3 rank r) only keeps 96 of the 192 edges.

### Broadcast Trees and Lower Bounds ###
**Lower bounds.**
- **Diameter (how far the message can travel).** A message crosses one link per round, so after r rounds it has only reached vertices within r hops of vertex 0. The farthest vertex is a diameter away, so no broadcast can finish in fewer rounds than the diameter: 8 on $G_1$, 6 on $G_2$ and $G_3$. This holds even if a node sends to all its neighbors at once.
- **log₂ 64 (how many can hear the message).** If each node sends one message per round, everyone who already has the message can tell at most one new vertex, so the number of informed vertices at most doubles each round: 1, 2, 4, …, 64. Reaching all 64 takes at least 6 rounds on any network.

So $G_1$ needs at least max(8, 6) = 8 rounds, and $G_2$, $G_3$ need at least 6. On $G_1$ distance is the bottleneck; on $G_2$ and $G_3$ both limits bind at once.

**Trees.** Each node sends to the child with the slowest subtree first. Then the single-port finish time is $\text{time}(v) = \max_i (i + \text{time}(c_i))$, and `graphs.c` checks it by simulating the schedule round by round.
- **$G_3$:** a binomial tree. The parent of s is s with its lowest set bit cleared. The root sends across bit 5, then 4, …, then 0, so the informed set doubles every round: 6 rounds.
- **$G_2$:** the same binomial tree mapped through $\varphi$: 6 rounds. Its root sends to 48, 16, 12, 4, 3, 1, while $G_3$'s sends to 32, 16, 8, 4, 2, 1. Since the algorithm is identical, any timing difference in Task 5 comes from the hardware.
- **$G_1$:** spread along x around row 0, then down every column along y. The root serves its longer side of the ring first, so each ring takes 4 rounds: 4 + 4 = 8 rounds.
- **Chain, for pipelining:** a path through all 64 vertices. On $G_1$ it snakes through the rows; on $G_3$ it follows the Gray code $k \oplus \lfloor k/2 \rfloor$; on $G_2$ it is the $G_3$ path mapped through $\varphi^{-1}$.

| Network | Tree | Depth | Single-port rounds | Lower bound |
| -------- | -------- | -------- | -------- | -------- |
| $G_1$ | dimension-ordered | 8 | **8** | max(8, 6) = 8 |
| $G_2$ | binomial through $\varphi$ | 6 | **6** | max(6, 6) = 6 |
| $G_3$ | binomial | 6 | **6** | max(6, 6) = 6 |
| all | chain | 63 | 63 | |

Every optimal tree meets its lower bound exactly.

### My_Bcast ###
Every rank builds the same tree. It receives from its parent with `MPI_Irecv` and sends to its children with `MPI_Isend`. At startup, every tree edge is checked against `MPI_Graph_neighbors()`, so messages provably travel only along network edges.

- **`chunk = 0`:** the whole message goes at once.
- **`chunk = C`:** the message is split into $K = \lceil N/C \rceil$ chunks, and each rank forwards chunk k as soon as it arrives, so every level of the tree works at the same time.
- **The window:** each rank keeps at most 64 chunks running, reusing request slots as they finish. My first version posted all K receives at once, and it hung at about 10⁵ chunks when MPI ran out of shared-memory mappings. Every number in this report comes from the windowed version.

**Model.** I use the standard α–β (latency–bandwidth) model, where sending one message of m doubles takes α + mβ. α is the fixed start-up cost of a message, paid no matter how small it is (latency, in seconds), and β is the time to move one double (the inverse of bandwidth, in seconds per double). R is the number of rounds of the tree, and N, C and K are the message size, chunk size and number of chunks from above.
- **Whole message:** roughly R(α + Nβ), where R is the number of rounds.
- **Chain, pipelined:** $T \approx (62 + K)(\alpha + C\beta) \approx N\beta + 63(\alpha + C\beta)$. This approaches Nβ, the minimum, since every rank must receive all N doubles. The best chunk size is $C^* = \sqrt{N\alpha/62\beta}$.
- **Binomial, pipelined, single-port:** the root still sends every chunk 6 times, so I expected pipelining to help it much less.

### Placement ###
With `-p`, every rank reports its host, the CPU it is bound to, and that CPU's socket and L3 cache. Rank 0 then counts which hardware boundary each tree edge crosses: same L3, a different L3 (CCD) on the same socket, a different socket, or a different node.

### Pseudocode ###

```
build G1, G2, G3; gcomm[G] = MPI_Graph_create(reorder = 0)
tree[G][opt], tree[G][chain] = build_tree(G, root = 0); check edges with MPI_Graph_neighbors

FUNCTION My_Bcast(buf, N, tree, C, gcomm):
    K = ceil(N / C), W = 64
    IF me != root: Irecv chunks 0 .. W-1 from parent
    FOR k = 0, K-1:
        IF me != root: Wait(recv k); IF k + W < K: Irecv chunk k + W
        IF k >= W: Waitall(sends of chunk k - W)
        FOR child in children[me]: Isend(chunk k, child)      //slowest subtree first
    Waitall(sends)

FOR variant in {opt whole, opt pipelined, chain pipelined} x {G1, G2, G3}, then MPI_Bcast:
    FOR rep = warmup, 1..reps:
        zero buf on non-roots; MPI_Barrier(); time the broadcast
        every rank checks all N values; rank 0 records max time and total errors
```

## Repo Structure ##
```
.
├── src/
│   ├── main.c             # Arguments, benchmark loop, correctness check, CSV output
│   ├── mybcast.c          # Graph communicators and My_Bcast()
│   ├── mybcast.h
│   ├── topo.c             # Neighbor rules, Gray code map, broadcast trees
│   ├── topo.h
│   ├── placement.c        # Where each rank runs, tree edges per hardware boundary
│   ├── placement.h
│   └── graphs.c           # Serial: matrices, degree/diameter/avg distance, isomorphism check, rounds
│
├── Make/
│   └── Makefile
├── Python/
│   ├── plot_graphs.py     # Task 1 heatmaps
│   └── plot_results.py    # Timing figures and tables
├── Images/                # Images for README
├── Bash/
│   ├── run.sh             # Main experiment
│   └── chunks.sh          # Chunk-size sweep
│
├── README.md
└── .gitignore
```

## Compilation & Execution ##

> Run from repo root

```
sbatch Bash/run.sh
sbatch Bash/chunks.sh
```

`run.sh` builds on the compute node, runs `graphs` (Tasks 1, 2 and the round counts), and then runs `bcast` for every N in both placements. `chunks.sh` repeats the 1-node runs for N = 10⁷ and 10⁸ with more chunk sizes. The general structure is

```
module load slurm gcc/13.2.0 openmpi/gcc13.2/4.1.6

make -f Make/Makefile

./graphs results/graphs
mpirun -np 64 --bind-to core --map-by core ./bcast -n N -r 5 -l 1node -o bcast.csv
```

| Flag | Meaning |
| -------- | -------- |
| `-n` | Number of doubles N |
| `-r` | Timed repetitions (one untimed warmup is always added) |
| `-c` | Chunk sizes in doubles, default `8192,65536,524288` |
| `-l` | Placement label for the CSV |
| `-o` | Output CSV |
| `-p` | Prefix for the placement files |

Figures and tables: `python Python/plot_graphs.py results/<jobid>/graphs` and `python Python/plot_results.py results/<jobid> results/<jobid>_chunks`.

### Experiment Structure ###

|  |  |
| -------- | -------- |
| Partition | short-96core, 2 nodes, exclusive |
| Node | 2 × AMD EPYC 7643 (48 cores each), 251 GB; each socket has 8 L3 caches (CCDs) of 6 cores |
| Compiler / MPI | GCC 13.2.0 `-O3 -march=native`, OpenMPI 4.1.6, hcoll disabled |
| Placements | `1node`: 64 ranks on one node (ranks 0–47 on socket 0, 48–63 on socket 1); `2node`: 32 ranks per node |
| Chunk sizes | 64 KB, 512 KB and 4 MB; the sweep adds 8, 16 and 32 KB |
| Repetitions | 50 for N = 10³, 10 for 10⁶, 5 for 10⁷ and 10⁸, after one warmup; medians reported |
| Timing | Slowest rank's broadcast time, starting after an `MPI_Barrier` |

## Results ##

### Correctness ###
- All 1,680 timed broadcasts delivered every value to every rank with 0 errors.
- Every tree edge is a network edge, every optimal tree meets its lower bound, and $\varphi$ preserves all 64 × 64 adjacencies and distances.

### Task 1: Degree, Diameter, Average Distance ###

| Network | Edges | Degree | Diameter | Average distance | Vertices at distance 0, 1, 2, … from 0 |
| -------- | -------- | -------- | -------- | -------- | -------- |
| $G_1$, 8×8 torus | 128 | 4 | 8 | 4.0635 | 1 4 8 12 14 12 8 4 1 |
| $G_2$, 4×4×4 torus | 192 | 6 | 6 | 3.0476 | 1 6 15 20 15 6 1 |
| $G_3$, $Q_6$ | 192 | 6 | 6 | 3.0476 | 1 6 15 20 15 6 1 |

These match the closed forms:
- **Degree:** each coordinate adds two neighbors in a torus, and each bit adds one in $Q_6$.
- **Diameter:** a ring $C_n$ has diameter $\lfloor n/2 \rfloor$, and distances add across coordinates, so 4 + 4 = 8 and 2 + 2 + 2 = 6.
- **Average distance:** over the 63 other vertices. Including a vertex's distance to itself, it would be exactly 4 and 3. $G_2$ and $G_3$ match on every row, as Task 2 explains.

![graphs](Images/graphs.png)

Top row: adjacency matrices. Bottom row: distance matrices.

### Task 3: Execution Time ###
`My_Bcast` here uses the optimal tree with the whole message. All times in ms.

| N | Placement | My_Bcast on $G_1$ | My_Bcast on $G_2$ | My_Bcast on $G_3$ | MPI_Bcast |
| -------- | -------- | -------- | -------- | -------- | -------- |
| 10⁶ | 1 node | 12.84 | 9.14 | 8.00 | 9.44 |
| 10⁷ | 1 node | 185.50 | 153.18 | 134.21 | 112.81 |
| 10⁸ | 1 node | 1950.60 | 1589.17 | 1284.99 | 1075.57 |
| 10⁶ | 2 nodes | 8.71 | 7.31 | 7.03 | 6.65 |
| 10⁷ | 2 nodes | 143.48 | 135.10 | 120.28 | 103.91 |
| 10⁸ | 2 nodes | 1526.21 | 1402.22 | 1323.61 | 1076.43 |

**Small messages (N = 10³, not required).** I also ran N = 10³ doubles (8 KB). A message this small makes each round almost pure latency, so the round counts from Task 4 show up directly in the timings. All times in µs.

| Placement | My_Bcast on $G_1$ | My_Bcast on $G_2$ | My_Bcast on $G_3$ | MPI_Bcast |
| -------- | -------- | -------- | -------- | -------- |
| 1 node | 28.0 | 22.5 | 16.1 | 9.1 |
| 2 nodes | 28.5 | 19.2 | 19.2 | 14.5 |

![time](Images/time_vs_n.png)

### Task 4: Pipelining ###
All times in ms, 1 node, N = 10⁸ (800 MB), from the chunk-sweep job (`chunks.sh`).

| Variant | $G_1$ | $G_2$ | $G_3$ |
| -------- | -------- | -------- | -------- |
| opt, whole message | 1861.4 | 1569.5 | 1353.4 |
| opt, 8 KB chunks | 727.6 | 771.2 | 736.8 |
| opt, 64 KB | 779.2 | 1073.3 | 789.0 |
| opt, 4 MB | 846.9 | 865.5 | 823.2 |
| chain, 8 KB | 691.5 | 701.4 | 702.1 |
| chain, 64 KB | 680.5 | 698.8 | 697.4 |
| chain, 4 MB | 809.4 | 841.0 | 836.8 |

![pipeline](Images/pipeline_1node.png)

The full sweep (8, 16, 32, 64, 512 KB and 4 MB) is in the figure, and `Images/pipeline_2node.png` shows the same pattern on two nodes.

Speedup of the best pipelined variant over the whole message and over `MPI_Bcast`. Every ratio uses times from the main run only, so the pipelined and whole-message numbers always come from the same job. The sweep's whole-message times above differ from the Task 3 table by up to 5%, which is normal job-to-job variation (see Run-to-Run Variance).

| N | Placement | $G_1$ | $G_2$ | $G_3$ | vs MPI_Bcast |
| -------- | -------- | -------- | -------- | -------- | -------- |
| 10⁶ | 1 node | 2.32x | 1.88x | 1.48x | 1.94x |
| 10⁷ | 1 node | 2.42x | 2.12x | 1.83x | 1.56x |
| 10⁸ | 1 node | 2.79x | 2.36x | 1.87x | 1.59x |
| 10⁶ | 2 nodes | 1.72x | 1.51x | 1.30x | 1.38x |
| 10⁷ | 2 nodes | 2.14x | 2.01x | 1.82x | 1.57x |
| 10⁸ | 2 nodes | 2.14x | 2.04x | 1.96x | 1.59x |

### Task 5: $G_2$ vs $G_3$ ###
Optimal tree, whole message. "Earlier job" is the same ratio from an independent first run. The N = 10³ rows come from the extra small-message runs.

| Placement | N | $G_2$ / $G_3$ | Earlier job |
| -------- | -------- | -------- | -------- |
| 1 node | 10³ | **1.40** | 1.27 |
| 1 node | 10⁶ | **1.14** | 1.24 |
| 1 node | 10⁷ | **1.14** | 1.08 |
| 1 node | 10⁸ | **1.24** | 1.15 |
| 2 nodes | 10³ | **1.00** | 0.99 |
| 2 nodes | 10⁶ | **1.04** | 0.98 |
| 2 nodes | 10⁷ | **1.12** | 1.10 |
| 2 nodes | 10⁸ | **1.06** | 1.07 |

![g2_vs_g3](Images/g2_vs_g3.png)

Measured optimal-tree edges by the slowest hardware boundary they cross:

| Placement | Network | Same L3 | Cross L3 | Cross socket | Cross node |
| -------- | -------- | -------- | -------- | -------- | -------- |
| 1 node | $G_2$ | 46 | 15 | **2** | 0 |
| 1 node | $G_3$ | 46 | 16 | **1** | 0 |
| 2 nodes | $G_2$ | 46 | 16 | 0 | **1** |
| 2 nodes | $G_3$ | 46 | 16 | 0 | **1** |

## Performance Analysis & Questions ##

### How Does My_Bcast Compare to MPI_Bcast? ###
With the whole message, `My_Bcast` is slower than `MPI_Bcast` in most cases, and the three networks rank by their round counts. The one exception is N = 10⁶ on one node, where $G_2$ (9.14 ms) and $G_3$ (8.00 ms) beat `MPI_Bcast` (9.44 ms). From N = 10⁷ up, `MPI_Bcast` is faster in both placements.
- At N = 10³, $G_1$ (8 rounds, 28.0 µs) is 1.74× slower than $G_3$ (6 rounds, 16.1 µs). That's more than 8/6 = 1.33, because $G_1$'s tree also crosses more L3 and socket boundaries.
- At N = 10⁸, each round is close to one full 800 MB copy (0.21–0.27 s), so $G_1$ takes 1.5× as long as $G_3$.
- At N = 10³, `MPI_Bcast` is 1.8× faster than $G_3$ on one node and 1.3× faster on two. OpenMPI uses its own tuned algorithms and shared-memory paths, while my version pays for a separate `Irecv`/`Isend` per tree edge on a graph communicator.

Pipelined, `My_Bcast` beats `MPI_Bcast` by 1.4–1.9× for every N ≥ 10⁶, in both placements.

### Does Pipelining Help? ###
Yes, for large N. At N = 10⁸ the best pipelined variant is 1.9–2.8× faster than the whole message on one node. With pipelining, every network and both placements finish in about 0.67–0.74 s, so the 8-round torus is no slower than the 6-round networks.

Fitting the chain times to the model gives:
- **Model fit:** α ≈ 0.7 µs and β ≈ 6.5 ns per double, about 1.2 GB/s per hop. It's within 10% at every chunk size except the 20-chunk case at N = 10⁷.
- **Bandwidth limit:** with all 63 hops copying at once, that is about 75 GB/s across the node. The time is close to Nβ, so pipelined broadcasts are limited by copy bandwidth, not by the network's shape.
- **Best chunk size:** the model predicts $C^*$ ≈ 4,000–13,000 doubles (32–100 KB), and the measured best chunks are 8–64 KB.

It doesn't help in two cases:
- **Small N:** at 10³ the whole message is smaller than one chunk.
- **Too few chunks:** with 4 MB chunks at N = 10⁷, the chain has only 20 chunks for its 63 hops, so the pipeline never fills and the time doubles (151 ms vs 72 ms).

My model predicted the wrong thing for the binomial tree. I expected pipelining to barely help, because a single-port root has to send every chunk 6 times. Instead, the pipelined optimal tree comes within about 10% of the chain. OpenMPI's shared-memory transport (UCX with XPMEM) has each receiver copy the data from the sender's buffer itself. So the root's 6 sends are copied by 6 different cores at once, not one after another, and the single-port model is too pessimistic for this machine.

### Do $G_2$ and $G_3$ Match? ###
No. $G_2$ runs the same tree as $G_3$ with renamed vertices, so it sends the same messages in the same rounds. But the vertex names are rank numbers, and with `--map-by core` rank r runs on core r. So which ranks talk to each other decides which hardware boundaries each message crosses.

**One node: $G_2$ is 14–40% slower.** Ranks 48–63 are on socket 1.
- $G_2$'s root sends its first and largest message (the one heading a 32-node subtree) across the sockets to rank 48, and rank 48 sends back across to rank 32. That's 2 socket crossings on the critical path.
- $G_3$'s tree crosses the sockets only once (32 → 48).

**Two nodes: they match for small N.** Ranks 0–31 and 32–63 are on different nodes, all on socket 0.
- The Gray code keeps the top bit of a, so the node boundary is the same bit 5 in both labelings, and each tree crosses between nodes exactly once.
- At N = 10³ and 10⁶ the ratios are 1.00 and 1.04.

I predicted both results from the rank layout before running, and the measured edge counts confirmed them.

**Large N: $G_2$ stays 6–24% slower in both placements,** even on two nodes, where the boundary counts are identical. The most likely cause is the root's first round:
- **$G_2$:** the root sends to ranks 16 and 12, both on cores 12–17, which share one L3 cache (CCD). Two full 800 MB copies compete for that CCD's link to memory.
- **$G_3$:** the root's off-CCD children (32, 16, 8) are on three different CCDs.

This would only matter when copies are large, which matches when the gap appears. It also fits that only $G_2$'s pipelined optimal tree jumps between 0.86 s and 1.4 s from one repetition to the next at N = 10⁸. I did not measure bandwidth per CCD, so this is the likely explanation rather than a proven one.

### Run-to-Run Variance ###
I ran the full experiment twice in independent jobs, and the chunk sweep once more.
- **Whole-message and `MPI_Bcast`:** the code is identical across jobs, and medians differed by up to 1.36×. The largest differences were at N = 10³, where times are only tens of µs.
- **Pipelined variants run in two jobs:** they agreed within 1% on average.
- **Conclusions:** every one held in all jobs. $G_2$ was slower than $G_3$ on one node at every N, the two were within 4% on two nodes for small N (0.98–1.04, so either one can come out ahead), and $G_2$ was 6–12% slower on two nodes for large N. So the report relies on medians and on patterns that repeat across jobs, not on any single number.

### Scalability ###
- Small messages are limited by latency, so the round count decides the time: 8 rounds on $G_1$ vs 6 on $G_2$ and $G_3$.
- Large whole messages cost about one full copy per round, so the round count still decides.
- Pipelined large messages are limited by copy bandwidth, so all three networks perform about the same.
- Where the ranks sit on the hardware (socket, L3 cache, node) matters as much as which network they form.