#!/bin/bash
#SBATCH --job-name=bcast64
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=64
#SBATCH --exclusive
#SBATCH --time=00:45:00
#SBATCH -p short-96core
#SBATCH --output=bcast_%j.out

module purge
module load slurm
module load gcc/13.2.0
module load openmpi/gcc13.2/4.1.6

set -euo pipefail

#With 2 nodes, mpirun starts its daemon on the second node through srun,
#so stop now if module purge left srun off the PATH
if ! command -v srun > /dev/null; then
  echo "srun not found after module load, check 'module avail slurm'" >&2
  exit 1
fi

export OMPI_MCA_coll_hcoll_enable=0

cd "$SLURM_SUBMIT_DIR"

make -f Make/Makefile clean && make -f Make/Makefile

RES=results/${SLURM_JOB_ID}
mkdir -p "$RES"
echo "hosts: $(scontrol show hostnames "$SLURM_JOB_NODELIST" | tr '\n' ' ')" | tee "$RES/env.txt"
module list 2>&1           | tee -a "$RES/env.txt"
mpicc --version 2>&1       | tee -a "$RES/env.txt"
free -g                    | tee -a "$RES/env.txt"
lscpu                      >        "$RES/lscpu.txt"

#Tasks 1, 2 and the tree round counts (serial)
./graphs "$RES/graphs" | tee "$RES/graphs.txt"

#Two placements of the same 64 ranks (Task 5)
#  1node: all 64 ranks on the first node, in rank order across its cores
#  2node: 32 ranks on each node
ONE="mpirun -np 64 --bind-to core --map-by core"
TWO="mpirun -np 64 --bind-to core --map-by ppr:32:node"

#Small N is the latency (round count) regime and is noisy, so it gets more reps
for N in 1000 1000000 10000000 100000000; do
  case $N in
    1000)    R=50 ;;
    1000000) R=10 ;;
    *)       R=5  ;;
  esac

  #Placement is recorded once, on the first (smallest) run
  PL1=""
  PL2=""
  if [ "$N" = "1000" ]; then
    PL1="-p $RES/place_1node"
    PL2="-p $RES/place_2node"
  fi
  $ONE ./bcast -n $N -r $R -l 1node -o "$RES/bcast.csv" $PL1
  $TWO ./bcast -n $N -r $R -l 2node -o "$RES/bcast.csv" $PL2
done

echo "done"