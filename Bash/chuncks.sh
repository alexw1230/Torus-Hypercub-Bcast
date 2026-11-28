#!/bin/bash
#SBATCH --job-name=bcast_chunks
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --exclusive
#SBATCH --time=00:45:00
#SBATCH -p short-96core
#SBATCH --output=chunks_%j.out

#Follow-up to run.sh: in the main run the best chunk size was always the smallest
#tested (8192 doubles), so this sweeps smaller chunks to find the actual optimum.
#It also reruns the main run's chunk sizes with the windowed My_Bcast, so all
#pipelined numbers come from the same code. Single node, same placement as 1node

module purge
module load slurm
module load gcc/13.2.0
module load openmpi/gcc13.2/4.1.6

set -euo pipefail

export OMPI_MCA_coll_hcoll_enable=0

cd "$SLURM_SUBMIT_DIR"

make -f Make/Makefile clean && make -f Make/Makefile

RES=results/${SLURM_JOB_ID}_chunks
mkdir -p "$RES"
module list 2>&1 | tee "$RES/env.txt"

ONE="mpirun -np 64 --bind-to core --map-by core"

#1024 to 524288 doubles = 8 KB to 4 MB
for N in 10000000 100000000; do
  $ONE ./bcast -n $N -r 5 -c 1024,2048,4096,8192,65536,524288 -l 1node -o "$RES/chunks.csv"
done

echo "done"