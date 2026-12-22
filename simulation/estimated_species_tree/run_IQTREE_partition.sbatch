#!/bin/bash
#SBATCH --job-name=iqtree_run
#SBATCH --output=/fs/cbcb-lab/ekmolloy/yliu1276/base_3000_full_run_scripts/iqtree_partition_1_%j.out
#SBATCH --error=/fs/cbcb-lab/ekmolloy/yliu1276/base_3000_full_run_scripts/iqtree_partition_1_%j.err
#SBATCH --time=2-00:00:00
#SBATCH --account=cbcb
#SBATCH --partition=cbcb
#SBATCH --qos=highmem
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=1024G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yliu1276@umd.edu
#SBATCH --requeue
#SBATCH --signal=B:USR1@120
#SBATCH --open-mode=append

module add gcc/14.2.0
module add Python3/3.9.16

# partition 1 to 5
/usr/bin/time -v srun --cpu-bind=cores --mem-bind=local python3 /fs/cbcb-lab/ekmolloy/yliu1276/base_3000_full_run_scripts/run_IQTREE.py --partition 1 --total-partitions 5