#!/bin/bash
#SBATCH --job-name=iqtree_abayes
#SBATCH --output=/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/bird10k/iqtree_abayes_%j.out
#SBATCH --error=/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/bird10k/iqtree_abayes_%j.err
#SBATCH --time=2-00:00:00
#SBATCH --account=cbcb
#SBATCH --partition=cbcb
#SBATCH --qos=highmem
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=256G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yliu1276@umd.edu
#SBATCH --requeue
#SBATCH --signal=B:USR1@120
#SBATCH --open-mode=append

module add Python3/3.9.16

export PYTHONUNBUFFERED=1

srun --cpu-bind=cores --mem-bind=local python3 /fs/cbcb-lab/ekmolloy/yliu1276/final_bio/bird10k/02_run_iqtree.py
