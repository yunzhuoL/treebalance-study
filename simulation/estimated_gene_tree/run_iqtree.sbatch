#!/bin/bash
#SBATCH --job-name=iqtree_run_1st
#SBATCH --output=/nfshomes/yliu1276/iqtree_gen/first_%j.out
#SBATCH --error=/nfshomes/yliu1276/iqtree_gen/first_%j.err
#SBATCH --time=1-08:00:00
#SBATCH --account=cbcb
#SBATCH --partition=cbcb
#SBATCH --qos=highmem
#SBATCH --nodelist=cbcb02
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
python3 /nfshomes/yliu1276/iqtree_gen/run_iqtree.py