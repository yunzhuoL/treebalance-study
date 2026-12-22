#!/bin/bash
#SBATCH --job-name=caster-site_run
#SBATCH --output=/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/full_run_scripts/plants/caster-site_%j.out
#SBATCH --error=/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/full_run_scripts/plants/caster-site_%j.err
#SBATCH --time=0-12:00:00
#SBATCH --account=cbcb
#SBATCH --partition=cbcb
#SBATCH --qos=highmem
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=1024G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yliu1276@umd.edu
#SBATCH --no-requeue
#SBATCH --signal=B:USR1@120
#SBATCH --open-mode=append

module add Python3/3.9.16

export PYTHONUNBUFFERED=1

/usr/bin/time -v srun --cpu-bind=cores --mem-bind=local python3 /fs/cbcb-lab/ekmolloy/yliu1276/final_bio/full_run_scripts/plants/run_CASTER-SITE.py