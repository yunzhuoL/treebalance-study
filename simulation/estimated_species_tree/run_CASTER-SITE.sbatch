#!/bin/bash
#SBATCH --job-name=caster-site_run
#SBATCH --output=/fs/cbcb-lab/ekmolloy/yliu1276/base_3000_full_run_scripts/caster-site_%j.out
#SBATCH --error=/fs/cbcb-lab/ekmolloy/yliu1276/base_3000_full_run_scripts/caster-site_%j.err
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

module add Python3/3.9.16

export PYTHONUNBUFFERED=1

/usr/bin/time -v srun --cpu-bind=cores --mem-bind=local python3 /fs/cbcb-lab/ekmolloy/yliu1276/base_3000_full_run_scripts/run_CASTER-SITE.py