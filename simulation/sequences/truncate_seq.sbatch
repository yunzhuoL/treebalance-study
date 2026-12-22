#!/bin/bash
#SBATCH --job-name=truncate_125bp
#SBATCH --output=/fs/cbcb-lab/ekmolloy/yliu1276/125bp_%j.out
#SBATCH --error=/fs/cbcb-lab/ekmolloy/yliu1276/125bp_%j.err
#SBATCH --time=12:00:00
#SBATCH --account=cbcb
#SBATCH --partition=cbcb
#SBATCH --qos=medium
#SBATCH --nodelist=cbcb14
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yliu1276@umd.edu
#SBATCH --requeue
#SBATCH --signal=B:USR1@120
#SBATCH --open-mode=append

module add Python3/3.9.16

export PYTHONPATH=$HOME/.local/lib/python3.9/site-packages:$PYTHONPATH
export PATH=$HOME/.local/bin:$PATH

export PYTHONUNBUFFERED=1

srun --cpu-bind=cores --mem-bind=local python3 /fs/cbcb-lab/ekmolloy/yliu1276/truncate_seq.py