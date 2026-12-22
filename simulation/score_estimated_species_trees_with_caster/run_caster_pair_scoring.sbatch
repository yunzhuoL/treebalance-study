#!/bin/bash
#SBATCH --job-name=caster-pair_scoring
#SBATCH --output=/fs/cbcb-lab/ekmolloy/yliu1276/caster_scoring/caster-pair-scoring_%j.out
#SBATCH --error=/fs/cbcb-lab/ekmolloy/yliu1276/caster_scoring/caster-pair-scoring_%j.err
#SBATCH --time=0-10:00:00
#SBATCH --account=cbcb
#SBATCH --partition=cbcb
#SBATCH --qos=highmem
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=120G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yliu1276@umd.edu
#SBATCH --no-requeue
#SBATCH --signal=B:USR1@120
#SBATCH --open-mode=append

SCRIPT=/fs/cbcb-lab/ekmolloy/yliu1276/caster_scoring/run_caster_pair_scoring.py
BASE_DIR=/fs/cbcb-lab/ekmolloy/yliu1276/3000_full_seq_data/
CASTER_BIN=/fs/cbcb-lab/ekmolloy/yliu1276/ASTER/bin/caster-pair

WORKERS=8
THREADS=4


module add Python3/3.9.16
export PYTHONUNBUFFERED=1

/usr/bin/time -v srun --cpu-bind=cores --mem-bind=local python3 "$SCRIPT" \
    --base-dir "$BASE_DIR" \
    --caster-bin "$CASTER_BIN" \
    --workers "$WORKERS" \
    --threads "$THREADS" \
    --rounds 1 \
    --subsample 0 
    
