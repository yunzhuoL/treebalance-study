#!/bin/bash
#SBATCH --job-name=rescore
#SBATCH --output=/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/bio_rescore_check/rescore_bird_caster_pair_%j.out
#SBATCH --error=/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/bio_rescore_check/rescore_bird_caster_pair_%j.err
#SBATCH --time=3-00:00:00
#SBATCH --account=cbcb
#SBATCH --partition=cbcb
#SBATCH --qos=highmem
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=1920G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yliu1276@umd.edu
#SBATCH --no-requeue
#SBATCH --signal=B:USR1@120
#SBATCH --open-mode=append
#SBATCH --exclude=cbcb[26-29]

source ~/miniconda3/etc/profile.d/conda.sh
conda activate rphylo

Rscript /fs/cbcb-lab/ekmolloy/yliu1276/final_bio/bio_rescore_check/estimate_branch_support.R birds caster-pair
