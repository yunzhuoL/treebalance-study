#!/bin/bash
#SBATCH --job-name=seq_gen
#SBATCH --output=/nfshomes/yliu1276/seq_gen/task_%j.out
#SBATCH --error=/nfshomes/yliu1276/seq_gen/task_%j.err
#SBATCH --time=24:00:00
#SBATCH --account=cbcb
#SBATCH --partition=cbcb
#SBATCH --qos=highmem
#SBATCH --nodelist=cbcb02
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=192G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=yliu1276@umd.edu
#SBATCH --requeue
#SBATCH --signal=B:USR1@120
#SBATCH --open-mode=append

export PERL_LOCAL_LIB_ROOT=/nfshomes/yliu1276/perl5
export PERL_MB_OPT="--install_base /nfshomes/yliu1276/perl5"
export PERL_MM_OPT="INSTALL_BASE=/nfshomes/yliu1276/perl5"
export PERL5LIB=/nfshomes/yliu1276/perl5/lib/perl5:$PERL5LIB

module add Python3/3.9.16
# Run the script
python3 /nfshomes/yliu1276/seq_gen/seq_gen.py 