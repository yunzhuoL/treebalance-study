#!/bin/bash
set -e
cd "$(dirname "$0")"

sbatch run_ASTRAL-IV.sbatch
sbatch run_CASTER-PAIR.sbatch
sbatch run_CASTER-SITE.sbatch
sbatch run_TREE-QMC.sbatch
sbatch run_wASTRAL.sbatch
sbatch run_wTREE-QMC.sbatch
