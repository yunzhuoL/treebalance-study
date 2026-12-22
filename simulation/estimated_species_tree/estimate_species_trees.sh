#!/bin/bash
set -e

sbatch run_ASTRAL-III.sbatch
sbatch run_ASTRAL-IV.sbatch
sbatch run_CASTER-PAIR.sbatch
sbatch run_CASTER-SITE.sbatch
sbatch run_IQTREE_partition.sbatch
sbatch run_TREE-QMC.sbatch
sbatch run_wASTRAL.sbatch
sbatch run_wTREE-QMC.sbatch
