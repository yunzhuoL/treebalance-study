#!/bin/bash
set -e

# 1. simulate sequences
sbatch seq_gen.sbatch

# (optional) 2. truncate sequences
sbatch truncate_seq.sbatch
