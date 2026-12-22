#!/bin/bash
set -e

sbatch run_caster_pair_scoring.sbatch
sbatch run_caster_site_scoring.sbatch

