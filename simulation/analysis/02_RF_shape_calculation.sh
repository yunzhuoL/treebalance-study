#!/bin/bash
set -e

# RF and shape calculations for species trees are done after re-organizing folder structure

# 1. RF distance
Rscript species_RF_calculation.r

# 2. Shape calculation
Rscript species_shape_calculation.r