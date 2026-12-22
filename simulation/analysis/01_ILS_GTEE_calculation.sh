#!/bin/bash
set -e
# ILS and GTEE calculation is done before changing the folder structure
# 1. ILS calculation
Rscript ILS_calculation_3000.r

# 2. GTEE calculation
Rscript calculate_gtee.r