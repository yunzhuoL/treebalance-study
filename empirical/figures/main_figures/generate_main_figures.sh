#!/bin/bash
set -e
mkdir -p svg

Rscript plot_colless_pct.R
Rscript plot_rf.R