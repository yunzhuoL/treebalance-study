#!/bin/bash
set -e
mkdir -p svg

(cd birds  && Rscript bird_tree_figure.R)
(cd fish   && python3 01_make_fish_taxonomy.py && Rscript 02_fish_tree_figure.R)
(cd frogs  && Rscript frog_tree_figure.R)
(cd plants && Rscript plant_tree_figure.R)