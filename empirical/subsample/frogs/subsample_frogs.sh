#!/bin/bash
set -e
cd "$(dirname "$0")"

python3 subsample.py

# check rooting step is documented in check_root.txt
