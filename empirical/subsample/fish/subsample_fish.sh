#!/bin/bash
set -e
cd "$(dirname "$0")"

python3 ncbi_lookup_characoid.py
python3 ncbi_fix_characoid.py

# do manual edits listed in manual_edits.txt
python3 subsample.py

# check rooting step is documented in check_root.txt
