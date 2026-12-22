#!/bin/bash
set -e

# gather the scores
python3 summarize_caster_pair_scores.py --base-dir /fs/cbcb-lab/ekmolloy/yliu1276/3000_full_seq_data/
python3 summarize_caster_site_scores.py --base-dir /fs/cbcb-lab/ekmolloy/yliu1276/3000_full_seq_data/