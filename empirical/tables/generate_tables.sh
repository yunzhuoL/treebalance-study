#!/bin/bash
set -e

mkdir -p tex/birds
python3 format_latex_table_no_abayes.py ../csvs/birds_clade_information.csv tex/birds/birds_clade_information.tex
python3 count_clades_with_high_support_no_abayes.py ../csvs/birds_clade_information.csv tex/birds/birds_method_summary.tex

for data in "fish" "plants" "frogs"; do

mkdir -p tex/${data}
python3 format_latex_table.py ../csvs/${data}_clade_information.csv tex/${data}/${data}_clade_information.tex
python3 count_clades_with_high_support.py ../csvs/${data}_clade_information.csv tex/${data}/${data}_method_summary.tex

done

#Wrote tex/birds/birds_clade_information.tex with 112 rows (skipped 567 rows across 81 unanimously supported clades).
#Wrote tex/birds/birds_method_summary.tex with 7 method rows (denominator = 97).
#Wrote tex/fish/fish_clade_information.tex with 189 rows (skipped 490 rows across 70 unanimously supported clades).
#Wrote tex/fish/fish_method_summary.tex with 7 method rows (denominator = 97).
#Wrote tex/plants/plants_clade_information.tex with 210 rows (skipped 469 rows across 67 unanimously supported clades).
#Wrote tex/plants/plants_method_summary.tex with 7 method rows (denominator = 97).
#Wrote tex/frogs/frogs_clade_information.tex with 259 rows (skipped 420 rows across 60 unanimously supported clades).
#Wrote tex/frogs/frogs_method_summary.tex with 7 method rows (denominator = 97).
