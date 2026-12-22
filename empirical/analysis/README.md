This folder contains scripts for creating CSVs for empirical dataset results.

**1)** Dataset properties (Table S5, S6), run `01_dataset_properties.py`. Note that this script is hard-coded, change the path as you need.
```
python3 01_dataset_properties.py
```

**2)** Shape and RF differences between concatenation reference tree and estimated trees:
```
bash 02_compute_rf_shape.sh
```

**3)** Branch support analyses:
```
bash 03_run_branch_support_analyses.sh
```
