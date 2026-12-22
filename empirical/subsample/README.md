This directory contains scripts used to subsample empirical datasets to 100 taxa.

**1)** Subsampling bird dataset
```
cd subsampling
bash birds/subsample_birds.sh
```

**2)** Subsampling fish dataset
```
bash fish/subsample_fish.sh
```

**3)** Subsampling frogs dataset
```
bash frogs/subsample_frogs.sh
```

**4)** Subsampling butterflies dataset
```
bash lepi/subsample_lepi.sh
```

**5)** Subsampling plants dataset
```
bash plants/subsample_plants.sh
```

**6)** Compute shape (CCI) for the subsampled trees
```
Rscript compute_cci.R
```
