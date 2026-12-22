# Settings shared by steps 01-02 and ../figures/main_figures/. Paths are relative to the analysis folder.
# input trees: ../treefiles/<dataset>/estimated-species-trees/rooted_trees/, rooted in the rescoring step
RESULTS_BASE <- "../treefiles"
TREE_SUBDIR  <- "estimated-species-trees/rooted_trees"

OUT_DIR <- "../csvs"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

METHODS <- c("astral-iv", "wastral",
             "caster-pair", "caster-site",
             "tree-qmc", "wtree-qmc")

# methods shown in the plots
PLOT_METHODS <- c("astral-iv", "wastral",
                  "caster-pair", "caster-site")

METHOD_COLS <- c(
  "astral-iv"   = "#F3BA3E",
  "wastral"     = "#EF7340",
  "caster-pair" = "#A2A3D8",
  "caster-site" = "#8972B3"
)

DATASET_NAMES <- c("birds", "fish", "frogs", "plants")

# datasets to leave out of the plots
PLOT_EXCLUDE  <- character(0)
PLOT_DATASETS <- setdiff(DATASET_NAMES, PLOT_EXCLUDE)
