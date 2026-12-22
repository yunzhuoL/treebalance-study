#!/usr/bin/env Rscript
# CCI of the reference and each method tree, and the tree metrics table
suppressPackageStartupMessages({ library(ape); library(treebalance) })

.get_script_dir <- function() {
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) return(dirname(normalizePath(f)))
  if (!is.null(sys.frames()[[1]]$ofile)) return(dirname(normalizePath(sys.frames()[[1]]$ofile)))
  getwd()
}
source(file.path(.get_script_dir(), "00_config.R"))

# stop if a tree is not rooted and binary
corrected_colless <- function(tree, label) {
  if (!is.rooted(tree)) stop(sprintf("%s is not rooted", label))
  if (!is.binary(tree)) stop(sprintf("%s is not binary", label))
  collessI(tree, method = "corrected")
}

values <- data.frame(dataset = character(), method = character(), n_tips = integer(),
                     ref_colless = numeric(), est_colless = numeric(),
                     stringsAsFactors = FALSE)
diffs <- data.frame(dataset = character(), method = character(), n_tips = integer(),
                    colless_diff = numeric(), stringsAsFactors = FALSE)

for (ds_name in DATASET_NAMES) {
  cat("\n===", ds_name, "===\n")
  rooted_dir <- file.path(RESULTS_BASE, ds_name, TREE_SUBDIR)
  ref_file <- file.path(rooted_dir, "reference.topology.rooted.tree")
  if (!file.exists(ref_file)) { cat("  no reference tree, skipping\n"); next }
  sp_tree <- read.tree(ref_file)
  ref_ci  <- corrected_colless(sp_tree, sprintf("%s reference", ds_name))

  for (method in METHODS) {
    tree_file <- file.path(rooted_dir, paste0(method, ".topology.rooted.tree"))
    if (!file.exists(tree_file)) { cat("  ", method, "- not found, skipping\n"); next }
    est_tree <- tryCatch(read.tree(tree_file), error = function(e) NULL)
    if (is.null(est_tree)) { cat("  ", method, "- unreadable, skipping\n"); next }
    if (!setequal(sp_tree$tip.label, est_tree$tip.label)) {
      cat("  ", method, "- leaf set differs, skipping\n"); next
    }

    n_tips  <- length(sp_tree$tip.label)
    est_ci  <- corrected_colless(est_tree, sprintf("%s %s estimated", ds_name, method))
    diff_ci <- est_ci - ref_ci

    cat(sprintf("  %-14s  ref = %.4f  est = %.4f  diff = %+.4f  [%d tips]\n",
                method, ref_ci, est_ci, diff_ci, n_tips))

    values <- rbind(values, data.frame(
      dataset = ds_name, method = method, n_tips = n_tips,
      ref_colless = round(ref_ci, 6), est_colless = round(est_ci, 6),
      stringsAsFactors = FALSE))
    diffs <- rbind(diffs, data.frame(
      dataset = ds_name, method = method, n_tips = n_tips,
      colless_diff = round(diff_ci, 6), stringsAsFactors = FALSE))
  }
}

values_path <- file.path(OUT_DIR, "colless_values.csv")
diff_path   <- file.path(OUT_DIR, "colless_diff.csv")
write.csv(values, values_path, row.names = FALSE)
write.csv(diffs, diff_path, row.names = FALSE)
cat("\nValues CSV:", values_path, "\nDiff CSV:  ", diff_path, "\n")

# table
TABLE_DATASETS <- c("birds", "plants", "frogs", "fish")
TABLE_TREES <- c("reference"   = "Concatenation (Ref)",
                 "tree-qmc"    = "TREE-QMC",
                 "wtree-qmc"   = "weighted TREE-QMC",
                 "astral-iv"   = "ASTRAL-IV",
                 "wastral"     = "weighted ASTRAL-IV",
                 "caster-site" = "CASTER-site",
                 "caster-pair" = "CASTER-pair")

rows <- list()
for (ds_name in intersect(TABLE_DATASETS, DATASET_NAMES)) {
  rooted_dir <- file.path(RESULTS_BASE, ds_name, TREE_SUBDIR)
  for (tree_name in names(TABLE_TREES)) {
    tree_file <- file.path(rooted_dir, paste0(tree_name, ".topology.rooted.tree"))
    if (!file.exists(tree_file)) { cat("  ", ds_name, tree_name, "- not found, skipping\n"); next }
    tree <- read.tree(tree_file)
    rows[[length(rows) + 1]] <- data.frame(
      dataset = ds_name, method = TABLE_TREES[[tree_name]],
      cci = round(corrected_colless(tree, sprintf("%s %s", ds_name, tree_name)), 6),
      sackin = sackinI(tree),
      symmetry_nodes = symNodesI(tree),
      stringsAsFactors = FALSE)
  }
}
table_path <- file.path(OUT_DIR, "tree_shape_table.csv")
write.csv(do.call(rbind, rows), table_path, row.names = FALSE)
cat("Table CSV: ", table_path, "\n")
