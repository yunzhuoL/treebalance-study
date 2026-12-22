#!/usr/bin/env Rscript
suppressPackageStartupMessages({ library(ape); library(phangorn) })

.get_script_dir <- function() {
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) return(dirname(normalizePath(f)))
  if (!is.null(sys.frames()[[1]]$ofile)) return(dirname(normalizePath(sys.frames()[[1]]$ofile)))
  getwd()
}
source(file.path(.get_script_dir(), "00_config.R"))

results <- data.frame(dataset = character(), method = character(), n_tips = integer(),
                      rf_dist = numeric(), max_rf = numeric(), norm_rf = numeric(),
                      stringsAsFactors = FALSE)

for (ds_name in DATASET_NAMES) {
  cat("\n===", ds_name, "===\n")
  rooted_dir <- file.path(RESULTS_BASE, ds_name, TREE_SUBDIR)
  ref_file <- file.path(rooted_dir, "reference.topology.rooted.tree")
  if (!file.exists(ref_file)) { cat("  no reference tree, skipping\n"); next }
  sp_tree <- read.tree(ref_file)

  for (method in METHODS) {
    tree_file <- file.path(rooted_dir, paste0(method, ".topology.rooted.tree"))
    if (!file.exists(tree_file)) { cat("  ", method, "- not found, skipping\n"); next }
    est_tree <- tryCatch(read.tree(tree_file), error = function(e) NULL)
    if (is.null(est_tree)) { cat("  ", method, "- unreadable, skipping\n"); next }
    if (!setequal(sp_tree$tip.label, est_tree$tip.label)) {
      cat("  ", method, "- leaf set differs, skipping\n"); next
    }

    n_tips <- length(sp_tree$tip.label)
    rf     <- RF.dist(sp_tree, est_tree, normalize = FALSE)
    max_rf <- 2 * (n_tips - 3)
    nrf    <- rf / max_rf

    cat(sprintf("  %-14s  RF = %3d / %d  (nRF = %.4f)  [%d tips]\n",
                method, rf, max_rf, nrf, n_tips))

    results <- rbind(results, data.frame(
      dataset = ds_name, method = method, n_tips = n_tips,
      rf_dist = as.integer(rf), max_rf = max_rf, norm_rf = round(nrf, 6),
      stringsAsFactors = FALSE))
  }
}

csv_path <- file.path(OUT_DIR, "rf_comparison.csv")
write.csv(results, csv_path, row.names = FALSE)
cat("\nCSV written to:", csv_path, "\n")
