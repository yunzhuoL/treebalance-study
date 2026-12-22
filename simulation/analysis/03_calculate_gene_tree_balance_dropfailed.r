library(ape)
library(treebalance)
library(dplyr)

base_path <- "/fs/cbcb-lab/ekmolloy/yliu1276/3000_full_seq_data"

output_csv <- file.path("..", "csvs", "main_result", "base", "base_gene_tree_balance_dropfailed_raw.csv")
# output_skipped_csv <- file.path("..", "csvs", "main_result", "base", "base_gene_tree_balance_dropfailed_skipped_loci.csv")

bin_map <- list(
  "model.yule"                       = "SB",
  "model.fordalpha-colless-bin-0.15" = "B",
  "model.fordalpha-colless-bin-0.30" = "I",
  "model.fordalpha-colless-bin-0.45" = "HI",
  "model.fordalpha-colless-bin-0.60" = "EI"
)

shape_calc <- function(tree, tree_desc = "") {
  if (!is.binary(tree)) {
    stop("Non-binary tree encountered: ", tree_desc,
         " (collessI requires a fully resolved binary tree)")
  }
  collessI(tree, method = "corrected")
}

reroot_and_drop <- function(tree, outgroup_label, tree_desc = "") {
  if (!(outgroup_label %in% tree$tip.label)) {
    stop("Outgroup '", outgroup_label, "' not found in tree: ", tree_desc,
         " (tips: ", paste(head(tree$tip.label, 5), collapse = ", "), " ...)")
  }
  tree <- root(tree, outgroup = outgroup_label, resolve.root = TRUE)
  tree <- drop.tip(tree, outgroup_label)
  tree
}

is_ingroup_monophyletic <- function(tree, outgroup_label, tree_desc = "") {
  if (!(outgroup_label %in% tree$tip.label)) {
    stop("Outgroup '", outgroup_label, "' not found in tree: ", tree_desc)
  }
  ingroup <- setdiff(tree$tip.label, outgroup_label)
  isTRUE(is.monophyletic(tree, ingroup))
}

gene_tree_outgroup <- function(model_name) {
  if (grepl("model\\.yule", model_name)) "0_0_0" else "t0_0_0"
}
species_tree_outgroup <- function(model_name) {
  if (grepl("model\\.yule", model_name)) "0" else "t0"
}

read_trees_as_list <- function(path) {
  trees <- read.tree(path)
  if (inherits(trees, "phylo")) {
    trees <- list(trees)
  } else {
    trees <- unclass(trees) 
  }
  trees
}

find_single_tree_file <- function(dir_path) {
  if (!dir.exists(dir_path)) {
    stop("Directory not found: ", dir_path)
  }
  files <- list.files(dir_path, full.names = TRUE)
  files <- files[!file.info(files)$isdir]
  if (length(files) == 0) {
    stop("No file found in: ", dir_path)
  }
  files[1]
}

paired_gene_tree_ccis <- function(true_path, est_path, outgroup_label) {
  true_trees <- read_trees_as_list(true_path)
  est_trees  <- read_trees_as_list(est_path)

  if (length(true_trees) != length(est_trees)) {
    stop("True/estimated gene tree counts differ (",
         length(true_trees), " vs ", length(est_trees),
         ") -- cannot pair by locus. Files:\n  ", true_path, "\n  ", est_path)
  }

  n_total <- length(true_trees)
  true_ccis <- numeric(0)
  est_ccis  <- numeric(0)
  dropped_indices <- integer(0)

  for (i in seq_len(n_total)) {
    true_tr <- true_trees[[i]]

    mono <- is_ingroup_monophyletic(
      true_tr, outgroup_label,
      tree_desc = paste0(basename(true_path), " line ", i)
    )
    if (!mono) {
      dropped_indices <- c(dropped_indices, i)
      next
    }

    true_rooted <- reroot_and_drop(
      true_tr, outgroup_label,
      tree_desc = paste0(basename(true_path), " line ", i)
    )
    est_rooted <- reroot_and_drop(
      est_trees[[i]], outgroup_label,
      tree_desc = paste0(basename(est_path), " line ", i)
    )

    true_ccis <- c(true_ccis, shape_calc(true_rooted,
                   tree_desc = paste0(basename(true_path), " line ", i)))
    est_ccis  <- c(est_ccis,  shape_calc(est_rooted,
                   tree_desc = paste0(basename(est_path), " line ", i)))
  }

  list(
    n_total         = n_total,
    n_kept          = length(true_ccis),
    n_dropped       = length(dropped_indices),
    dropped_indices = dropped_indices,
    mean_true       = mean(true_ccis, na.rm = TRUE),
    mean_est        = mean(est_ccis, na.rm = TRUE)
  )
}

discover_balance_data <- function(base_path) {
  model_folders <- list.dirs(base_path, full.names = TRUE, recursive = FALSE)
  model_folders <- model_folders[basename(model_folders) %in% names(bin_map)]

  cat("Found", length(model_folders), "model folders:\n")
  for (folder in model_folders) cat("  ", basename(folder), "\n")
  cat("\n")

  results <- list()
  idx <- 1
  skipped <- list()
  sidx <- 1

  for (model_folder in model_folders) {
    model_name <- basename(model_folder)
    bin_label  <- bin_map[[model_name]]
    gt_out     <- gene_tree_outgroup(model_name)
    sp_out     <- species_tree_outgroup(model_name)

    cat("=== Model:", model_name, "( bin", bin_label, ") ===\n")

    replicate_dirs <- list.dirs(model_folder, full.names = TRUE, recursive = FALSE)
    replicate_dirs <- replicate_dirs[grepl("^[0-9]+$", basename(replicate_dirs))]

    for (rep_dir in replicate_dirs) {
      replicate <- basename(rep_dir)

      sp_file <- find_single_tree_file(file.path(rep_dir, "true-species-tree"))
      sp_tree <- read.tree(sp_file)
      sp_tree <- reroot_and_drop(sp_tree, sp_out, tree_desc = sp_file)
      species_cci <- shape_calc(sp_tree, tree_desc = sp_file)

      true_gt_file <- find_single_tree_file(file.path(rep_dir, "true-gene-trees"))
      est_gt_file  <- find_single_tree_file(file.path(rep_dir, "estimated-gene-trees"))
      paired <- paired_gene_tree_ccis(true_gt_file, est_gt_file, gt_out)

      cat(sprintf("  Replicate %s | loci: %d | dropped: %d (%.2f%%) | kept: %d\n",
                  replicate, paired$n_total, paired$n_dropped,
                  100 * paired$n_dropped / paired$n_total, paired$n_kept))

      if (paired$n_dropped > 0) {
        skipped[[sidx]] <- data.frame(
          model_condition = model_name,
          bin             = bin_label,
          replicate       = replicate,
          gene_tree_index = paired$dropped_indices,
          true_gene_tree_file = true_gt_file,
          stringsAsFactors = FALSE
        )
        sidx <- sidx + 1
      }

      results[[idx]] <- data.frame(
        model_condition    = model_name,
        bin                = bin_label,
        replicate          = replicate,
        n_total_loci       = paired$n_total,
        n_dropped_loci     = paired$n_dropped,
        frac_dropped       = paired$n_dropped / paired$n_total,
        n_true_gene_trees  = paired$n_kept,
        mean_true_gene_cci = paired$mean_true,
        n_est_gene_trees   = paired$n_kept,
        mean_est_gene_cci  = paired$mean_est,
        species_cci        = species_cci,
        delta_true         = paired$mean_true - species_cci,
        delta_est          = paired$mean_est - species_cci,
        delta_est_true     = paired$mean_est - paired$mean_true,
        stringsAsFactors   = FALSE
      )
      idx <- idx + 1
    }
    cat("\n")
  }

  if (length(results) == 0) {
    stop("No replicate data found. Check base_path: ", base_path)
  }

  list(
    balance = do.call(rbind, results),
    skipped = if (length(skipped) > 0) do.call(rbind, skipped) else
      data.frame(model_condition = character(0), bin = character(0),
                 replicate = character(0), gene_tree_index = integer(0),
                 true_gene_tree_file = character(0), stringsAsFactors = FALSE)
  )
}

cat("=== RUNNING GENE TREE BALANCE ANALYSIS (drop failed loci) ===\n")
cat("Base path:", normalizePath(base_path, mustWork = FALSE), "\n\n")

discovered <- discover_balance_data(base_path)
balance_data <- discovered$balance
skipped_data <- discovered$skipped

cat("Processed", nrow(balance_data), "replicates.\n")
cat("\nReplicate counts by bin:\n")
print(table(balance_data$bin))

cat("\nDropped-loci summary by bin (mean over replicates):\n")
drop_summary <- balance_data %>%
  group_by(bin) %>%
  summarise(
    mean_dropped_per_rep = mean(n_dropped_loci),
    mean_frac_dropped    = mean(frac_dropped),
    .groups = "drop"
  )
print(drop_summary)

dir.create(dirname(output_csv), showWarnings = FALSE, recursive = TRUE)
write.csv(balance_data, file = output_csv, row.names = FALSE)
cat("\nRaw per-replicate data (failed loci dropped) saved to:", output_csv, "\n")

# write.csv(skipped_data, file = output_skipped_csv, row.names = FALSE)
# cat("Skipped-loci list (", nrow(skipped_data),
#     "dropped gene trees) saved to:", output_skipped_csv, "\n")
