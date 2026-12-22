library(ape)
library(phangorn)
library(dplyr)
library(treebalance)
library(ggplot2)

calculate_gene_tree_error <- function(true_trees_dir, estimated_trees_dir) {
  colless_ranges <- c("0.0-0.15", "0.15-0.30", "0.30-0.45", "0.45-0.60", "SimPhy")

  species_tree_errors <- data.frame(
    colless_range = character(),
    species_tree = character(),
    avg_rf_distance = numeric(),
    avg_true_colless = numeric(),
    avg_est_colless = numeric(),
    colless_difference = numeric(),
    num_gene_trees = integer(),
    stringsAsFactors = FALSE
  )

  for (range in colless_ranges) {
    range_path_true <- file.path(true_trees_dir, range)
    range_path_est <- file.path(estimated_trees_dir, range)

    if (!dir.exists(range_path_true) || !dir.exists(range_path_est)) {
      warning(paste("Missing directory for range:", range))
      next
    }

    subfolders <- list.dirs(range_path_true, full.names = FALSE, recursive = FALSE)

    for (subfolder in subfolders) {
      # 2M folder
      inner_folders_true <- list.dirs(file.path(range_path_true, subfolder),
        full.names = FALSE, recursive = FALSE
      )

      for (inner_folder in inner_folders_true) {
        subfolder_path_true <- file.path(range_path_true, subfolder, inner_folder, "1")
        subfolder_path_est <- file.path(range_path_est, subfolder, inner_folder, "1")

        if (!dir.exists(subfolder_path_true) || !dir.exists(subfolder_path_est)) {
          warning(paste(
            "Missing directory for species tree:",
            file.path(subfolder, inner_folder)
          ))
          next
        }

        cat(sprintf("\nProcessing %s/%s/%s\n", range, subfolder, inner_folder))

        true_files <- list.files(subfolder_path_true,
          pattern = "g_trees\\d{4}\\.trees$",
          full.names = TRUE
        )

        total_rf <- 0
        total_true_colless <- 0
        total_est_colless <- 0
        valid_comparisons <- 0

        for (true_file in true_files) {
          tree_num <- as.numeric(gsub(".*g_trees(\\d{4})\\.trees", "\\1", true_file))
          if (tree_num > 3000) next

          # est_file <- file.path(subfolder_path_est,
          #                      sprintf("%03d.fas.treefile", tree_num))
          est_file <- file.path(
            subfolder_path_est,
            sprintf("%04d_TRUE.phy.treefile", tree_num)
          )

          if (file.exists(est_file)) {
            tryCatch(
              {
                true_tree <- read.tree(true_file)
                est_tree <- read.tree(est_file)
                est_tree$node.label <- NULL

                if (grepl("s_tree", subfolder_path_true)) {
                  # Root gene trees
                  true_tree <- root(true_tree, outgroup = "0_0_0", resolve.root = TRUE)
                  est_tree <- root(est_tree, outgroup = "0_0_0", resolve.root = TRUE)
                } else {
                  true_tree <- root(true_tree, outgroup = "t0_0_0", resolve.root = TRUE)
                  est_tree <- root(est_tree, outgroup = "t0_0_0", resolve.root = TRUE)
                }

                if (!is.binary(true_tree)) {
                  cat("\nNon-binary tree detected:")
                  cat("\nTrue tree file:", true_file)
                  cat("\nIn folder:", subfolder_path_true)
                  cat("\nTree number:", tree_num, "\n")
                  next # Skip this tree
                }
                if (!is.binary(est_tree)) {
                  cat("\nNon-binary tree detected:")
                  cat("\nEstimated tree file:", est_file)
                  cat("\nIn folder:", subfolder_path_est)
                  cat("\nTree number:", tree_num, "\n")
                  next # Skip this tree
                }
                # check if labels match
                if (!all(sort(true_tree$tip.label) == sort(est_tree$tip.label))) {
                  warning(paste("Leaf labels don't match for gene tree", tree_num))
                  next
                }

                rf_dist <- RF.dist(true_tree, est_tree)

                n_leaves <- length(true_tree$tip.label)
                max_rf <- 2 * (n_leaves - 3)
                norm_rf <- rf_dist / max_rf

                true_colless <- collessI(true_tree, method = "corrected")
                est_colless <- collessI(est_tree, method = "corrected")

                total_rf <- total_rf + norm_rf
                total_true_colless <- total_true_colless + true_colless
                total_est_colless <- total_est_colless + est_colless
                valid_comparisons <- valid_comparisons + 1
              },
              error = function(e) {
                warning(paste("Error processing gene tree", tree_num, ":", e$message))
              }
            )
          } else {
            warning(paste("Missing estimated gene tree file:", est_file))
          }
        }

        if (valid_comparisons > 0) {
          avg_error <- total_rf / valid_comparisons
          avg_true_colless <- total_true_colless / valid_comparisons
          avg_est_colless <- total_est_colless / valid_comparisons
          colless_diff <- avg_est_colless - avg_true_colless

          species_tree_errors <- rbind(species_tree_errors, data.frame(
            colless_range = range,
            species_tree = file.path(subfolder, inner_folder),
            avg_rf_distance = avg_error,
            avg_true_colless = avg_true_colless,
            avg_est_colless = avg_est_colless,
            colless_difference = colless_diff,
            num_gene_trees = valid_comparisons
          ))

          cat(sprintf("Average RF distance: %.4f\n", avg_error))
          cat(sprintf("Average true Colless: %.4f\n", avg_true_colless))
          cat(sprintf("Average estimated Colless: %.4f\n", avg_est_colless))
          cat(sprintf("Colless difference: %.4f\n", colless_diff))
          cat(sprintf("Number of gene trees: %d\n", valid_comparisons))
        }
      }
    }
  }

  return(species_tree_errors)
}

true_trees_dir <- "/Users/benny/Documents/Lab/TreeBalance/Final/5.22/trees_with_outgroup_filtered_random" # true gene trees folder
estimated_trees_dir <- "/Users/benny/Documents/Lab/TreeBalance/7.11/Simulation/estimated_gene_trees/125bp" # iqtree2 result folder

results <- calculate_gene_tree_error(true_trees_dir, estimated_trees_dir)
results_sorted <- results %>%
  arrange(colless_range, species_tree)
results_sorted$colless_range <- factor(results_sorted$colless_range,
  levels = c("SimPhy", "0.0-0.15", "0.15-0.30", "0.30-0.45", "0.45-0.60")
)

print(results_sorted)
max_y <- max(results_sorted$avg_rf_distance, na.rm = TRUE)
write.csv(results_sorted, "/Users/benny/Documents/Lab/TreeBalance/Final/5.22/plots/filtered_random/gene_tree_estimation_error.csv", row.names = FALSE)
