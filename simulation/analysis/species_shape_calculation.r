library(ape)
library(treebalance)
library(dplyr)
library(phangorn)


log_file_path <- "/Users/benny/Documents/Lab/TreeBalance/7.11/Simulation/Final_Jan/result_fig/base/plots/method_shape_difference_boxplot_log.txt"
cat("Script output is being redirected to:", log_file_path, "\n")

log_con <- file(log_file_path, open = "w")
sink(log_con, type = "output")
sink(log_con, type = "message")

shape_calc <- function(tree) {
  if (!is.binary(tree)) {
    cat("failed binary check\n")
  }
  cat(" passed binary check - Calculating shape.\n")
  shape <- collessI(tree, method = "corrected")
  return(shape)
}

reroot_tree <- function(tree, model_folder_name, tree_path) {
  outgroup_tip_label <- NULL
  if (grepl("model\\.yule", model_folder_name)) {
    outgroup_tip_label <- "0"
    tree <- root(tree, outgroup = outgroup_tip_label, resolve.root = TRUE)
    tree <- drop.tip(tree, outgroup_tip_label)
  } else {
    outgroup_tip_label <- "t0"
    tree <- root(tree, outgroup = outgroup_tip_label, resolve.root = TRUE)
    tree <- drop.tip(tree, outgroup_tip_label)
  }
  if (!is.null(outgroup_tip_label)) {
    cat("    Rerooting tree '", tree_path, "' at outgroup '", outgroup_tip_label, "'\n", sep = "")
  }
  return(tree)
}

colless_range_map <- list(
  "model.yule"                           = "SimPhy",
  "model.fordalpha-colless-bin-0.15"     = "0.0-0.15",
  "model.fordalpha-colless-bin-0.30"     = "0.15-0.30",
  "model.fordalpha-colless-bin-0.45"     = "0.30-0.45",
  "model.fordalpha-colless-bin-0.60"     = "0.45-0.60"
)

extract_colless_range <- function(folder_name) {
  range <- colless_range_map[[folder_name]]
  if (is.null(range)) {
    stop("Unknown model folder: ", folder_name)
  }
  return(range)
}

method_file_map <- list(
  "ASTRAL-III"         = "astral-iii.tree",
  "ASTRAL-IV"          = "astral-iv.tree",
  "CASTER-pair"        = "caster-pair.tree",
  "CASTER-site"        = "caster-site.tree",
  "Tree-QMC"           = "tree-qmc.tree",
  "Weighted ASTRAL-IV" = "wastral.tree",
  "Weighted Tree-QMC"  = "wtree-qmc.tree",
  "IQ-TREE"            = "full_seq.treefile" # iqtree_concat.tree in the Dryad data
)

discover_colless_diff_data <- function(base_path) {
  model_folders <- list.dirs(base_path, full.names = TRUE, recursive = FALSE)
  model_folders <- model_folders[grepl("model\\.fordalpha-colless-bin-|model\\.yule", basename(model_folders))]

  cat("Found", length(model_folders), "model folders:\n")
  for (folder in model_folders) cat("  ", basename(folder), "\n")
  cat("\n")

  all_results <- list()
  result_counter <- 1

  for (model_folder in model_folders) {
    model_name <- basename(model_folder)
    colless_range <- extract_colless_range(model_name)

    subdirs <- list.dirs(model_folder, full.names = TRUE, recursive = FALSE)
    subdirs <- subdirs[grepl("^[0-9]+$", basename(subdirs))]

    for (subdir in subdirs) {
      true_tree_dir <- file.path(subdir, "true-species-tree")
      if (!dir.exists(true_tree_dir)) {
        stop("true-species-tree directory not found in: ", subdir)
      }

      true_tree_files <- list.files(true_tree_dir, pattern = "\\.tree$|\\.tre$|\\.newick$", full.names = TRUE)
      if (length(true_tree_files) == 0) {
        stop("No tree file found in true-species-tree directory: ", true_tree_dir)
      }
      true_tree_path <- true_tree_files[1]

      cat("    Processing True species tree:", basename(true_tree_path), "\n")

      file_content <- readLines(true_tree_path, warn = FALSE)
      if (length(file_content) == 0 || all(file_content == "")) {
        stop("True tree file is empty: ", true_tree_path)
      }

      true_tree_object <- read.tree(true_tree_path)
      if (is.null(true_tree_object) || length(true_tree_object$tip.label) == 0) {
        stop("Could not parse true tree from: ", true_tree_path)
      }

      true_tree_object <- reroot_tree(true_tree_object, model_name, true_tree_path)
      true_shape <- shape_calc(true_tree_object)

      estimated_trees_path <- file.path(subdir, "estimated-species-trees")
      if (!dir.exists(estimated_trees_path)) {
        stop("estimated-species-trees directory not found in: ", subdir)
      }

      for (method in names(method_file_map)) {
        filename <- method_file_map[[method]]
        est_tree_file <- file.path(estimated_trees_path, filename)

        if (!file.exists(est_tree_file)) {
          stop("Estimated tree file not found: ", est_tree_file)
        }

        cat("      ", filename, "-> Method:", method, "\n")

        file_content <- readLines(est_tree_file, warn = FALSE)
        if (length(file_content) == 0 || all(file_content == "")) {
          stop("Estimated tree file is empty: ", est_tree_file)
        }

        est_tree <- read.tree(est_tree_file)
        if (is.null(est_tree) || length(est_tree$tip.label) == 0) {
          stop("Could not parse estimated tree from: ", est_tree_file)
        }

        est_tree$tip.label <- sub("_0_0$", "", est_tree$tip.label)
        est_tree <- reroot_tree(est_tree, model_name, est_tree_file)
        est_shape <- shape_calc(est_tree)

        colless_diff <- est_shape - true_shape

        if (!is.na(colless_diff)) {
          all_results[[result_counter]] <- list(
            colless_difference = colless_diff,
            true_colless = true_shape,
            estimated_colless = est_shape,
            inference_method = method,
            colless_range = colless_range
          )
          result_counter <- result_counter + 1
        }
      }
      cat("\n")
    }
    cat("\n")
  }

  if (length(all_results) == 0) {
    stop("No valid tree data found. Check if tree files exist and are not empty.")
  }

  valid_results <- all_results[!sapply(all_results, is.null)]
  if (length(valid_results) == 0) {
    stop("No valid tree comparisons found after filtering.")
  }

  model_data <- do.call(rbind, lapply(valid_results, as.data.frame))
  return(model_data)
}

base_path <- "/Users/benny/Documents/Lab/TreeBalance/7.11/Simulation/Final_Jan/result_fig/base/3000_full_seq_data"

model_data <- discover_colless_diff_data(base_path)

if (is.null(model_data) || nrow(model_data) == 0) {
  stop("No valid data found to plot. Exiting.")
}

cat("Processed", nrow(model_data), "tree comparisons\n")
cat("\nData distribution by Colless range and method:\n")
print(table(model_data$colless_range, model_data$inference_method))

cat("\nOverall Summary Statistics:\n")
cat("Total observations:", nrow(model_data), "\n")
cat("Mean Colless difference:", mean(model_data$colless_difference, na.rm = TRUE), "\n")
cat("Median Colless difference:", median(model_data$colless_difference, na.rm = TRUE), "\n")
cat("Standard deviation:", sd(model_data$colless_difference, na.rm = TRUE), "\n")
cat("Min:", min(model_data$colless_difference, na.rm = TRUE), "\n")
cat("Max:", max(model_data$colless_difference, na.rm = TRUE), "\n")

cat("\nSummary Statistics by Method:\n")
method_summary <- model_data %>%
  group_by(inference_method) %>%
  summarise(
    n = n(),
    mean_diff = mean(colless_difference, na.rm = TRUE),
    median_diff = median(colless_difference, na.rm = TRUE),
    sd_diff = sd(colless_difference, na.rm = TRUE),
    min_diff = min(colless_difference, na.rm = TRUE),
    max_diff = max(colless_difference, na.rm = TRUE),
    q25 = quantile(colless_difference, 0.25, na.rm = TRUE),
    q75 = quantile(colless_difference, 0.75, na.rm = TRUE)
  ) %>%
  arrange(mean_diff)

print(method_summary)

cat("\nSummary Statistics by Colless Range:\n")
range_summary <- model_data %>%
  group_by(colless_range) %>%
  summarise(
    n = n(),
    mean_diff = mean(colless_difference, na.rm = TRUE),
    median_diff = median(colless_difference, na.rm = TRUE),
    sd_diff = sd(colless_difference, na.rm = TRUE),
    min_diff = min(colless_difference, na.rm = TRUE),
    max_diff = max(colless_difference, na.rm = TRUE),
    q25 = quantile(colless_difference, 0.25, na.rm = TRUE),
    q75 = quantile(colless_difference, 0.75, na.rm = TRUE)
  )

print(range_summary)

cat("\nSummary Statistics by Method and Colless Range (Boxplot Data):\n")
boxplot_summary <- model_data %>%
  group_by(inference_method, colless_range) %>%
  summarise(
    n = n(),
    mean_diff = mean(colless_difference, na.rm = TRUE),
    median_diff = median(colless_difference, na.rm = TRUE),
    sd_diff = sd(colless_difference, na.rm = TRUE),
    min_diff = min(colless_difference, na.rm = TRUE),
    max_diff = max(colless_difference, na.rm = TRUE),
    q25 = quantile(colless_difference, 0.25, na.rm = TRUE),
    q75 = quantile(colless_difference, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(colless_range, mean_diff)

print(boxplot_summary)

cat("\n=== INDIVIDUAL COLLESS INDEX SUMMARIES ===\n")

cat("\nOverall Summary of True Colless Index Values:\n")
cat("Total observations:", nrow(model_data), "\n")
cat("Mean true Colless:", mean(model_data$true_colless, na.rm = TRUE), "\n")
cat("Median true Colless:", median(model_data$true_colless, na.rm = TRUE), "\n")
cat("Standard deviation:", sd(model_data$true_colless, na.rm = TRUE), "\n")
cat("Min:", min(model_data$true_colless, na.rm = TRUE), "\n")
cat("Max:", max(model_data$true_colless, na.rm = TRUE), "\n")

cat("\nOverall Summary of Estimated Colless Index Values:\n")
cat("Total observations:", nrow(model_data), "\n")
cat("Mean estimated Colless:", mean(model_data$estimated_colless, na.rm = TRUE), "\n")
cat("Median estimated Colless:", median(model_data$estimated_colless, na.rm = TRUE), "\n")
cat("Standard deviation:", sd(model_data$estimated_colless, na.rm = TRUE), "\n")
cat("Min:", min(model_data$estimated_colless, na.rm = TRUE), "\n")
cat("Max:", max(model_data$estimated_colless, na.rm = TRUE), "\n")

cat("\nSummary of True and Estimated Colless Index by Method and Colless Range:\n")
combined_colless_by_method_range <- model_data %>%
  group_by(inference_method, colless_range) %>%
  summarise(
    n = n(),
    # True Colless statistics
    mean_true = mean(true_colless, na.rm = TRUE),
    median_true = median(true_colless, na.rm = TRUE),
    sd_true = sd(true_colless, na.rm = TRUE),
    min_true = min(true_colless, na.rm = TRUE),
    max_true = max(true_colless, na.rm = TRUE),
    q25_true = quantile(true_colless, 0.25, na.rm = TRUE),
    q75_true = quantile(true_colless, 0.75, na.rm = TRUE),
    # Estimated Colless statistics
    mean_estimated = mean(estimated_colless, na.rm = TRUE),
    median_estimated = median(estimated_colless, na.rm = TRUE),
    sd_estimated = sd(estimated_colless, na.rm = TRUE),
    min_estimated = min(estimated_colless, na.rm = TRUE),
    max_estimated = max(estimated_colless, na.rm = TRUE),
    q25_estimated = quantile(estimated_colless, 0.25, na.rm = TRUE),
    q75_estimated = quantile(estimated_colless, 0.75, na.rm = TRUE),
    # Difference statistics
    mean_diff = mean(colless_difference, na.rm = TRUE),
    median_diff = median(colless_difference, na.rm = TRUE),
    sd_diff = sd(colless_difference, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(colless_range, mean_diff)

print(combined_colless_by_method_range)

# csv_output_path <- "/Users/benny/Documents/Lab/TreeBalance/7.11/Simulation/Final_Jan/result_fig/base/plots/colless_summary_statistics.csv"
# write.csv(combined_colless_by_method_range, file = csv_output_path, row.names = FALSE)
# cat("\nCombined summary statistics saved to:", csv_output_path, "\n")

raw_data_csv_path <- "/Users/benny/Documents/Lab/TreeBalance/7.11/Simulation/Final_Jan/result_fig/base/plots/colless_raw_data.csv"
write.csv(model_data, file = raw_data_csv_path, row.names = FALSE)
cat("Raw data saved to:", raw_data_csv_path, "\n")

cat("\nObservation Counts by Method and Colless Range:\n")
count_table <- table(model_data$inference_method, model_data$colless_range)
print(count_table)

colless_levels <- c("SimPhy", "0.0-0.15", "0.15-0.30", "0.30-0.45", "0.45-0.60", "0.60+")
model_data$colless_range <- factor(model_data$colless_range, levels = colless_levels)

model_data <- model_data %>%
  rename(
    method = inference_method,
    colless_diff = colless_difference
  )

method_levels <- c(
  "Tree-QMC",
  "Weighted Tree-QMC",
  "ASTRAL-III",
  "ASTRAL-IV",
  "Weighted ASTRAL-IV",
  "CASTER-site",
  "CASTER-pair",
  "IQ-TREE"
)
model_data$method <- factor(model_data$method, levels = method_levels)

cat("\nAnalysis complete. Log finished.\n")

processed_data_csv_path <- "/Users/benny/Documents/Lab/TreeBalance/7.11/Simulation/Final_Jan/result_fig/base/plots/colless_processed_data.csv"
write.csv(model_data, file = processed_data_csv_path, row.names = FALSE)
cat("Processed data saved to:", processed_data_csv_path, "\n")

sink(type = "message")
sink()
close(log_con)
