library(ape)
library(treebalance)
library(dplyr)
library(phangorn)

normalized_rf <- function(tree1, tree2) {
  if (
    !is.null(tree1) &&
      !is.null(tree2) &&
      setequal(tree1$tip.label, tree2$tip.label)
  ) {
    tree2 <- root(tree2, outgroup = tree1$tip.label[1], resolve.root = TRUE)
    tree1 <- root(tree1, outgroup = tree1$tip.label[1], resolve.root = TRUE)
    tree2 <- unroot(tree2)
    tree1 <- unroot(tree1)
  } else {
    return(NA)
  }
  rf_dist <- RF.dist(tree1, tree2)
  n_leaves <- length(tree1$tip.label)
  max_rf <- 2 * (n_leaves - 3)
  return(rf_dist / max_rf)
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

discover_tree_data <- function(base_path) {
  model_folders <- list.dirs(base_path, full.names = TRUE, recursive = FALSE)
  model_folders <- model_folders[grepl(
    "model\\.fordalpha-colless-bin-|model\\.yule",
    basename(model_folders)
  )]

  cat("Found", length(model_folders), "model folders:\n")
  for (folder in model_folders) {
    cat("  ", basename(folder), "\n")
  }
  cat("\n")

  all_results <- list()
  result_counter <- 1

  for (model_folder in model_folders) {
    model_name <- basename(model_folder)
    colless_range <- extract_colless_range(model_name)

    subdirs <- list.dirs(model_folder, full.names = TRUE, recursive = FALSE)
    subdirs <- subdirs[grepl("^[0-9]+$", basename(subdirs))]

    for (subdir in subdirs) {
      # Path to true species tree
      true_tree_dir <- file.path(subdir, "true-species-tree")
      if (!dir.exists(true_tree_dir)) {
        stop("true-species-tree directory not found in: ", subdir)
      }

      true_tree_files <- list.files(
        true_tree_dir,
        pattern = "\\.tree$|\\.tre$|\\.newick$",
        full.names = TRUE
      )
      if (length(true_tree_files) == 0) {
        stop("No tree file found in true-species-tree directory: ", true_tree_dir)
      }
      true_tree_path <- true_tree_files[1]

      cat("    True species tree:", basename(true_tree_path), "\n")

      file_content <- readLines(true_tree_path, warn = FALSE)
      if (length(file_content) == 0 || all(file_content == "")) {
        stop("True tree file is empty: ", true_tree_path)
      }

      true_tree_object <- read.tree(true_tree_path)
      if (is.null(true_tree_object) || length(true_tree_object$tip.label) == 0) {
        stop("Could not parse true tree from: ", true_tree_path)
      }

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
        rf_dist <- normalized_rf(true_tree_object, est_tree)

        if (!is.na(rf_dist)) {
          all_results[[result_counter]] <- list(
            species_tree_error = rf_dist,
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

  model_data <- do.call(
    rbind,
    lapply(valid_results, function(x) {
      data.frame(
        species_tree_error = x$species_tree_error,
        inference_method = x$inference_method,
        colless_range = x$colless_range,
        stringsAsFactors = FALSE
      )
    })
  )

  return(model_data)
}

base_path <- "/Users/benny/Documents/Lab/TreeBalance/7.11/Simulation/Final_Jan/result_fig/base/3000_full_seq_data"

cat("=== RUNNING ANALYSIS ===\n")
model_data <- discover_tree_data(base_path)

if (is.null(model_data)) {
  cat("No valid data found. Exiting analysis.\n")
  stop("No valid tree data to analyze")
}

cat("Processed", nrow(model_data), "tree comparisons\n")

cat("\nData distribution by Colless range and method:\n")
print(table(model_data$colless_range, model_data$inference_method))


cat("\n=== SUMMARIES ===\n")
cat("Total number of observations:", nrow(model_data), "\n")
cat(
  "Overall mean RF error:",
  mean(model_data$species_tree_error, na.rm = TRUE),
  "\n"
)
cat(
  "Overall median RF error:",
  median(model_data$species_tree_error, na.rm = TRUE),
  "\n"
)
cat(
  "Overall standard deviation:",
  sd(model_data$species_tree_error, na.rm = TRUE),
  "\n"
)
cat("Overall range:", range(model_data$species_tree_error, na.rm = TRUE), "\n")

method_summary <- model_data %>%
  group_by(inference_method) %>%
  summarise(
    n = n(),
    mean_error = mean(species_tree_error, na.rm = TRUE),
    median_error = median(species_tree_error, na.rm = TRUE),
    sd_error = sd(species_tree_error, na.rm = TRUE),
    min_error = min(species_tree_error, na.rm = TRUE),
    max_error = max(species_tree_error, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(mean_error)

print(method_summary)

colless_summary <- model_data %>%
  group_by(colless_range) %>%
  summarise(
    n = n(),
    mean_error = mean(species_tree_error, na.rm = TRUE),
    median_error = median(species_tree_error, na.rm = TRUE),
    sd_error = sd(species_tree_error, na.rm = TRUE),
    min_error = min(species_tree_error, na.rm = TRUE),
    max_error = max(species_tree_error, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(factor(
    colless_range,
    levels = c("SimPhy", "0.0-0.15", "0.15-0.30", "0.30-0.45", "0.45-0.60")
  ))

print(colless_summary)

boxplot_summary <- model_data %>%
  group_by(inference_method, colless_range) %>%
  summarise(
    n = n(),
    mean_error = mean(species_tree_error, na.rm = TRUE),
    median_error = median(species_tree_error, na.rm = TRUE),
    sd_error = sd(species_tree_error, na.rm = TRUE),
    q25 = quantile(species_tree_error, 0.25, na.rm = TRUE),
    q75 = quantile(species_tree_error, 0.75, na.rm = TRUE),
    min_error = min(species_tree_error, na.rm = TRUE),
    max_error = max(species_tree_error, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(
    factor(
      colless_range,
      levels = c(
        "SimPhy",
        "0.0-0.15",
        "0.15-0.30",
        "0.30-0.45",
        "0.45-0.60"
      )
    ),
    mean_error
  )

print(boxplot_summary, n = Inf)

count_summary <- model_data %>%
  group_by(colless_range) %>%
  summarise(
    total_obs = n(),
    unique_methods = n_distinct(inference_method),
    .groups = "drop"
  ) %>%
  arrange(factor(
    colless_range,
    levels = c("SimPhy", "0.0-0.15", "0.15-0.30", "0.30-0.45", "0.45-0.60")
  ))

print(count_summary)

method_counts <- table(model_data$inference_method)
print(method_counts)

colless_counts <- table(model_data$colless_range)
print(colless_counts)

output_dir <- "/Users/benny/Documents/Lab/TreeBalance/7.11/Simulation/Final_Jan/result_fig/base/plots"

# write.csv(method_summary,
#   file.path(output_dir, "rf_method_summary.csv"),
#   row.names = FALSE
# )

# write.csv(colless_summary,
#   file.path(output_dir, "rf_colless_summary.csv"),
#   row.names = FALSE
# )

# write.csv(boxplot_summary,
#   file.path(output_dir, "rf_method_colless_summary.csv"),
#   row.names = FALSE
# )

# write.csv(count_summary,
#   file.path(output_dir, "rf_observation_counts.csv"),
#   row.names = FALSE
# )

write.csv(model_data,
  file.path(output_dir, "rf_raw_data.csv"),
  row.names = FALSE
)

cat("\nCSV files saved to:", output_dir, "\n")