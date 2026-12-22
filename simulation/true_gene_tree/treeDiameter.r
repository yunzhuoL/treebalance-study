library(ape)
library(dplyr)
library(ggplot2)
# getting stats for filtering based on gene tree
calculate_tree_metrics <- function(folder_path) {
  gene_tree_files <- list.files(folder_path,
    pattern = "g_trees\\d{4}\\.trees$",
    full.names = TRUE
  )
  total_length <- 0
  total_internal_edges <- 0
  valid_trees <- 0

  for (gene_file in gene_tree_files) {
    tryCatch(
      {
        gene_tree <- read.tree(gene_file)
        dist_matrix <- cophenetic(gene_tree)
        tree_length <- max(dist_matrix) # Max distance between any two leaves

        internal_edges <- gene_tree$edge.length[gene_tree$edge[, 2] > length(gene_tree$tip.label)]
        avg_internal_edge <- mean(internal_edges)

        total_length <- total_length + tree_length
        total_internal_edges <- total_internal_edges + avg_internal_edge
        valid_trees <- valid_trees + 1
      },
      error = function(e) {
        warning(paste("Error processing gene tree:", gene_file, "-", e$message))
      }
    )
  }

  if (valid_trees > 0) {
    return(list(
      avg_height = total_length / valid_trees,
      avg_internal_edge = total_internal_edges / valid_trees,
      num_gene_trees = valid_trees
    ))
  } else {
    return(NULL)
  }
}

process_all_folders <- function(entry_path) {
  colless_ranges <- c("SimPhy", "0.0-0.15", "0.15-0.30", "0.30-0.45", "0.45-0.60")
  results_df <- data.frame(
    colless_range = character(),
    tree_id = character(),
    avg_height = numeric(),
    avg_internal_edge = numeric(),
    num_gene_trees = integer(),
    stringsAsFactors = FALSE
  )

  for (range in colless_ranges) {
    range_base_path <- file.path(entry_path, range)
    if (!dir.exists(range_base_path)) {
      warning(paste("Directory not found:", range_base_path))
      next
    }

    length_folders <- list.dirs(range_base_path, full.names = FALSE, recursive = FALSE)
    if (length(length_folders) == 0) {
      warning(paste("No length folder found in:", range_base_path))
      next
    }

    length_folder <- length_folders[1]
    range_path <- file.path(range_base_path, length_folder)
    tree_folders <- list.dirs(range_path, full.names = FALSE, recursive = FALSE)

    for (tree_folder in tree_folders) {
      final_path <- file.path(range_path, tree_folder, "1")

      if (!dir.exists(final_path)) {
        warning(paste("Directory not found:", final_path))
        next
      }

      cat(sprintf("\nProcessing folder: %s, tree: %s\n", range, tree_folder))

      result <- calculate_tree_metrics(final_path)

      if (!is.null(result)) {
        results_df <- rbind(results_df, data.frame(
          colless_range = range,
          tree_id = tree_folder,
          avg_height = result$avg_height,
          avg_internal_edge = result$avg_internal_edge,
          num_gene_trees = result$num_gene_trees
        ))

        cat(sprintf("Average Tree Height: %.4f\n", result$avg_height))
        cat(sprintf("Average Internal Edge Length: %.4f\n", result$avg_internal_edge))
        cat(sprintf("Number of gene trees: %d\n", result$num_gene_trees))
      }
    }
  }

  return(results_df)
}

length <- "2M"
entry_path <- "/Users/benny/Documents/Lab/TreeBalance/Final/5.22/trees_with_outgroup" #path to folder containing 5 * 50 trees

results <- process_all_folders(entry_path)
print(results)

write.csv(results, paste0(entry_path, "/tree_metrics_summary_", length, ".csv"), row.names = FALSE)

# Calculate summary statistics
summary_stats <- results %>%
  group_by(colless_range) %>%
  summarise(
    mean_height = mean(avg_height),
    sd_height = sd(avg_height),
    mean_internal_edge = mean(avg_internal_edge),
    sd_internal_edge = sd(avg_internal_edge),
    height_75_avg = mean(avg_height[avg_height >= quantile(avg_height, 0.25) &
      avg_height <= quantile(avg_height, 0.75)]),
    internal_edge_75_avg = mean(avg_internal_edge[avg_internal_edge >= quantile(avg_internal_edge, 0.25) &
      avg_internal_edge <= quantile(avg_internal_edge, 0.75)]),
    n_trees = n(),
    .groups = "drop"
  ) %>%
  arrange(factor(colless_range, levels = c("SimPhy", "0.0-0.15", "0.15-0.30", "0.30-0.45", "0.45-0.60")))

write.csv(summary_stats,
  paste0(entry_path, "/tree_metrics_stats_", length, ".csv"),
  row.names = FALSE
)