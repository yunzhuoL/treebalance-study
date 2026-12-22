library(ape)
library(phangorn)
library(dplyr)
library(ggplot2)

calculate_ils_level <- function(folder_path) {
  species_tree_path <- file.path(folder_path, "s_tree.trees")
  species_tree <- read.tree(species_tree_path)
  gene_tree_files <- list.files(folder_path,
    pattern = "g_trees\\d{4}\\.trees$",
    full.names = TRUE
  )
  total_rf <- 0
  valid_comparisons <- 0
  for (gene_file in gene_tree_files) {
    tree_num <- as.numeric(gsub(".*g_trees(\\d{4})\\.trees", "\\1", gene_file))
    if (tree_num > 3000) next

    tryCatch(
      {
        gene_tree <- read.tree(gene_file)
        gene_tree$tip.label <- sapply(gene_tree$tip.label, function(x) {
          strsplit(x, "_")[[1]][1]
        })

        if (!all(sort(species_tree$tip.label) == sort(gene_tree$tip.label))) {
          warning(paste("Leaf labels don't match for gene tree:", gene_file))
          next
        }
        rf_dist <- RF.dist(species_tree, gene_tree)
        n_leaves <- length(species_tree$tip.label)
        max_rf <- 2 * (n_leaves - 3)
        norm_rf <- rf_dist / max_rf
        total_rf <- total_rf + norm_rf
        valid_comparisons <- valid_comparisons + 1
      },
      error = function(e) {
        warning(paste("Error processing gene tree:", gene_file, "-", e$message))
      }
    )
  }
  if (valid_comparisons > 0) {
    ils_level <- total_rf / valid_comparisons
    return(list(
      ils_level = ils_level,
      num_gene_trees = valid_comparisons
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
    ils_level = numeric(),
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
      result <- calculate_ils_level(final_path)
      if (!is.null(result)) {
        if (!is.null(result)) {
          results_df <- rbind(results_df, data.frame(
            colless_range = range,
            tree_id = tree_folder,
            ils_level = result$ils_level,
            num_gene_trees = result$num_gene_trees
          ))
          cat(sprintf("ILS Level: %.4f\n", result$ils_level))
          cat(sprintf("Number of gene trees: %d\n", result$num_gene_trees))
        }
      }
    }
  }
  return(results_df)
}

length <- "2M"
entry_path <- "/Users/benny/Documents/Lab/TreeBalance/Final/5.22/trees_with_outgroup_filtered_random"
results <- process_all_folders(entry_path)

# print(results)

write.csv(results, paste0(entry_path, "/ils_levels_summary_3000_", length, ".csv"), row.names = FALSE)

max_y <- max(results$ils_level, na.rm = TRUE)
results$colless_range <- factor(results$colless_range, levels = c("SimPhy", "0.0-0.15", "0.15-0.30", "0.30-0.45", "0.45-0.60"))

p <- ggplot(results, aes(x = colless_range, y = ils_level)) +
  geom_boxplot(alpha = 0.7) +
  geom_jitter(width = 0.2, alpha = 0.5) +
  scale_y_continuous(
    limits = c(0, max_y + 0.05),
    expand = expansion(mult = c(0, 0.05))
  ) +
  theme_bw() +
  labs(x = "Model Condition", y = "ILS Level") +
  theme(
    text = element_text(family = "sans", size = 16),
    plot.title = element_text(hjust = 0.5, size = 20),
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 13)
  )

# ggsave("/Users/benny/Documents/Lab/TreeBalance/Final/5.22/trees_with_outgroup_filtered_random/ILS_level_3000.pdf", plot = p, width = 8, height = 6, dpi = 300)

summary_stats <- results %>%
  group_by(colless_range) %>%
  summarise(
    mean_ils = mean(ils_level),
    sd_ils = sd(ils_level),
    n_trees = n(),
    .groups = "drop"
  ) %>%
  arrange(factor(colless_range, levels = c("SimPhy", "0.0-0.15", "0.15-0.30", "0.30-0.45", "0.45-0.60")))

print(summary_stats)

# write.csv(summary_stats, paste0(entry_path, "/ils_levels_stats_3000_", length, ".csv"), row.names = FALSE)
