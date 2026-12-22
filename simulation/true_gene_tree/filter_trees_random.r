library(dplyr)

entry_path <- "/Users/benny/Documents/Lab/TreeBalance/Final/5.22/trees_with_outgroup" # point to trees containing 5 * 50 trees
length <- "2M"
csv_file <- paste0(entry_path, "/tree_metrics_summary_", length, ".csv") # tree diameter stats csv
results <- read.csv(csv_file)

# Filter trees with average height between 0.5 and 1.5 and randomly select 20 from each category
set.seed(74937)
filtered_trees <- results %>%
  filter(avg_height >= 0.5 & avg_height <= 1.5) %>%
  group_by(colless_range) %>%
  sample_n(size = min(20, n()), replace = FALSE) %>%
  select(colless_range, tree_id, avg_height) %>%
  arrange(colless_range, avg_height)

print(filtered_trees)

output_file <- paste0(entry_path, "/filtered_trees_random_", length, ".csv")
write.csv(filtered_trees, output_file, row.names = FALSE)

summary <- filtered_trees %>%
  group_by(colless_range) %>%
  summarise(count = n())
print(summary)

filtered_dir <- paste0(entry_path, "_filtered_random")

list_files_to_copy <- function(source_path, dest_path) {
  if (dir.exists(source_path)) {
    files <- list.files(source_path, full.names = TRUE, recursive = TRUE)
    cat(sprintf("\nFiles in %s:\n", source_path))
    for (file in files) {
      rel_path <- sub(source_path, "", file)
      cat(sprintf("  %s -> %s%s\n", file, dest_path, rel_path))
    }
    return(TRUE)
  } else {
    cat(sprintf("\nDirectory not found: %s\n", source_path))
    return(FALSE)
  }
}

if (!dir.exists(filtered_dir)) {
  dir.create(filtered_dir)
}

for (i in 1:nrow(filtered_trees)) {
  range <- filtered_trees$colless_range[i]
  tree_id <- filtered_trees$tree_id[i]

  source_path <- file.path(entry_path, range, length, tree_id, "1")
  dest_path <- file.path(filtered_dir, range, length, tree_id, "1")
  dir.create(dest_path, recursive = TRUE, showWarnings = FALSE)

  # Copy all files from source to destination
  if (dir.exists(source_path)) {
    files <- list.files(source_path, full.names = TRUE)
    file.copy(files, dest_path, recursive = TRUE)
    cat(sprintf("Copied files for tree %s in category %s\n", tree_id, range))
  } else {
    warning(sprintf("Source directory not found: %s", source_path))
  }
}

cat(sprintf("Filtered trees have been copied to: %s\n", filtered_dir))
