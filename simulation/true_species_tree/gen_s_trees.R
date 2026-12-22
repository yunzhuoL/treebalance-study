library(ape)
library(poweRbal)
library(dplyr)
library(stringr)
library(treebalance)
library(phytools)

set.seed(74937)

calculate_colless <- function(tree) {
  tryCatch({
    collessI(tree, method = "corrected")
  }, error = function(e) {
    NA
  })
}

generate_tree_pool <- function(pool_simphy_folder, num_generated_per_model = 250) {
  all_species_trees <- list()
  subfolder_map <- c()
  subfolders <- list.dirs(pool_simphy_folder, recursive = FALSE)

  for (i in seq_along(subfolders)) {
    subfolder <- subfolders[i]
    species_tree_file <- file.path(subfolder, "s_tree.trees")

    if (file.exists(species_tree_file)) {
      tree <- tryCatch({
        read.tree(species_tree_file)
      }, error = function(e) {
        message("Error reading tree from ", species_tree_file, ": ", e$message)
        NULL
      })

      if (!is.null(tree)) {
        all_species_trees <- c(all_species_trees, list(tree))
        subfolder_map <- c(subfolder_map, paste0("pool_simphy_", i))
      }
    }
  }

  models <- c("FordsAlpha_low","FordsAlpha_med","FordsAlpha_high")

  for (model in models) {
    for (j in 1:num_generated_per_model) {
      tree <- tryCatch({
        switch(model,
               "FordsAlpha_low" = poweRbal::genFordsAlphaTree(100,0.3),
               "FordsAlpha_med" = poweRbal::genFordsAlphaTree(100,0.6),
               "FordsAlpha_high" = poweRbal::genFordsAlphaTree(100,0.75))
      }, error = function(e) {
        message("Error generating tree with model ", model, ": ", e$message)
        NULL
      })

      if (!is.null(tree)) {
        all_species_trees <- c(all_species_trees, list(tree))
        subfolder_map <- c(subfolder_map, paste0("generated_", model, "_", j))
      }
    }
  }

  return(list(trees = all_species_trees, map = subfolder_map))
}

categorize_trees <- function(all_species_trees, subfolder_map) {
  colless_indices <- sapply(all_species_trees, calculate_colless)
  tree_data <- data.frame(
    TreeIndex = 1:length(all_species_trees),
    CollessIndex = colless_indices,
    Origin = subfolder_map,
    stringsAsFactors = FALSE
  )

  tree_data <- tree_data %>% filter(!is.na(CollessIndex))
  tree_data <- tree_data %>%
    mutate(Range = case_when(
      str_starts(Origin, "pool_simphy") ~ "SimPhy",
      CollessIndex >= 0.0 & CollessIndex < 0.15 ~ "0.0-0.15",
      CollessIndex >= 0.15 & CollessIndex < 0.30 ~ "0.15-0.30",
      CollessIndex >= 0.30 & CollessIndex < 0.45 ~ "0.30-0.45",
      CollessIndex >= 0.45 & CollessIndex <= 0.6 ~ "0.45-0.60",
      TRUE ~ "Other"
    )) %>%
    filter(Range != "Other")

  return(tree_data)
}

select_trees <- function(tree_data, all_species_trees, subfolder_map, desired_trees_per_range) 
{
  selected_trees <- list()
  selected_metadata <- data.frame()

  desired_ranges <- c("SimPhy", "0.0-0.15", "0.15-0.30", "0.30-0.45", "0.45-0.60")
  for (range in desired_ranges) {
    message("Selecting trees for range: ", range)

    available_trees <- tree_data %>% filter(Range == range)

    if (nrow(available_trees) == 0) {
      warning("No trees available in range ", range, ". Skipping this range.")
      next
    }
    available_indices <- available_trees$TreeIndex
    count <- 0
    while (count < desired_trees_per_range && length(available_indices) > 0) {
      selected_idx <- sample(available_indices, 1)
      tree <- all_species_trees[[selected_idx]]
      origin <- subfolder_map[selected_idx]

      if (is.null(tree$edge.length)) {
        num_edges <- nrow(tree$edge)
        tree$edge.length <- rep(1, num_edges)
      }
      selected_trees <- c(selected_trees, list(tree))
      selected_metadata <- rbind(selected_metadata, data.frame(
        TreeIndex = selected_idx,
        Range = range,
        Origin = origin,
        CollessIndex = tree_data$CollessIndex[tree_data$TreeIndex == selected_idx],
        stringsAsFactors = FALSE
      ))

      available_indices <- available_indices[available_indices != selected_idx]
      count <- count + 1
    }

    if (count < desired_trees_per_range) {
      warning("Only ", count, " trees could be selected for range ", range,
              ". Desired: ", desired_trees_per_range, ".")
    }
  }
  return(list(selected_trees = selected_trees, metadata = selected_metadata))
}

save_selected_trees <- function(selected_trees, selected_metadata, output_base_folder) {
  dir.create(output_base_folder, showWarnings = FALSE, recursive = TRUE)

  for (i in 1:nrow(selected_metadata)) {
    tree <- selected_trees[[i]]
    range <- selected_metadata$Range[i]
    origin <- selected_metadata$Origin[i]
    tree_idx <- selected_metadata$TreeIndex[i]

    range_folder <- file.path(output_base_folder, range)
    dir.create(range_folder, showWarnings = FALSE, recursive = TRUE)

    if (str_starts(origin, "pool_simphy")) {
      subfolder_num <- str_extract(origin, "\\d+")
      filename <- paste0("s_tree_", subfolder_num, "_", tree_idx, ".trees")
    } else if (str_starts(origin, "generated")) {
      filename <- paste0(origin, ".trees")
    } else {
      filename <- paste0("tree_", tree_idx, ".trees")
    }
    write.tree(tree, file = file.path(range_folder, filename))
  }

  summary_csv_path <- file.path(output_base_folder, "selected_trees_summary.csv")
  write.csv(selected_metadata, summary_csv_path, row.names = FALSE)
  all_tree_csv_path <- file.path(output_base_folder, "all_trees.csv")
  tree_df <- data.frame(
    tree_id = subfolder_map,
    newick = sapply(all_species_trees, function(x) write.tree(x)),
    stringsAsFactors = FALSE
  )
  write.csv(tree_df,all_tree_csv_path,row.names = FALSE)

  message("Selected trees and summary have been saved to ", output_base_folder)
}

pool_simphy_folder <- "/Users/benny/Documents/Lab/TreeBalance/Final/5.22/pool_simphy_200reps" # path to simphy generated trees folder
selected_trees_output_folder <- "/Users/benny/Documents/Lab/TreeBalance/Final/5.22/selected_trees" # output folder for 5 * 50 trees

tree_pool <- generate_tree_pool(pool_simphy_folder)
all_species_trees <- tree_pool$trees
subfolder_map <- tree_pool$map

tree_data <- categorize_trees(all_species_trees, subfolder_map)

selection_result <- select_trees(
  tree_data = tree_data,
  all_species_trees = all_species_trees,
  subfolder_map = subfolder_map,
  desired_trees_per_range = 50
)

selected_trees <- selection_result$selected_trees
selected_metadata <- selection_result$metadata

save_selected_trees(
  selected_trees = selected_trees,
  selected_metadata = selected_metadata,
  output_base_folder = selected_trees_output_folder
)