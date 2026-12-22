library(ape)

clean_tree_string <- function(tree_string) {
  cleaned_string <- sub(":0\\.00000;$", ";", tree_string)
  return(cleaned_string)
}

transform_filename <- function(filename) {
  model_match <- regmatches(filename, regexpr("FordsAlpha_[a-z]+_\\d+", filename))
  if (length(model_match) > 0) {
    new_filename <- paste0("yule_", model_match, ".tree")
    return(new_filename)
  }
  return(filename)
}

add_outgroup <- function(tree, outgroup_name, ratio = 1) {
  ingroup_height <- max(node.depth.edgelength(tree))
  outgroup_branch_length <- ingroup_height * ratio
  new_tree <- read.tree(text = paste0("(ingroup:", outgroup_branch_length, ",",
                                      outgroup_name, ":", outgroup_branch_length * (1 + 1 / ratio), ");"))
  new_tree <- bind.tree(new_tree, tree, where = which(new_tree$tip.label == "ingroup"))
  return(new_tree)
}

process_tree_files <- function(root_dir, outgroup_name = "t0", ratio = 1, output_dir = NULL) {
  if (!is.null(output_dir)) {
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  }
  tree_files <- list.files(root_dir, pattern = "\\.tree$", recursive = TRUE, full.names = TRUE)

  if (length(tree_files) == 0) {
    message("No .tree files found in ", root_dir)
    return(NULL)
  }
  for (tree_file in tree_files) {
    tryCatch({
      tree_content <- readLines(tree_file)      
      cleaned_content <- clean_tree_string(tree_content)
      tree <- read.tree(text = cleaned_content)
      modified_tree <- add_outgroup(tree, outgroup_name, ratio)
      base_filename <- basename(tree_file)
      rel_path <- sub(paste0("^", root_dir, "/?"), "", dirname(tree_file))
      new_filename <- transform_filename(base_filename)
      if (is.null(output_dir)) {
        output_path <- file.path(dirname(tree_file), new_filename)
      } else {
        output_path <- file.path(output_dir, rel_path, new_filename)
        dir.create(dirname(output_path), showWarnings = FALSE, recursive = TRUE)
      }
      write.tree(modified_tree, file = output_path)
      message("Processed and saved: ", output_path)
    }, error = function(e) {
      message("Error processing ", tree_file, ": ", e$message)
    })
  }
}

process_tree_files(
  root_dir = "/Users/benny/Documents/Lab/TreeBalance/Final/5.22/starting_tree/output", # point to output folder after revbayes mcmc step
  outgroup_name = "t0",
  ratio = 0.25,
  output_dir = "/Users/benny/Documents/Lab/TreeBalance/Final/5.22/trees_with_outgroup" # output folder of 5 * 50 trees
) 