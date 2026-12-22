library(ape)

process_tree_file <- function(infile) {
  raw_lines <- readLines(infile)
  clean_lines <- gsub("/([0-9\\.]+):", "\\1:", raw_lines)
  trees <- read.tree(text = clean_lines)
  if (inherits(trees, "phylo")) trees <- list(trees)

  fixed <- lapply(trees, function(tree) {
    n_tips <- length(tree$tip.label)
    if (is.null(tree$node.label)) {
      tree$node.label <- rep("", tree$Nnode)
    }

    for (i in seq_len(nrow(tree$edge))) {
      child <- tree$edge[i, 2]
      if (child > n_tips) {
        idx <- child - n_tips
        label <- tree$node.label[idx]
        if (is.na(label) || label == "") {
          tree$edge.length[i] <- 0.0
          tree$node.label[idx] <- "0.333"
        }
      }
    }
    tree
  })

  write.tree(fixed, file = infile, digits = 10)
  message("Processed and overwrote: ", infile)
}

process_all_trees <- function(root_dir) {
  model_folders <- list.dirs(root_dir, full.names = TRUE, recursive = FALSE)
  for (model_folder in model_folders) {
    message("\nProcessing model folder: ", basename(model_folder))

    gene_tree_dirs <- list.dirs(model_folder, recursive = TRUE)
    gene_tree_dirs <- gene_tree_dirs[grepl("estimated-gene-trees$", gene_tree_dirs)]

    for (dir in gene_tree_dirs) {
      infile <- file.path(dir, "estimated_gene_trees.tree")

      if (file.exists(infile)) {
        process_tree_file(infile)
      } else {
        warning("File not found: ", infile)
      }
    }
  }
}

root_dir <- "/fs/cbcb-lab/ekmolloy/yliu1276/3000_full_seq_data/"
process_all_trees(root_dir)
