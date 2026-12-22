library(ape)

infile  <- "/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/full_data/plants/concatenate_gene_tree.trees"
outfile <- "/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/full_data/plants/cleaned_gene_trees.trees"

raw_lines <- readLines(infile)

clean_lines <- gsub("[0-9\\.eE+\\-]*/([0-9\\.eE+\\-]+):", "\\1:", raw_lines)

trees <- read.tree(text = clean_lines)
if (inherits(trees, "phylo")) trees <- list(trees)

message("Read ", length(trees), " trees from: ", infile)

fixed <- lapply(trees, function(tr) {
  n_tips <- length(tr$tip.label)
  if (is.null(tr$node.label))
    tr$node.label <- rep("", tr$Nnode)

  for (i in seq_len(nrow(tr$edge))) {
    child <- tr$edge[i, 2]
    if (child > n_tips) {
      idx <- child - n_tips
      lbl <- tr$node.label[idx]
      if (is.na(lbl) || lbl == "") {
        tr$edge.length[i] <- 0.0
        tr$node.label[idx] <- "0.333"
      }
    }
  }
  tr
})

write.tree(fixed, file = outfile, digits = 10)
message("Wrote ", length(fixed), " trees to: ", outfile)
