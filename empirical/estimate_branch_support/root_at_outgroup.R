# General helper script for rooting trees
# With several outgroup taxa, the root is first moved onto an ingroup taxon.

root_sides <- function(tree) {
  n <- length(tree$tip.label)
  kids <- tree$edge[tree$edge[, 1] == n + 1, 2]
  lapply(kids, function(k) if (k <= n) tree$tip.label[k] else extract.clade(tree, k)$tip.label)
}

rooted_on <- function(tree, taxa) {
  sides <- root_sides(tree)
  length(sides) == 2 && any(vapply(sides, function(s) setequal(s, taxa), logical(1)))
}

support_by_split <- function(tree) {
  out <- list()
  if (is.null(tree$node.label)) return(out)
  n <- length(tree$tip.label)
  first <- sort(tree$tip.label)[1]
  for (k in seq_len(tree$Nnode)[-1]) {
    side <- extract.clade(tree, n + k)$tip.label
    if (length(side) < 2 || length(side) > n - 2) next
    key <- paste(sort(if (first %in% side) setdiff(tree$tip.label, side) else side), collapse = ",")
    lab <- tree$node.label[k]
    if (is.na(lab)) lab <- ""
    if (is.null(out[[key]]) || identical(out[[key]], "")) out[[key]] <- lab
  }
  out
}

same_support <- function(a, b) {
  val <- function(m, k) if (is.null(m[[k]])) "" else m[[k]]
  all(vapply(union(names(a), names(b)), function(k) identical(val(a, k), val(b, k)), logical(1)))
}

root_at_outgroup <- function(tree, outgroup, ingroup = NULL, label = "tree") {
  missing <- setdiff(c(outgroup, ingroup), tree$tip.label)
  if (length(missing) > 0) stop(label, ": taxa not in the tree: ", paste(missing, collapse = ", "))
  if (rooted_on(tree, outgroup)) return(tree)
  if (length(outgroup) > 1 && is.null(ingroup)) stop(label, ": several outgroup taxa need an ingroup taxon")
  before <- support_by_split(tree)
  if (length(outgroup) > 1 && !rooted_on(tree, ingroup))
    tree <- root(tree, outgroup = ingroup, resolve.root = TRUE, edgelabel = TRUE)
  tree <- root(tree, outgroup = outgroup, resolve.root = TRUE, edgelabel = TRUE)
  if (!rooted_on(tree, outgroup)) stop(label, ": the outgroup is not one side of the root")
  if (!same_support(before, support_by_split(tree))) stop(label, ": rooting moved support values")
  tree
}
