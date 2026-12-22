library(ape)

data_dir <- "/Users/benny/Documents/Lab/TreeBalance/7.11/Simulation/3000_full_seq_data"
out_dir  <- "../../csvs/supplement"

bin_map <- c("model.yule"                       = "SB",
             "model.fordalpha-colless-bin-0.15" = "B",
             "model.fordalpha-colless-bin-0.30" = "I",
             "model.fordalpha-colless-bin-0.45" = "HI",
             "model.fordalpha-colless-bin-0.60" = "EI")

species_outgroup <- function(model) if (model == "model.yule") "0" else "t0"
gene_outgroup    <- function(model) if (model == "model.yule") "0_0_0" else "t0_0_0"

variants <- c("with_outgroup", "ingroup")

internal_edges <- function(tr) tr$edge.length[tr$edge[, 2] > Ntip(tr)]

species_metrics <- function(tr) {
  depth    <- node.depth.edgelength(tr)
  internal <- (Ntip(tr) + 1):(Ntip(tr) + tr$Nnode)
  node_t   <- sort(depth[internal])
  height   <- max(depth)
  list(
    summary = data.frame(
      n_tips                = Ntip(tr),
      height                = height,
      mean_internal_branch  = mean(internal_edges(tr)),
      mean_speciation_depth = mean(depth[internal])
    ),
    ltt = data.frame(time       = c(node_t, height),
                     n_lineages = c(seq_along(node_t) + 1L, Ntip(tr)))
  )
}

gene_metrics <- function(tr) {
  c(length = max(cophenetic(tr)), internal = mean(internal_edges(tr)))
}

prune <- function(tr, variant, outgroup) {
  if (variant == "ingroup") drop.tip(tr, outgroup) else tr
}

sp_rows <- list(); ltt_rows <- list(); gt_rows <- list()

for (model in names(bin_map)) {
  bin <- bin_map[[model]]
  mapping <- read.table(file.path(data_dir, model, "mapping_g_tree_s_tree.txt"),
                        col.names = c("replicate", "arrow", "source_tree"),
                        colClasses = "character")
  for (i in seq_len(nrow(mapping))) {
    rep_id  <- mapping$replicate[i]
    rep_dir <- file.path(data_dir, model, rep_id)
    cat(sprintf("%-34s %s (%s)\n", model, rep_id, bin))

    sp <- read.tree(file.path(rep_dir, "true-species-tree", "species_tree.tree"))
    gt <- read.tree(file.path(rep_dir, "true-gene-trees", "gene_trees.tree"))
    id <- data.frame(model_condition = model, bin = bin, replicate = rep_id,
                     source_tree = mapping$source_tree[i])

    for (v in variants) {
      sm <- species_metrics(prune(sp, v, species_outgroup(model)))
      sp_rows[[length(sp_rows) + 1]]   <- cbind(id, variant = v, sm$summary)
      ltt_rows[[length(ltt_rows) + 1]] <- cbind(id[, c("bin", "replicate")],
                                                variant = v, sm$ltt)

      gm <- vapply(gt, function(g) gene_metrics(prune(g, v, gene_outgroup(model))),
                   numeric(2))
      gt_rows[[length(gt_rows) + 1]] <- cbind(
        id, variant = v,
        n_gene_trees         = ncol(gm),
        mean_tree_length     = mean(gm["length", ]),
        mean_internal_branch = mean(gm["internal", ])
      )
    }
  }
}

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(do.call(rbind, sp_rows),  file.path(out_dir, "species_tree_metrics.csv"), row.names = FALSE)
write.csv(do.call(rbind, ltt_rows), file.path(out_dir, "species_tree_ltt.csv"),     row.names = FALSE)
write.csv(do.call(rbind, gt_rows),  file.path(out_dir, "gene_tree_metrics.csv"),    row.names = FALSE)
cat("\nSaved CSVs to:", out_dir, "\n")
