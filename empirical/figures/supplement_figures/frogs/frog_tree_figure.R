library(ape)
library(ggplot2)
library(ggtree)
library(patchwork)

cat("\n=== frogs ===\n")
TREE_DIR    <- "../../../treefiles/frogs/estimated-species-trees/clade-labeled"
OUT_FILE    <- "../svg/s14_s15_frogs.svg"
# family of each taxon is from the subsampled tree's labels (Genus_species_Family)
TREE_FILE   <- "../../../subsampling/frogs/frogs_100taxa.tre"
GROUP_TITLE <- "Family"
OUTGROUP_FAMILIES <- c("Latimeriidae", "Protopteridae", "Hominidae", "Crocodylidae",
                       "Phasianidae", "Ichthyophiidae", "Hynobiidae", "Cryptobranchidae")
PALETTE_GRID <- expand.grid(h = seq(0, 350, by = 6), c = c(28, 46, 64, 82),
                            l = c(34, 50, 66, 82))

gmap <- local({
  labs <- read.tree(TREE_FILE)$tip.label
  fam <- sub("^.*_", "", labs)
  setNames(ifelse(fam %in% OUTGROUP_FAMILIES, "Outgroup", fam), sub("_[^_]+$", "", labs))
})
group_fun <- function(labels) unname(gmap[labels])

# "Struthio_camelus" -> "Struthio Camelus"
clean_label <- function(labels) {
  vapply(labels, function(x) {
    parts <- strsplit(x, "_", fixed = TRUE)[[1]]
    parts <- head(parts[parts != ""], 2)
    parts <- gsub("[0-9]+", "", parts)
    parts <- ifelse(nchar(parts) == 0, parts,
                    paste0(toupper(substr(parts, 1, 1)), tolower(substring(parts, 2))))
    paste(parts, collapse = " ")
  }, character(1), USE.NAMES = FALSE)
}

# tree file -> panel title, in plotting order
PANELS <- c(
  "reference"   = "Reference (concatenation)",
  "tree-qmc"    = "TREE-QMC",
  "wtree-qmc"   = "wTREE-QMC",
  "astral-iv"   = "ASTRAL-IV",
  "wastral"     = "wASTRAL",
  "caster-site" = "CASTER-SITE",
  "caster-pair" = "CASTER-PAIR"
)

# tips below each internal node; element k is node n_tips + k
get_clade_sets <- function(tree) {
  bp <- prop.part(tree)
  labs <- attr(bp, "labels")
  lapply(bp, function(idx) sort(labs[idx]))
}

# "Inconsistent" if an edge's split (or its complement) is not in the reference
classify_edges <- function(est_tree, true_tree) {
  true_clades <- get_clade_sets(true_tree)
  est_clades <- get_clade_sets(est_tree)
  n_tips <- length(est_tree$tip.label)
  all_labs <- est_tree$tip.label
  result <- rep(NA_character_, nrow(est_tree$edge))
  for (i in seq_len(nrow(est_tree$edge))) {
    child <- est_tree$edge[i, 2]
    if (child <= n_tips) next
    clade <- est_clades[[child - n_tips]]
    if (length(clade) == n_tips) next
    complement <- sort(setdiff(all_labs, clade))
    found <- any(vapply(true_clades,
      function(tc) identical(tc, clade) || identical(tc, complement), logical(1)))
    result[i] <- if (found) "Consistent" else "Inconsistent"
  }
  result
}

# one colour per group, the same in every panel, spread out in CIELab space; "Outgroup" is grey
make_palette <- function(groups, group_order, grid) {
  present <- unique(groups[!is.na(groups)])
  coloured <- group_order[group_order %in% setdiff(present, "Outgroup")]
  n <- length(coloured)
  pal <- setNames(character(0), character(0))
  if (n > 0) {
    cand <- grDevices::hcl(grid$h, grid$c, grid$l)
    lab <- grDevices::convertColor(t(grDevices::col2rgb(cand)) / 255, "sRGB", "Lab")
    sel <- which.min(abs(grid$h - 200) + abs(grid$c - 50) + abs(grid$l - 60))
    while (length(sel) < n) {
      dmin <- apply(lab, 1, function(p) min(colSums((t(lab[sel, , drop = FALSE]) - p)^2)))
      dmin[sel] <- -Inf
      sel <- c(sel, which.max(dmin))
    }
    sel <- sel[order(grid$h[sel], grid$l[sel])]
    pal <- setNames(cand[sel], coloured)
  }
  if ("Outgroup" %in% present) pal["Outgroup"] <- "grey75"
  pal
}

# groups in the order they appear down the tree
group_order_from_tree <- function(tree) {
  d <- ggtree(tree)$data
  d <- d[d$isTip, ]
  names(sort(tapply(d$y, group_fun(d$label), mean)))
}

# one panel: branches coloured against the reference, clade numbers above the branches
plot_one <- function(tree, ref_tree, title, is_reference, palette) {
  n_tips <- length(tree$tip.label)
  edge_status <- if (is_reference) rep("Consistent", nrow(tree$edge)) else
    classify_edges(tree, ref_tree)
  node_status <- rep(NA_character_, tree$Nnode)
  for (i in seq_len(nrow(tree$edge))) {
    ch <- tree$edge[i, 2]
    if (ch > n_tips) node_status[ch - n_tips] <- edge_status[i]
  }
  clade_no <- tree$node.label
  clade_no[1] <- ""  # the root has no branch above it
  node_df <- data.frame(
    node = (n_tips + 1):(n_tips + tree$Nnode),
    status = factor(node_status, levels = c("Consistent", "Inconsistent")),
    clade_no = clade_no,
    stringsAsFactors = FALSE
  )

  disp_tree <- tree
  disp_tree$tip.label <- clean_label(tree$tip.label)

  # show.legend = TRUE keeps the red key in the reference panel, so the panels share one legend
  p <- ggtree(disp_tree, branch.length = "none", linewidth = 0.8, show.legend = TRUE) %<+%
    node_df +
    aes(color = status) +
    scale_color_manual(
      values = c("Consistent" = "grey60", "Inconsistent" = "red"),
      breaks = c("Consistent", "Inconsistent"),
      limits = c("Consistent", "Inconsistent"), drop = FALSE,
      na.value = "grey60", name = "Branch",
      guide = guide_legend(order = 2)
    ) +
    theme_tree2() +
    theme(
      plot.title = element_text(hjust = 0, size = 13, face = "bold"),
      legend.position = "right",
      legend.text = element_text(size = 5),
      legend.title = element_text(size = 7),
      legend.key.size = unit(0.28, "cm"),
      axis.line.x = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank()
    ) +
    ggtitle(title)

  tip_dat <- p$data[p$data$isTip, c("y", "node"), drop = FALSE]
  tip_dat$group <- factor(group_fun(tree$tip.label)[tip_dat$node], levels = names(palette))
  tip_dat$xs <- max(p$data$x, na.rm = TRUE) + 0.6
  lab_dat <- p$data[!p$data$isTip & !is.na(p$data$clade_no) & nzchar(p$data$clade_no), ]
  p <- p +
    geom_tile(
      data = tip_dat, aes(x = xs, y = y, fill = group),
      width = 0.9, height = 0.9, color = "grey60", linewidth = 0.05, inherit.aes = FALSE
    ) +
    scale_fill_manual(
      values = palette, na.value = "grey90", name = GROUP_TITLE, drop = FALSE,
      guide = guide_legend(order = 1, ncol = 2, override.aes = list(color = NA))
    ) +
    geom_tiplab(size = 1.0, color = "black", offset = 1.4) +
    geom_text(
      data = lab_dat, aes(x = branch, y = y, label = clade_no),
      size = 1.3, vjust = -0.35, color = "black", inherit.aes = FALSE
    ) +
    hexpand(0.55) + coord_cartesian(clip = "off")

  if (is_reference) return(p)
  n_wrong <- sum(edge_status == "Inconsistent", na.rm = TRUE)
  p + labs(subtitle = paste0(
    n_wrong, "/", n_tips - 3, " inconsistent  (nRF = ", round(n_wrong / (n_tips - 3), 3), ")"
  ))
}

trees <- lapply(names(PANELS), function(m) {
  f <- file.path(TREE_DIR, paste0(m, ".tree"))
  if (!file.exists(f)) stop("tree not found: ", f)
  tree <- read.tree(f)
  if (is.null(tree$node.label)) stop(f, ": no clade numbers")
  tree
})
names(trees) <- names(PANELS)
ref_tree <- trees[["reference"]]
for (m in names(PANELS)) {
  if (!setequal(trees[[m]]$tip.label, ref_tree$tip.label))
    stop(m, ": taxa differ from the reference")
}

groups <- group_fun(ref_tree$tip.label)
if (any(is.na(groups)))
  cat("  ", sum(is.na(groups)), "of", length(groups), "taxa have no group (grey)\n")
palette <- make_palette(groups, group_order_from_tree(ref_tree), PALETTE_GRID)
cat("  ", length(palette), "groups\n")

panels <- lapply(names(PANELS), function(m)
  plot_one(trees[[m]], ref_tree, PANELS[[m]], m == "reference", palette))
final <- wrap_plots(panels, nrow = 1) + plot_layout(guides = "collect")
suppressWarnings(ggsave(OUT_FILE, final, width = 28, height = 8, units = "in",
                        dpi = 300, limitsize = FALSE))
cat("  saved:", OUT_FILE, "\n")
