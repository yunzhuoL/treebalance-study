# Note: 10,000 SimPhy need to be generated before running the script, this can be run with: simphy -i simphy_yule_99+1.conf
# Inputs:  SimPhy species trees generated with simphy_yule_99+1.conf (set simphy_root below)
# Outputs: Ford's-alpha trees (.nwk), combined_simphy_ford_colless.csv and the plot (.png),
# written to the working directory, and the plot as .svg in svg/

library(ape)
library(poweRbal)
library(treebalance)
library(ggplot2)
library(ggnewscale)

set.seed(42)


# SimPhy data (upward density)
simphy_root <- "SimPhy_99+1" # folder written by: simphy -i simphy_yule_99+1.conf
n_replicates <- 10000

rows_list <- vector("list", n_replicates)
for (i in seq_len(n_replicates)) {
  rep_id <- sprintf("%05d", i)
  tree_file <- file.path(simphy_root, rep_id, "s_tree.trees")
  if (!file.exists(tree_file)) {
    warning(sprintf("Missing tree file for replicate %s: %s", rep_id, tree_file))
    next
  }
  trees_obj <- read.tree(file = tree_file)
  trees <- if (inherits(trees_obj, "phylo")) list(trees_obj) else trees_obj
  if (length(trees) == 0) {
    warning(sprintf("No trees found in file: %s", tree_file))
    next
  }
  colless_vals <- vapply(
    trees,
    function(tr) collessI(tr, method = "corrected"),
    numeric(1)
  )
  rows_list[[i]] <- data.frame(
    Replicate = rep(rep_id, length(colless_vals)),
    TreeInFile = seq_along(colless_vals),
    Colless = colless_vals
  )
}

rows_list <- rows_list[!vapply(rows_list, is.null, logical(1))]
if (length(rows_list) == 0) stop("No valid SimPhy trees were read.")

df_simphy <- do.call(rbind, rows_list)
df_simphy$Model <- factor("SimPhy", levels = "SimPhy")

# Ford's alpha data (downward density)
n_tips <- 100
n_ingroup <- n_tips - 1
n_sims <- 10000
alpha1 <- 0.3
alpha2 <- 0.4

add_outgroup <- function(tr, outgroup_label = "Outgroup") {
  new_tree <- read.tree(text = paste0("(ingroup,", outgroup_label, ");"))
  new_tree <- bind.tree(new_tree, tr, where = which(new_tree$tip.label == "ingroup"))
  return(new_tree)
}

trees_ford30_ingroup <- genTrees(n = n_ingroup, Ntrees = n_sims, tm = list("ford", alpha1))
trees_ford40_ingroup <- genTrees(n = n_ingroup, Ntrees = n_sims, tm = list("ford", alpha2))
trees_ford30 <- lapply(trees_ford30_ingroup, add_outgroup)
trees_ford40 <- lapply(trees_ford40_ingroup, add_outgroup)

ford_tree_dir <- "."
write.tree(trees_ford30, file = file.path(ford_tree_dir, sprintf("ford_alpha_%.2f_with_outgroup.nwk", alpha1)))
write.tree(trees_ford40, file = file.path(ford_tree_dir, sprintf("ford_alpha_%.2f_with_outgroup.nwk", alpha2)))

coll_ford30 <- vapply(trees_ford30, function(tr) collessI(tr, method = "corrected"), numeric(1))
coll_ford40 <- vapply(trees_ford40, function(tr) collessI(tr, method = "corrected"), numeric(1))

df_ford <- data.frame(
  Colless = c(coll_ford30, coll_ford40),
  Model = factor(
    c(
      rep(sprintf("Ford's alpha = %.2f", alpha1), n_sims),
      rep(sprintf("Ford's alpha = %.2f", alpha2), n_sims)
    ),
    levels = c(
      sprintf("Ford's alpha = %.2f", alpha1),
      sprintf("Ford's alpha = %.2f", alpha2)
    )
  )
)

# Write combined data to CSV
output_dir <- "."

df_combined <- rbind(
  data.frame(Colless = df_simphy$Colless, Model = as.character(df_simphy$Model)),
  data.frame(Colless = df_ford$Colless,   Model = as.character(df_ford$Model))
)
write.csv(
  df_combined,
  file = file.path(output_dir, "combined_simphy_ford_colless.csv"),
  row.names = FALSE
)

# Dataset markers
datasets_df <- data.frame(
  x = c(0.22, 0.19, 0.21, 0.25, 0.32),
  Dataset = factor(
    c("Birds", "Fish", "Frogs", "Plants(1KP)", "Butterflies & Moths"),
    levels = c("Birds", "Fish", "Frogs", "Plants(1KP)", "Butterflies & Moths")
  )
)

dataset_colors <- c(
  "Birds" = "#4DAF4A",
  "Fish" = "#984EA3",
  "Frogs" = "#FF7F00",
  "Plants(1KP)" = "#E41A1C",
  "Butterflies & Moths" = "#A65628"
)

dia_hw <- 0.006
dia_h  <- 0.6

tri_data <- do.call(
  rbind,
  lapply(seq_len(nrow(datasets_df)), function(i) {
    data.frame(
      x = c(
        datasets_df$x[i],
        datasets_df$x[i] - dia_hw,
        datasets_df$x[i],
        datasets_df$x[i] + dia_hw
      ),
      y = c(dia_h, 0, -dia_h, 0),
      Dataset = datasets_df$Dataset[i]
    )
  })
)

gap <- 0.8

hist_breaks_simphy <- seq(
  min(df_simphy$Colless, na.rm = TRUE),
  max(df_simphy$Colless, na.rm = TRUE),
  length.out = 16
)
hist_breaks_ford <- seq(
  min(df_ford$Colless, na.rm = TRUE),
  max(df_ford$Colless, na.rm = TRUE),
  length.out = 31
)

h_simphy <- hist(df_simphy$Colless, breaks = hist_breaks_simphy, plot = FALSE)
df_simphy_bins <- data.frame(
  xmin  = head(h_simphy$breaks, -1),
  xmax  = tail(h_simphy$breaks, -1),
  ymin  = gap,
  ymax  = gap + h_simphy$density,
  Model = factor("SimPhy", levels = "SimPhy")
)

ford_label1 <- sprintf("Ford's alpha = %.2f", alpha1)
ford_label2 <- sprintf("Ford's alpha = %.2f", alpha2)
ford_levels <- c(ford_label1, ford_label2)

h_ford30 <- hist(coll_ford30, breaks = hist_breaks_ford, plot = FALSE)
h_ford40 <- hist(coll_ford40, breaks = hist_breaks_ford, plot = FALSE)

df_ford_bins <- rbind(
  data.frame(
    xmin  = head(h_ford30$breaks, -1),
    xmax  = tail(h_ford30$breaks, -1),
    ymin  = -gap,
    ymax  = -gap - h_ford30$density,
    Model = factor(ford_label1, levels = ford_levels)
  ),
  data.frame(
    xmin  = head(h_ford40$breaks, -1),
    xmax  = tail(h_ford40$breaks, -1),
    ymin  = -gap,
    ymax  = -gap - h_ford40$density,
    Model = factor(ford_label2, levels = ford_levels)
  )
)

p <- ggplot() +
  # SimPhy bars (upward from y = gap)
  geom_rect(
    data = df_simphy_bins,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
        fill = Model, colour = Model),
    alpha = 0.5,
    linewidth = 0.3
  ) +
  scale_fill_manual(name = "Model", values = c("SimPhy" = "steelblue")) +
  scale_colour_manual(name = "Model", values = c("SimPhy" = "steelblue")) +
  new_scale_fill() +
  new_scale_colour() +
  # Ford bars (downward from y = -gap)
  geom_rect(
    data = df_ford_bins,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
        fill = Model, colour = Model),
    alpha = 0.6,
    linewidth = 0.3
  ) +
  scale_fill_manual(name = "Model", values = c("seagreen3", "tomato2")) +
  scale_colour_manual(name = "Model", values = c("seagreen3", "tomato2")) +
  new_scale_fill() +
  new_scale_colour() + 
  # Dataset triangle markers in the gap
  geom_polygon(
    data = tri_data,
    aes(x = x, y = y, fill = Dataset, colour = Dataset, group = Dataset),
    linewidth = 0.3,
    inherit.aes = FALSE
  ) +
  scale_fill_manual(name = "Dataset", values = alpha(dataset_colors, 0.6)) +
  scale_colour_manual(name = "Dataset", values = dataset_colors) +
  geom_hline(yintercept = gap,  linewidth = 0.3, colour = "grey30", linetype = "dashed") +
  geom_hline(yintercept = -gap, linewidth = 0.3, colour = "grey30", linetype = "dashed") +
  scale_y_continuous(
    breaks = c(-10.8, -0.8, 0.8, 10.8, 20.8, 30.8),
    labels = c("10", "0", "0", "10", "20", "30"),
    limits = c(-12.8, 32.8),
    expand = c(0, 0)
  ) +
  scale_x_continuous(limits = c(0, 0.5), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  theme_classic(base_size = 14, base_family = "Helvetica") +
  theme(
    plot.margin = margin(t = 5, r = 10, b = 10, l = 10, unit = "pt"),
    axis.title = element_text(size = 12, face = "plain"),
    axis.text = element_text(size = 10, color = "black"),
    legend.title = element_text(size = 11, face = "plain"),
    legend.text = element_text(size = 10)
  ) +
  labs(x = "Corrected Colless index", y = "Density")

print(p)

# Save
dir.create("svg", showWarnings = FALSE)
ggsave(
  file.path("svg", "combined_simphy_ford_density.svg"),
  plot = p,
  width = 7,
  height = 5,
  dpi = 600
)

# ggsave(
#   file.path(output_dir, "combined_simphy_ford_density.png"),
#   plot = p,
#   width = 7,
#   height = 5,
#   dpi = 600
# )
