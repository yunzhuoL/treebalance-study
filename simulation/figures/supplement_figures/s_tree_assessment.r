library(ggplot2)
library(dplyr)
library(patchwork)
library(grid)

in_dir  <- "../../csvs/supplement"
out_dir <- "svg"

output_ltt_svg     <- file.path(out_dir, "s2_ltt.svg")
output_scatter_svg <- file.path(out_dir, "s3_scatter.svg")

variant <- "with_outgroup"

fig_width_mm      <- 185
ltt_height_mm     <- 62
scatter_height_mm <- 92
fs <- list(title = 8.5, axis_title = 8.5, axis_text = 7, caption = 7.5)

gen_scale <- 1e6
gen_unit  <- "million generations"
sub_unit  <- "substitutions/site"

bin_levels <- c("SB", "B", "I", "HI", "EI")
bin_col    <- c(SB = "#0582ca", B = "#3d4856", I = "#a0acbd",
                HI = "#c15a83", EI = "#882551")

ltt_context <- "grey82"

point_size   <- 2
point_stroke <- 0.3
point_edge   <- "white"

read_variant <- function(file) {
  df <- read.csv(file.path(in_dir, file), stringsAsFactors = FALSE)
  if (!variant %in% df$variant) stop("variant '", variant, "' not in ", file)
  df %>%
    filter(variant == !!variant) %>%
    mutate(bin = factor(bin, levels = bin_levels))
}

ltt     <- read_variant("species_tree_ltt.csv") %>%
  mutate(time = time / gen_scale, tree = paste(bin, replicate))
sp      <- read_variant("species_tree_metrics.csv")
gt      <- read_variant("gene_tree_metrics.csv")

panel_theme <- theme_bw(base_size = 8) +
  theme(
    plot.title          = element_text(size = fs$title, hjust = 0.5,
                                       margin = margin(b = 4)),
    plot.title.position = "panel",
    axis.title          = element_text(size = fs$axis_title),
    axis.title.y        = element_text(margin = margin(r = 3)),
    axis.title.x        = element_text(margin = margin(t = 3)),
    axis.text           = element_text(size = fs$axis_text, colour = "grey20"),
    axis.ticks          = element_line(linewidth = 0.3),
    axis.ticks.length   = unit(2, "pt"),
    panel.border        = element_rect(colour = "black", linewidth = 0.5),
    panel.grid.major    = element_line(linetype = "dashed", colour = "grey80",
                                       linewidth = 0.25),
    panel.grid.minor    = element_blank(),
    plot.margin         = margin(t = 2, r = 5, b = 2, l = 2, unit = "pt")
  )

bin_caption <- function(key = c("none", "point", "line"), fontsize = fs$caption) {
  key  <- match.arg(key)
  keys <- key != "none"
  items <- list(
    list(lab = list("Tree shape bins:")),
    list(bin = "SB", lab = list("SB: SimPhy Balanced",      "Yule model trees")),
    list(bin = "B",  lab = list("B: Balanced",              quote({"0" <= "CCI"} < "0.15"))),
    list(bin = "I",  lab = list("I: Imbalanced",            quote({"0.15" <= "CCI"} < "0.30"))),
    list(bin = "HI", lab = list("HI: Highly Imbalanced",    quote({"0.30" <= "CCI"} < "0.45"))),
    list(bin = "EI", lab = list("EI: Extremely Imbalanced", quote({"0.45" <= "CCI"} < "0.60")))
  )
  key_w <- unit(switch(key, none = 0, point = 10, line = 14), "pt")
  text_width <- function(it) {
    w <- lapply(it$lab, function(l) {
      stringWidth(if (is.character(l)) l else as.expression(list(l)))
    })
    Reduce(max, w)
  }
  widths <- lapply(items, function(it) {
    if (is.null(it$bin)) text_width(it) else text_width(it) + key_w
  })
  n    <- length(items)
  edge <- unit(6, "pt")
  gap  <- (unit(1, "npc") - Reduce(`+`, widths) - 2 * edge) * (1 / (n - 1))
  off  <- unit(fontsize * 0.6, "pt")
  mid  <- unit(0.5, "npc")

  grobs <- list()
  left  <- edge
  for (i in seq_len(n)) {
    it <- items[[i]]
    has_key <- keys && !is.null(it$bin)
    tx <- left + (if (has_key) key_w else unit(0, "pt")) + text_width(it) * 0.5
    if (length(it$lab) == 1) {
      grobs <- c(grobs, list(textGrob(it$lab[[1]], x = tx, y = mid)))
    } else {
      grobs <- c(grobs, list(textGrob(it$lab[[1]], x = tx, y = mid + off),
                             textGrob(it$lab[[2]], x = tx, y = mid - off)))
    }
    if (has_key && key == "point") {
      grobs <- c(grobs, list(pointsGrob(
        x = left + unit(3.5, "pt"), y = mid, pch = 21,
        size = unit(point_size * .pt + point_stroke * .stroke / 2, "pt"),
        gp = gpar(col = point_edge, fill = bin_col[[it$bin]],
                  lwd = point_stroke * .stroke / 2)
      )))
    }
    if (has_key && key == "line") {
      grobs <- c(grobs, list(segmentsGrob(
        x0 = left, x1 = left + unit(10, "pt"), y0 = mid, y1 = mid,
        gp = gpar(col = bin_col[[it$bin]], lwd = 1.6, lineend = "butt")
      )))
    }
    left <- left + widths[[i]] + gap
  }
  wrap_elements(full = do.call(grobTree, c(grobs, list(gp = gpar(fontsize = fontsize)))))
}

save_figure <- function(fig, svg_path, height_mm) {
  ggsave(svg_path, plot = fig, width = fig_width_mm, height = height_mm, units = "mm")
  cat("Saved:", svg_path, "\n")
  pdf_path <- sub("\\.svg$", ".pdf", svg_path)
  ggsave(pdf_path, plot = fig, width = fig_width_mm, height = height_mm,
         units = "mm", device = grDevices::pdf)
  cat("Saved:", pdf_path, "\n")
}


ltt_xmax <- max(ltt$time)
ltt_ymax <- max(ltt$n_lineages)

make_ltt_panel <- function(b, show_ylab, show_key = FALSE) {
  p <- ggplot(mapping = aes(x = time, y = n_lineages, group = tree)) +
    geom_step(data = ltt, colour = ltt_context, linewidth = 0.25) +
    geom_step(data = filter(ltt, bin == b), colour = bin_col[[b]],
              linewidth = 0.3, alpha = 0.9) +
    scale_x_continuous(limits = c(0, ltt_xmax), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, ltt_ymax * 1.04), expand = c(0, 0)) +
    labs(title = b, x = NULL,
         y = if (show_ylab) "Number of lineages" else NULL) +
    panel_theme
  if (show_key) {
    x0 <- 0.06 * ltt_xmax; x1 <- 0.18 * ltt_xmax; xt <- 0.22 * ltt_xmax
    y_all <- 0.92 * ltt_ymax; y_bin <- 0.82 * ltt_ymax
    p <- p +
      annotate("segment", x = x0, xend = x1, y = y_all, yend = y_all,
               colour = ltt_context, linewidth = 0.8) +
      annotate("segment", x = x0, xend = x1, y = y_bin, yend = y_bin,
               colour = bin_col[[b]], linewidth = 0.8) +
      annotate("text", x = xt, y = c(y_all, y_bin),
               label = c("All bins", "This bin"), hjust = 0,
               size = fs$axis_text / .pt, colour = "grey20")
  }
  p
}

ltt_row <- wrap_plots(lapply(seq_along(bin_levels), function(i) {
  make_ltt_panel(bin_levels[i], show_ylab = (i == 1), show_key = (i == 1))
}), nrow = 1)

ltt_xlab <- wrap_elements(full = textGrob(
  paste0("Time from root (", gen_unit, ")"),
  gp = gpar(fontsize = fs$axis_title)
))

ltt_fig <- wrap_plots(ltt_row, ltt_xlab, bin_caption(key = "line"), ncol = 1,
                      heights = c(1, 0.07, 0.2)) +
  plot_annotation(theme = theme(plot.margin = margin(t = 2, r = 4, b = 2, l = 2)))

save_figure(ltt_fig, output_ltt_svg, ltt_height_mm)

boundary_axis <- function(v, n = 4, margin = 0.04) {
  rng  <- range(v, na.rm = TRUE)
  step <- diff(pretty(rng, n = n))[1]
  pad  <- diff(rng) * margin
  lo   <- round(floor((rng[1] - pad) / step) * step, 10)
  hi   <- round(ceiling((rng[2] + pad) / step) * step, 10)
  list(limits = c(lo, hi), breaks = seq(lo, hi, by = step))
}

make_scatter <- function(df, x, y, title, xlab, ylab) {
  ax_x <- boundary_axis(df$x)
  ax_y <- boundary_axis(df$y)
  ggplot(df, aes(x = x, y = y, fill = bin)) +
    geom_point(shape = 21, size = point_size, stroke = point_stroke,
               colour = point_edge) +
    scale_fill_manual(values = bin_col, guide = "none") +
    scale_x_continuous(limits = ax_x$limits, breaks = ax_x$breaks, expand = c(0, 0)) +
    scale_y_continuous(limits = ax_y$limits, breaks = ax_y$breaks, expand = c(0, 0)) +
    labs(title = title, x = xlab, y = ylab) +
    panel_theme
}

sp_panel <- make_scatter(
  transform(sp, x = mean_internal_branch / gen_scale,
                y = mean_speciation_depth / gen_scale),
  title = "Species trees",
  xlab  = paste0("Mean time between speciation events"),
  ylab  = paste0("Mean speciation depth (", gen_unit, ")")
)

gt_panel <- make_scatter(
  transform(gt, x = mean_internal_branch, y = mean_tree_length),
  title = "True gene trees",
  xlab  = paste0("Mean gene tree internal branch length (", sub_unit, ")"),
  ylab  = paste0("Mean gene tree length (", sub_unit, ")")
)

scatter_fig <- wrap_plots(wrap_plots(sp_panel, gt_panel, nrow = 1),
                          bin_caption(key = "point"), ncol = 1,
                          heights = c(1, 0.12)) +
  plot_annotation(theme = theme(plot.margin = margin(t = 2, r = 4, b = 2, l = 2)))

save_figure(scatter_fig, output_scatter_svg, scatter_height_mm)

cat("\nVariant:", variant, "\n")
print(as.data.frame(
  sp %>% group_by(bin) %>%
    summarise(species_internal_med = median(mean_internal_branch) / gen_scale,
              species_depth_med    = median(mean_speciation_depth) / gen_scale,
              .groups = "drop") %>%
    left_join(gt %>% group_by(bin) %>%
                summarise(gene_internal_med = median(mean_internal_branch),
                          gene_length_med   = median(mean_tree_length),
                          .groups = "drop"), by = "bin")
), digits = 4, row.names = FALSE)
