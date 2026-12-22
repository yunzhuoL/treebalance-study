#!/usr/bin/env Rscript
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })

.get_script_dir <- function() {
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) return(dirname(normalizePath(f)))
  if (!is.null(sys.frames()[[1]]$ofile)) return(dirname(normalizePath(sys.frames()[[1]]$ofile)))
  getwd()
}
setwd(file.path(.get_script_dir(), "..", "..", "analysis"))
source(file.path("compare_to_reference", "00_config.R"))

csv_path <- file.path(OUT_DIR, "rf_comparison.csv")
out_pdf  <- file.path("..", "figures", "main_figures", "svg", "fig5_rf.svg")

df <- read.csv(csv_path, stringsAsFactors = FALSE)

dataset_order <- PLOT_DATASETS
method_order  <- PLOT_METHODS

dataset_order <- dataset_order[dataset_order %in% df$dataset]
df <- df %>% filter(method %in% method_order, dataset %in% dataset_order)
df$dataset <- factor(df$dataset, levels = rev(dataset_order))
df$method  <- factor(df$method,  levels = method_order)

xmax <- max(df$norm_rf, na.rm = TRUE) * 1.12

p <- ggplot(df, aes(x = norm_rf, y = dataset)) +
  geom_hline(aes(yintercept = as.numeric(dataset)), color = "grey80", linewidth = 0.5) +
  geom_vline(xintercept = 0, color = "grey30", linewidth = 0.7) +
  geom_point(aes(color = method), shape = 18, size = 5, alpha = 0.95) +
  scale_color_manual(values = METHOD_COLS, name = "Method") +
  scale_x_continuous(limits = c(0, xmax), breaks = scales::pretty_breaks(n = 7)) +
  labs(title = "Normalized Robinson-Foulds distance (estimated vs. reference)",
       x = "Normalized RF distance", y = NULL) +
  theme_minimal(base_size = 13) +
  theme(panel.grid = element_blank(),
        axis.text.y = element_text(face = "bold", size = 13),
        axis.line.x = element_line(color = "grey30"),
        axis.ticks.x = element_line(color = "grey30"),
        legend.position = "right",
        plot.title = element_text(face = "bold"))

# Saves a plot with its panel kept at the size it has in a width x height inch figure,
# widening the figure so the plot title fits
save_full_figure <- function(plot, file, width, height) {
  svglite::svglite(tempfile(fileext = ".svg"))
  on.exit(grDevices::dev.off())
  inch_w <- function(u) grid::convertWidth(u, "in", valueOnly = TRUE)
  inch_h <- function(u) grid::convertHeight(u, "in", valueOnly = TRUE)

  g <- ggplotGrob(plot)
  panel <- g$layout[g$layout$name == "panel", ]
  panel_w <- width - sum(inch_w(g$widths[-(panel$l:panel$r)]))
  panel_h <- height - sum(inch_h(g$heights[-(panel$t:panel$b)]))
  plot <- plot + theme(panel.widths = unit(panel_w, "in"), panel.heights = unit(panel_h, "in"))

  g <- ggplotGrob(plot)
  title <- g$grobs[[which(g$layout$name == "title")]]$children[[1]]
  start <- sum(inch_w(g$widths[seq_len(g$layout$l[g$layout$name == "title"] - 1)]))
  extra <- max(0, start + inch_w(grid::grobWidth(title)) + 2 / 72 - sum(inch_w(g$widths)))
  m <- c(inch_h(g$heights[1]), inch_w(g$widths[length(g$widths)]),
         inch_h(g$heights[length(g$heights)]), inch_w(g$widths[1]))
  plot <- plot + theme(plot.margin = margin(m[1], m[2] + extra, m[3], m[4], unit = "in"))
  g <- ggplotGrob(plot)
  ggsave(file, plot = plot, width = sum(inch_w(g$widths)), height = sum(inch_h(g$heights)), units = "in")
}

save_full_figure(p, out_pdf, width = 6, height = 4.5)
cat("Wrote:", out_pdf, "\n")
