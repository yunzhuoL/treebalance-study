library(ggplot2)
library(dplyr)
library(colorspace)

data_path <- "../../csvs/main_result/base/colless_processed_data.csv"
output_path <- "svg/s7_colless_base.svg"

model_data <- read.csv(data_path, stringsAsFactors = FALSE)

colless_levels <- c("SimPhy", "0.0-0.15", "0.15-0.30", "0.30-0.45", "0.45-0.60")
model_data$colless_range <- factor(model_data$colless_range, levels = colless_levels)

model_data <- model_data %>% filter(!method %in% c("ASTRID", "Weighted ASTRID"))

method_levels <- c(
  "Tree-QMC",
  "Weighted Tree-QMC",
  "ASTRAL-III",
  "ASTRAL-IV",
  "Weighted ASTRAL-IV",
  "CASTER-site",
  "CASTER-pair",
  "IQ-TREE"
)
model_data$method <- factor(model_data$method, levels = method_levels)

x_labels <- c(
  "SimPhy" = "SB",
  "0.0-0.15" = "B",
  "0.15-0.30" = "I",
  "0.30-0.45" = "HI",
  "0.45-0.60" = "EI"
)

cols <- c(
  "ASTRAL-III" = "#e1d615",
  "ASTRAL-IV" = "#66bb6a",
  "Weighted ASTRAL-IV" = "#2e7d32",
  "Tree-QMC" = "#3182bd",
  "Weighted Tree-QMC" = "#053855",
  "CASTER-site" = "#e57373",
  "CASTER-pair" = "#b71c1c",
  "IQ-TREE" = "#8B4513"
)

model_data <- model_data %>%
  mutate(colless_pct_change = colless_diff / true_colless)

p <- ggplot(
  model_data,
  aes(x = colless_range, y = colless_pct_change, colour = method, fill = method)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "#bd0b0b",
    linewidth = 0.4
  ) +
  geom_boxplot(
    width = 0.55,
    linewidth = 0.3,
    outlier.shape = NA,
    position = position_dodge(width = 0.70)
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 15,
    size = 0.8,
    colour = "grey20",
    position = position_dodge(width = 0.70)
  ) +
  scale_colour_manual(values = cols, guide = "none") +
  scale_fill_manual(
    values = colorspace::lighten(cols, 0.35),
    guide = guide_legend(
      override.aes = list(
        fill = cols[method_levels],
        colour = cols[method_levels]
      ),
      title = "Estimation Methods",
      keywidth = unit(0.8, "lines"),
      keyheight = unit(0.8, "lines")
    )
  ) +
  scale_x_discrete(
    name = "Imbalance Bin",
    labels = x_labels
  ) +
  scale_y_continuous(
    name = "Colless Index % Change (Estimated \u2212 True) / True",
    breaks = c(-0.40, -0.30, -0.20, -0.10, 0.0, 0.10, 0.20, 0.30),
    labels = function(x) paste0(x * 100, "%"),
    expand = c(0, 0)
  ) +
  coord_cartesian(ylim = c(-0.40, 0.30)) +
  theme_bw(base_size = 8) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title.x = element_text(size = 8),
    axis.title.y = element_text(size = 8),
    axis.text.x = element_text(size = 7),
    axis.text.y = element_text(size = 7),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(
      linetype = "dashed",
      colour = "grey70",
      linewidth = 0.15
    ),
    panel.grid.minor = element_blank(),
    axis.line = element_line(colour = "black", linewidth = 0.25),
    panel.border = element_rect(colour = "black", linewidth = 0.25),
    legend.key.size = unit(0.5, "lines"),
    legend.text = element_text(size = 6),
    legend.title = element_text(size = 7),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.direction = "horizontal",
    legend.key = element_blank(),
    legend.margin = margin(t = 0, b = 0),
    plot.margin = margin(t = 3, r = 3, b = 3, l = 3, unit = "pt")
  )

# Saves a plot with its panel kept at the size it has in a width x height inch figure (panel_from),
# enlarging the figure so the legend and the full y-axis title fit
save_full_figure <- function(plot, file, width, height, panel_from = plot) {
  svglite::svglite(tempfile(fileext = ".svg"))
  on.exit(grDevices::dev.off())
  inch_w <- function(u) grid::convertWidth(u, "in", valueOnly = TRUE)
  inch_h <- function(u) grid::convertHeight(u, "in", valueOnly = TRUE)
  grob_of <- function(g, name) if (any(g$layout$name == name)) g$grobs[[which(g$layout$name == name)]]

  g <- ggplotGrob(panel_from)
  panel <- g$layout[g$layout$name == "panel", ]
  panel_w <- width - sum(inch_w(g$widths[-(panel$l:panel$r)]))
  panel_h <- height - sum(inch_h(g$heights[-(panel$t:panel$b)]))
  plot <- plot + theme(panel.widths = unit(panel_w, "in"), panel.heights = unit(panel_h, "in"))

  g <- ggplotGrob(plot)
  panel <- g$layout[g$layout$name == "panel", ]
  tall <- inch_h(grid::grobHeight(grob_of(g, "ylab-l")$children[[1]]))
  if (!is.null(grob_of(g, "guide-box-right"))) tall <- max(tall, inch_h(grid::grobHeight(grob_of(g, "guide-box-right"))))
  overhang <- (tall - panel_h) / 2 + 2 / 72
  extra_top <- max(0, overhang - sum(inch_h(g$heights[seq_len(panel$t - 1)])))
  extra_bottom <- max(0, overhang - sum(inch_h(g$heights[-seq_len(panel$b)])))
  if (extra_top > 0 || extra_bottom > 0) {
    m <- inch_h(plot$theme$plot.margin)
    plot <- plot + theme(plot.margin = margin(m[1] + extra_top, m[2], m[3] + extra_bottom, m[4], unit = "in"))
    g <- ggplotGrob(plot)
  }

  total_w <- sum(inch_w(g$widths))
  if (!is.null(grob_of(g, "guide-box-bottom"))) {
    legend_w <- inch_w(grid::grobWidth(grob_of(g, "guide-box-bottom")))
    side <- min(sum(inch_w(g$widths[seq_len(panel$l - 1)])), sum(inch_w(g$widths[-seq_len(panel$r)])))
    total_w <- total_w + 2 * max(0, legend_w / 2 - side - panel_w / 2)
  }
  ggsave(file, plot = plot, width = total_w, height = sum(inch_h(g$heights)), units = "in")
}

save_full_figure(p, output_path, width = 6.5, height = 2.8)

cat("Colless difference boxplot supplement saved to:", output_path, "\n")
