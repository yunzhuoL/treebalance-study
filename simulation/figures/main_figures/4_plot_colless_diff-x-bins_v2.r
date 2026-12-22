library(ggplot2)
library(dplyr)

data_path <- "../../csvs/main_result/base/colless_processed_data.csv"
output_path <- "svg/fig3_colless_base.svg"

model_data <- read.csv(data_path, stringsAsFactors = FALSE)

colless_levels <- c("SimPhy", "0.0-0.15", "0.15-0.30", "0.30-0.45", "0.45-0.60")
model_data$colless_range <- factor(model_data$colless_range, levels = colless_levels)

model_data <- model_data %>% filter(!method %in% c("ASTRID", "Weighted ASTRID", "Tree-QMC", "Weighted Tree-QMC"))

method_levels <- c(
  "ASTRAL-III",
  "ASTRAL-IV",
  "Weighted ASTRAL-IV",
  "CASTER-site",
  "CASTER-pair",
  "IQ-TREE"
)
model_data$method <- factor(model_data$method, levels = method_levels)

cols <- c(
  "ASTRAL-III" = "#dc257f",
  "ASTRAL-IV" = "#fcb017",
  "Weighted ASTRAL-IV" = "#f26322",
  "CASTER-site" = "#6c4b9e",
  "CASTER-pair" = "#6d88c4",
  "IQ-TREE" = "#5cbf8c"
)

model_data <- model_data %>%
  mutate(colless_pct_change = colless_diff / true_colless)

colless_summary <- model_data %>%
  group_by(colless_range, method) %>%
  summarise(
    median_pct = median(colless_pct_change, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    bin_id = as.numeric(colless_range) - 1
  ) %>%
  arrange(method, bin_id)

dodge_w <- 0.15

y_grid <- c(-0.12, -0.08, -0.04, 0.04)

p <- ggplot(
  colless_summary,
  aes(x = bin_id, y = median_pct, colour = method, group = method)
) +
  geom_hline(
    yintercept = y_grid,
    linetype = "dashed",
    colour = "grey70",
    linewidth = 0.25
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "#bd0b0b",
    linewidth = 0.4
  ) +
  geom_path(
    linewidth = 0.4,
    alpha = 0.9,
    position = position_dodge(width = dodge_w)
  ) +
  geom_point(
    size = 1.2,
    alpha = 0.95,
    position = position_dodge(width = dodge_w)
  ) +
  scale_colour_manual(
    values = cols,
    guide = guide_legend(
      title = "Estimation Methods",
      ncol = 1,
      override.aes = list(linewidth = 0.6, size = 1.5)
    )
  ) +
  scale_x_continuous(
    name = "Imbalance Bin",
    breaks = 0:4,
    labels = c("SB", "B", "I", "HI", "EI"),
    limits = c(-0.17, 4.17),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    name = "Colless Index % Change (Estimated - True) / True",
    limits = c(-0.12, 0.04),
    breaks = c(-0.12, -0.08, -0.04, 0.0, 0.04),
    labels = function(x) paste0(x * 100, "%"),
    expand = c(0, 0)
  ) +
  theme_bw(base_size = 14) +
  theme(
    axis.title.x = element_text(size = 13),
    axis.title.y = element_text(size = 13),
    axis.text = element_text(size = 12),
    axis.line = element_line(colour = "black", linewidth = 0.25),
    panel.grid.major.x = element_line(
      linetype = "dashed",
      colour = "grey80",
      linewidth = 0.25
    ),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    plot.margin = margin(t = 5, r = 5, b = 5, l = 5, unit = "pt")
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

save_full_figure(p, output_path, width = 4.2, height = 3.2,
                 panel_from = p + theme(legend.position = "none"))

cat("Colless difference plot saved to:", output_path, "\n")
