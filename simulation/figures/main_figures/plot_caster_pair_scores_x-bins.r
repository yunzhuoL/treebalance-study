library(ggplot2)
library(dplyr)

data_path <- "../../csvs/main_result/base/caster_pair_scores_raw.csv" # from summarize_caster_pair_scores.py
output_path <- "svg/fig3_caster-pair_score_base.svg"

score_metric <- "pct_from_ref"
reference_method <- "CASTER-pair"
score_basis <- "initial_score"
center_fun <- "median"

keep_methods <- c(
  "CASTER-pair",
  "CASTER-site",
  "ASTRAL-III",
  "ASTRAL-IV",
  "Weighted ASTRAL-IV",
  "IQ-TREE"
)

model_data <- read.csv(data_path, stringsAsFactors = FALSE)

model_data <- model_data[!is.na(model_data[[score_basis]]), ]

colless_levels <- c("SimPhy", "0.0-0.15", "0.15-0.30", "0.30-0.45", "0.45-0.60")
model_data$colless_range <- factor(
  model_data$colless_range,
  levels = colless_levels
)
model_data <- model_data[!is.na(model_data$colless_range), ]

if (length(keep_methods) > 0) {
  model_data <- model_data %>% filter(method %in% keep_methods)
}

method_levels <- c(
  "ASTRAL-III",
  "ASTRAL-IV",
  "Weighted ASTRAL-IV",
  "CASTER-site",
  "CASTER-pair",
  "IQ-TREE"
)
model_data$method <- factor(model_data$method, levels = method_levels)
model_data <- model_data[!is.na(model_data$method), ]

cols <- c(
  "ASTRAL-III" = "#dc257f",
  "ASTRAL-IV" = "#fcb017",
  "Weighted ASTRAL-IV" = "#f26322",
  "CASTER-site" = "#6c4b9e",
  "CASTER-pair" = "#6d88c4",
  "IQ-TREE" = "#5cbf8c"
)

model_data$score <- model_data[[score_basis]]

missing_ref <- model_data %>%
  group_by(model_folder, replicate) %>%
  summarise(has_ref = any(method == reference_method), .groups = "drop") %>%
  filter(!has_ref)
if (nrow(missing_ref) > 0) {
  stop(nrow(missing_ref), " replicate(s) have no ", reference_method, " score")
}

model_data <- model_data %>%
  group_by(model_folder, replicate) %>%
  mutate(
    ref_score = score[method == reference_method][1],
    delta_from_ref = score - ref_score,
    pct_from_ref = (score - ref_score) / abs(ref_score) * 100,
    score_rank = rank(-score, ties.method = "min")
  ) %>%
  ungroup()

model_data$value <- switch(
  score_metric,
  normalized_score = model_data$normalized_score,
  initial_score = model_data$initial_score,
  delta_from_ref = model_data$delta_from_ref,
  pct_from_ref = model_data$pct_from_ref,
  score_rank = model_data$score_rank,
  stop("Unknown score_metric: ", score_metric)
)

y_label <- switch(
  score_metric,
  normalized_score = "CASTER-pair Normalized Score",
  initial_score = "CASTER-pair Score",
  delta_from_ref = paste("Score -", reference_method, "Tree Score"),
  pct_from_ref = paste("% Difference from", reference_method, "Tree"),
  score_rank = "Score Rank (1 = most preferred)"
)

center <- if (center_fun == "mean") {
  function(x) mean(x, na.rm = TRUE)
} else {
  function(x) median(x, na.rm = TRUE)
}

score_summary <- model_data %>%
  group_by(colless_range, method) %>%
  summarise(
    center_value = center(value),
    .groups = "drop"
  ) %>%
  mutate(bin_id = as.numeric(colless_range) - 1) %>%
  arrange(method, bin_id)

dodge_w <- 0.15

p <- ggplot(
  score_summary,
  aes(x = bin_id, y = center_value, colour = method, group = method)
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
  (if (score_metric == "score_rank") {
    scale_y_reverse(name = y_label)
  } else {
    scale_y_continuous(
      name = y_label,
      breaks = c(0, -0.0003, -0.0006, -0.0009, -0.0012),
      labels = c("0%", "-0.0003%", "-0.0006%", "-0.0009%", "-0.0012%"),
      limits = c(min(-0.0012, score_summary$center_value, na.rm = TRUE), NA)
    )
  }) +
  theme_bw(base_size = 14) +
  theme(
    axis.title.x = element_text(size = 13),
    axis.title.y = element_text(size = 13),
    axis.text = element_text(size = 12),
    axis.line = element_line(colour = "black", linewidth = 0.25),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(
      linetype = "dashed",
      colour = "grey80",
      linewidth = 0.25
    ),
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

cat("CASTER-pair score trajectory plot saved to:", output_path, "\n")
cat(
  "Metric:",
  score_metric,
  "| basis:",
  score_basis,
  "| center:",
  center_fun,
  "\n"
)
