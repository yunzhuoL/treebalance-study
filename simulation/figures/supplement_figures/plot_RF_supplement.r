library(ggplot2)
library(dplyr)
library(colorspace)

data_path <- "../../csvs/main_result/base/rf_raw_data.csv"
output_path <- "svg/s6_rf_base.svg"

model_data <- read.csv(data_path, stringsAsFactors = FALSE)

colless_levels <- c("SimPhy", "0.0-0.15", "0.15-0.30", "0.30-0.45", "0.45-0.60")

model_data <- model_data %>%
  rename(
    method = inference_method,
    st_error = species_tree_error
  )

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

p <- ggplot(
  model_data,
  aes(x = colless_range, y = st_error, colour = method, fill = method)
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
    name = "Species Tree Estimation Error (Norm. RF)",
    breaks = c(0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30),
    expand = c(0, 0)
  ) +
  coord_cartesian(ylim = c(0.0, 0.3)) +
  geom_hline(
    yintercept = c(0.05, 0.10, 0.15, 0.20),
    linetype = "dashed",
    color = "grey70",
    linewidth = 0.2
  ) +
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

ggsave(output_path, plot = p, width = 6.5, height = 2.8, units = "in")

cat("Boxplot supplement saved to:", output_path, "\n")
