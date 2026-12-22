# Figure 3
library(ggplot2)
library(dplyr)

data_path <- "../../csvs/main_result/base/ils_levels_summary_3000_2M.csv"
output_path <- "svg/fig3_ils_base.svg"

results <- read.csv(data_path, stringsAsFactors = FALSE)

colless_levels <- c("SimPhy", "0.0-0.15", "0.15-0.30", "0.30-0.45", "0.45-0.60")
results$colless_range <- factor(results$colless_range, levels = colless_levels)

ils_summary <- results %>%
  group_by(colless_range) %>%
  summarise(
    median_ils = median(ils_level, na.rm = TRUE),
    q1_ils = quantile(ils_level, 0.25, na.rm = TRUE),
    q3_ils = quantile(ils_level, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    bin_id = 0:4
  )

p <- ggplot(ils_summary, aes(x = bin_id, y = median_ils)) +
  geom_segment(
    aes(xend = bin_id, y = q1_ils, yend = q3_ils),
    linewidth = 0.8,
    colour = "grey35"
  ) +
  geom_point(
    size = 3.5,
    shape = 21,
    stroke = 0.4,
    fill = "white",
    colour = "black"
  ) +
  scale_x_continuous(
    breaks = 0:4,
    labels = c("SB", "B", "I", "HI", "EI"),
    limits = c(-0.2, 4.2),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    limits = c(0.17, 0.83),
    expand = c(0, 0)
  ) +
  labs(
    x = "Imbalance Bin",
    y = "ILS Level"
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
    panel.grid.major.y = element_line(
      linetype = "dashed",
      colour = "grey70",
      linewidth = 0.25
    ),
    panel.grid.minor = element_blank(),
    plot.margin = margin(t = 5, r = 5, b = 5, l = 5, unit = "pt")
  )

ggsave(output_path, plot = p, width = 2.6, height = 3.2, units = "in")

cat("ILS plot saved to:", output_path, "\n")
