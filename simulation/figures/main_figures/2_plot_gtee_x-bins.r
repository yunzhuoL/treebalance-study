# Figure 3
library(ggplot2)
library(dplyr)

data_path <- "../../csvs/main_result/base/gene_tree_estimation_error.csv"
output_path <- "svg/fig3_gtee_base.svg"

results <- read.csv(data_path, stringsAsFactors = FALSE)

colless_levels <- c("SimPhy", "0.0-0.15", "0.15-0.30", "0.30-0.45", "0.45-0.60")
results$colless_range <- factor(results$colless_range, levels = colless_levels)

gtee_summary <- results %>%
    group_by(colless_range) %>%
    summarise(
        median_gtee = median(avg_rf_distance, na.rm = TRUE),
        q1_gtee = quantile(avg_rf_distance, 0.25, na.rm = TRUE),
        q3_gtee = quantile(avg_rf_distance, 0.75, na.rm = TRUE),
        .groups = "drop"
    ) %>%
    mutate(
        bin_id = 0:4
    )

p <- ggplot(gtee_summary, aes(x = bin_id, y = median_gtee)) +
    geom_segment(
        aes(xend = bin_id, y = q1_gtee, yend = q3_gtee),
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
        limits = c(0.38, 0.82),
        expand = c(0, 0)
    ) +
    labs(
        x = "Imbalance Bin",
        y = "Gene Tree Estimation Error"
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

cat("GTEE plot saved to:", output_path, "\n")
