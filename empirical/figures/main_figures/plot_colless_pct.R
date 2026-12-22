#!/usr/bin/env Rscript
# Plot the percent change in CCI
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })

.get_script_dir <- function() {
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) return(dirname(normalizePath(f)))
  if (!is.null(sys.frames()[[1]]$ofile)) return(dirname(normalizePath(sys.frames()[[1]]$ofile)))
  getwd()
}
setwd(file.path(.get_script_dir(), "..", "..", "analysis"))
source(file.path("compare_to_reference", "00_config.R"))

csv_path <- file.path(OUT_DIR, "colless_values.csv")
out_pdf  <- file.path("..", "figures", "main_figures", "svg", "fig5_colless.svg")
out_csv  <- file.path(OUT_DIR, "colless_percent_change.csv")

df <- read.csv(csv_path, stringsAsFactors = FALSE) %>%
  mutate(pct_change = (est_colless - ref_colless) / ref_colless * 100)

write.csv(df, out_csv, row.names = FALSE)
cat("Wrote:", out_csv, "\n")

dataset_order <- PLOT_DATASETS
method_order  <- PLOT_METHODS

dataset_order <- dataset_order[dataset_order %in% df$dataset]
df <- df %>% filter(method %in% method_order, dataset %in% dataset_order)
df$dataset <- factor(df$dataset, levels = rev(dataset_order))
df$method  <- factor(df$method,  levels = method_order)

xmax <- max(abs(df$pct_change), na.rm = TRUE) * 1.12

p <- ggplot(df, aes(x = pct_change, y = dataset)) +
  geom_hline(aes(yintercept = as.numeric(dataset)), color = "grey80", linewidth = 0.5) +
  geom_vline(xintercept = 0, color = "grey30", linewidth = 0.7) +
  geom_point(aes(color = method), shape = 18, size = 5, alpha = 0.95) +
  scale_color_manual(values = METHOD_COLS, name = "Method") +
  scale_x_continuous(limits = c(-xmax, xmax), breaks = scales::pretty_breaks(n = 7)) +
  labs(title = "Percent change in Colless index (estimated vs. reference)",
       x = "Percent change in Colless index (%)", y = NULL) +
  theme_minimal(base_size = 13) +
  theme(panel.grid = element_blank(),
        axis.text.y = element_text(face = "bold", size = 13),
        axis.line.x = element_line(color = "grey30"),
        axis.ticks.x = element_line(color = "grey30"),
        legend.position = "right",
        plot.title = element_text(face = "bold"))

ggsave(out_pdf, p, width = 9, height = 4.5)
cat("Wrote:", out_pdf, "\n")
