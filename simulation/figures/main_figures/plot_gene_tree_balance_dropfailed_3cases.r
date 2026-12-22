library(ggplot2)
library(dplyr)
library(patchwork)
library(grid)

base_dir <- "../../csvs/main_result"
out_dir  <- "../../csvs/supplement"

cases <- list(
  list(key   = "nomod",
       title = "Gene tree modifier turned off",
       csv   = file.path(base_dir, "nomod", "nomod_gene_tree_balance_dropfailed_raw.csv")),
  list(key   = "base",
       title = "Parameters held constant across model conditions",
       csv   = file.path(base_dir, "base", "base_gene_tree_balance_dropfailed_raw.csv")),
  list(key   = "all_reverse",
       title = "Parameters adjusted to reverse trends for ILS and GTEE",
       csv   = file.path(base_dir, "all-reverse", "all_reverse_gene_tree_balance_dropfailed_raw.csv"))
)

output_svg  <- file.path("svg", "fig4_gene_tree_balance.svg")
output_pdf  <- sub("\\.svg$", ".pdf", output_svg)
summary_csv <- file.path(out_dir, "supplement_gene_tree_balance_dropfailed_3cases_summary.csv")


bin_display <- c(SB = "SB", B = "B", I = "I", HI = "HI", EI = "EI")
bin_levels  <- names(bin_display)

metric_defs <- list(
  list(col = "mean_true_gene_cci", pct = FALSE,
       title = "Shape (true gt)"),
  list(col = "pct_true",           pct = TRUE,
       title = expression(Delta * " Shape (true gt vs. st)")),
  list(col = "pct_est_true",       pct = TRUE,
       title = expression(Delta * " Shape (est. gt vs. true gt)")),
  list(col = "pct_est_species",    pct = TRUE,
       title = expression(Delta * " Shape (est. gt vs. st)"))
)

safe_pct <- function(numer, denom) {
  ifelse(abs(denom) < 1e-9, NA_real_, numer / denom * 100)
}

read_case <- function(csv) {
  df <- read.csv(csv, stringsAsFactors = FALSE)
  unknown <- setdiff(unique(df$bin), bin_levels)
  if (length(unknown) > 0) {
    stop("Unexpected bin label(s) in ", csv, ": ", paste(unknown, collapse = ", "))
  }
  df %>%
    mutate(
      bin             = factor(bin, levels = bin_levels),
      pct_true        = safe_pct(mean_true_gene_cci - species_cci,        species_cci),
      pct_est_true    = safe_pct(mean_est_gene_cci  - mean_true_gene_cci, mean_true_gene_cci),
      pct_est_species = safe_pct(mean_est_gene_cci  - species_cci,        species_cci)
    )
}

summarise_metric <- function(df, value_col) {
  df %>%
    filter(!is.na(.data[[value_col]])) %>%
    group_by(bin) %>%
    summarise(
      n_reps     = n(),
      median_val = median(.data[[value_col]]),
      q1_val     = quantile(.data[[value_col]], 0.25),
      q3_val     = quantile(.data[[value_col]], 0.75),
      .groups    = "drop"
    ) %>%
    mutate(bin_id = as.integer(bin) - 1L, metric = value_col)
}

present <- Filter(function(cs) {
  ok <- file.exists(cs$csv)
  if (!ok) warning("Skipping case '", cs$key, "': CSV not found: ", cs$csv, call. = FALSE)
  ok
}, cases)
if (length(present) == 0) stop("None of the case CSVs exist.")

summary_df <- bind_rows(lapply(present, function(cs) {
  df <- read_case(cs$csv)
  bind_rows(lapply(metric_defs, function(m) summarise_metric(df, m$col))) %>%
    mutate(case = cs$key, .before = 1)
}))

abs_vals <- summary_df %>% filter(metric == "mean_true_gene_cci")
abs_rng  <- range(c(abs_vals$q1_val, abs_vals$q3_val, abs_vals$median_val), na.rm = TRUE)
abs_pad  <- max(diff(abs_rng) * 0.08, 0.01)
abs_limits <- c(abs_rng[1] - abs_pad, abs_rng[2] + abs_pad)

pct_cols  <- vapply(Filter(function(m) m$pct, metric_defs), `[[`, "", "col")
pct_max   <- max(summary_df$q3_val[summary_df$metric %in% pct_cols], na.rm = TRUE)
pct_limits <- c(-100, max(300, ceiling(pct_max / 100) * 100))
if (pct_limits[2] > 300) {
  message("Percent axis extended to ", pct_limits[2], "% to fit the data.")
}

panel_theme <- theme_bw(base_size = 13) +
  theme(
    plot.title         = element_text(size = 13, hjust = 0.5, margin = margin(b = 4)),
    axis.title         = element_blank(),
    axis.text          = element_text(size = 11, colour = "grey20"),
    panel.border       = element_rect(colour = "black", linewidth = 0.8),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(linetype = "dashed", colour = "grey75",
                                      linewidth = 0.3),
    panel.grid.minor   = element_blank(),
    plot.margin        = margin(t = 4, r = 8, b = 4, l = 4, unit = "pt")
  )

make_panel <- function(s, m) {
  p <- ggplot(s, aes(x = bin_id, y = median_val))

  if (m$pct) {
    span <- diff(pct_limits)
    top  <- pct_limits[2]
    p <- p +
      geom_hline(yintercept = 0, linetype = "dashed", colour = "red",
                 linewidth = 0.5) +
      annotate("text", x = 3.85, y = top - 0.025 * span,
               label = "Gene Tree\nMore Imbalanced",
               hjust = 1, vjust = 1, size = 3.4, lineheight = 0.9) +
      annotate("segment", x = 3.98, xend = 3.98,
               y = top - 0.15 * span, yend = top - 0.02 * span,
               linewidth = 0.4,
               arrow = arrow(length = unit(0.12, "cm"), type = "open"))
  }

  p <- p +
    geom_segment(aes(xend = bin_id, y = q1_val, yend = q3_val),
                 linewidth = 0.9, colour = "grey30") +
    geom_point(size = 3, shape = 21, stroke = 0.5,
               fill = "white", colour = "black") +
    scale_x_continuous(breaks = 0:4, labels = unname(bin_display),
                       limits = c(-0.3, 4.3), expand = c(0, 0)) +
    labs(title = m$title) +
    panel_theme

  if (m$pct) {
    p + scale_y_continuous(limits = pct_limits, expand = c(0, 0),
                           breaks = seq(pct_limits[1], pct_limits[2], by = 100),
                           labels = function(x) paste0(x, "%"))
  } else {
    p + scale_y_continuous(limits = abs_limits, expand = c(0, 0))
  }
}

build_row <- function(case_key) {
  panels <- lapply(metric_defs, function(m) {
    make_panel(filter(summary_df, case == case_key, metric == m$col), m)
  })
  wrap_plots(panels, nrow = 1)
}

row_header <- function(tag, text) {
  wrap_elements(full = textGrob(
    bquote(bold(.(paste0(tag, ")"))) ~ .(text)),
    x = unit(4, "pt"), hjust = 0, gp = gpar(fontsize = 15)
  ))
}

bin_caption <- function() {
  items <- list(
    list("Tree shape bins:"),
    list("SB: SimPhy Balanced",      "Yule model trees"),
    list("B: Balanced",              quote({"0" <= "CCI"} < "0.15")),
    list("I: Imbalanced",            quote({"0.15" <= "CCI"} < "0.30")),
    list("HI: Highly Imbalanced",    quote({"0.30" <= "CCI"} < "0.45")),
    list("EI: Extremely Imbalanced", quote({"0.45" <= "CCI"} < "0.60"))
  )
  xs  <- c(0.055, 0.22, 0.385, 0.545, 0.72, 0.895)
  gp  <- gpar(fontsize = 11.5)
  off <- unit(7, "pt")
  mid <- unit(0.5, "npc")
  grobs <- list()
  for (i in seq_along(items)) {
    it <- items[[i]]
    if (length(it) == 1) {
      grobs <- c(grobs, list(textGrob(it[[1]], x = xs[i], y = mid, gp = gp)))
    } else {
      grobs <- c(grobs, list(
        textGrob(it[[1]], x = xs[i], y = mid + off, gp = gp),
        textGrob(it[[2]], x = xs[i], y = mid - off, gp = gp)
      ))
    }
  }
  wrap_elements(full = do.call(grobTree, grobs))
}

pieces  <- list()
heights <- c()
for (i in seq_along(present)) {
  cs <- present[[i]]
  pieces  <- c(pieces, list(row_header(LETTERS[i], cs$title), build_row(cs$key)))
  heights <- c(heights, 0.11, 1)
}
pieces  <- c(pieces, list(bin_caption()))
heights <- c(heights, 0.2)

combined <- wrap_plots(pieces, ncol = 1, heights = heights)

fig_width  <- 12
fig_height <- 3.3 * length(present) + 0.6

ggsave(output_svg, plot = combined, width = fig_width, height = fig_height, units = "in")
cat("Saved:", output_svg, "\n")

ggsave(output_pdf, plot = combined, width = fig_width, height = fig_height, units = "in",
       device = grDevices::pdf)
cat("Saved:", output_pdf, "\n")

summary_out <- summary_df %>%
  mutate(bin = unname(bin_display[as.character(bin)])) %>%
  select(case, metric, bin, n_reps, median = median_val, q1 = q1_val, q3 = q3_val)

write.csv(summary_out, summary_csv, row.names = FALSE)
cat("Saved:", summary_csv, "\n\n")

summary_print <- as.data.frame(summary_out)
num_cols <- vapply(summary_print, is.numeric, logical(1))
summary_print[num_cols] <- lapply(summary_print[num_cols], round, digits = 3)
print(summary_print, row.names = FALSE)
