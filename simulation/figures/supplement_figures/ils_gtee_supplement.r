library(ggplot2)
library(dplyr)
library(patchwork)
library(grid)


result_dir <- "../../csvs"
out_dir    <- file.path(result_dir, "supplement")

output_ils_svg  <- file.path("svg", "s4_s5_ils.svg")
output_gtee_svg <- file.path("svg", "s4_s5_gtee.svg")
summary_csv     <- file.path(out_dir, "supplement_ILS_GTEE_4cases_summary.csv")

shape_csv <- file.path(result_dir, "main_result", "base", "colless_raw_data.csv")

cases <- list(
  list(name = "base_noMod",
       ils  = file.path(result_dir, "main_result", "nomod", "ils_levels_summary_3000_2M.csv"),
       gtee = file.path(result_dir, "main_result", "nomod", "gene_tree_estimation_error.csv")),
  list(name = "base",
       ils  = file.path(result_dir, "main_result", "base", "ils_levels_summary_3000_2M.csv"),
       gtee = file.path(result_dir, "main_result", "base", "gene_tree_estimation_error.csv")),
  list(name = "base_revILS",
       ils  = file.path(result_dir, "main_result", "reverse", "ils_levels_summary_3000_2M.csv"),
       gtee = file.path(result_dir, "main_result", "reverse", "gene_tree_estimation_error.csv")),
  list(name = "base_revILS_revGTEE",
       ils  = NULL,
       ils_note = "Same ILS as\nbase_revILS\n(same simulated\ngene trees)",
       gtee = file.path(result_dir, "main_result", "all-reverse",
                        "gene_tree_estimation_error.csv"))
)

fig_width_mm  <- 185
fig_height_mm <- 62
fs <- list(title = 8.5, axis_title = 8.5, axis_text = 7, note = 7, caption = 7.5)

note_w <- 1.15

gap_w <- 0.1

bin_map <- c("SimPhy"    = "SB",
             "0.0-0.15"  = "B",
             "0.15-0.30" = "I",
             "0.30-0.45" = "HI",
             "0.45-0.60" = "EI")

shape_def <- list(key = "cci", col = "true_colless", label = "CCI",
                  title = "Species tree", ref_limits = c(0, 0.6),
                  breaks = c(0, 0.15, 0.30, 0.45, 0.60))  # = bin edges
ils_def   <- list(key = "ils", col = "ils_level", label = "ILS",
                  ref_limits = c(0.17, 0.83))
gtee_def  <- list(key = "gtee", col = "avg_rf_distance", label = "GTEE",
                  ref_limits = c(0.38, 0.82))

read_checked <- function(path) {
  if (!file.exists(path)) stop("CSV not found: ", path)
  df <- read.csv(path, stringsAsFactors = FALSE)
  unknown <- setdiff(unique(df$colless_range), names(bin_map))
  if (length(unknown) > 0) {
    stop("Unexpected colless_range value(s) in ", path, ": ",
         paste(unknown, collapse = ", "))
  }
  df
}

summarise_bins <- function(df, value_col) {
  df %>%
    filter(!is.na(.data[[value_col]])) %>%
    mutate(bin = factor(bin_map[colless_range], levels = unname(bin_map))) %>%
    group_by(bin) %>%
    summarise(
      n_trees    = n(),
      median_val = median(.data[[value_col]]),
      q1_val     = quantile(.data[[value_col]], 0.25),
      q3_val     = quantile(.data[[value_col]], 0.75),
      .groups    = "drop"
    ) %>%
    mutate(bin_id = as.integer(bin) - 1L)
}

shape_raw <- read_checked(shape_csv)
shape_one <- filter(shape_raw, inference_method == inference_method[1])
shape_summary <- summarise_bins(shape_one, shape_def$col) %>%
  mutate(case = "species_tree", metric = shape_def$key, .before = 1)

case_summary <- bind_rows(lapply(cases, function(cs) {
  bind_rows(lapply(list(ils_def, gtee_def), function(m) {
    path <- cs[[m$key]]
    if (is.null(path)) return(NULL)
    summarise_bins(read_checked(path), m$col) %>%
      mutate(case = cs$name, metric = m$key, .before = 1)
  }))
}))

summary_df <- bind_rows(shape_summary, case_summary)

limits_for <- function(m) {
  s <- filter(summary_df, metric == m$key)
  rng <- range(c(s$q1_val, s$q3_val), na.rm = TRUE)
  pad <- diff(rng) * 0.05
  c(min(m$ref_limits[1], rng[1] - pad), max(m$ref_limits[2], rng[2] + pad))
}
limits <- lapply(list(cci = shape_def, ils = ils_def, gtee = gtee_def), limits_for)

panel_theme <- theme_bw(base_size = 8) +
  theme(
    plot.title          = element_text(size = fs$title, hjust = 0.5,
                                       margin = margin(b = 4)),
    plot.title.position = "panel",
    axis.title.x       = element_blank(),
    axis.title.y       = element_text(size = fs$axis_title, margin = margin(r = 3)),
    axis.text          = element_text(size = fs$axis_text, colour = "grey20"),
    axis.ticks         = element_line(linewidth = 0.3),
    axis.ticks.length  = unit(2, "pt"),
    panel.border       = element_rect(colour = "black", linewidth = 0.5),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(linetype = "dashed", colour = "grey75",
                                      linewidth = 0.25),
    panel.grid.minor   = element_blank(),
    plot.margin        = margin(t = 2, r = 5, b = 2, l = 2, unit = "pt")
  )

make_panel <- function(s, m, show_ylab, title = NULL) {
  ggplot(s, aes(x = bin_id, y = median_val)) +
    geom_segment(aes(xend = bin_id, y = q1_val, yend = q3_val),
                 linewidth = 0.6, colour = "grey30") +
    geom_point(size = 2, shape = 21, stroke = 0.35,
               fill = "white", colour = "black") +
    scale_x_continuous(breaks = 0:4, labels = unname(bin_map),
                       limits = c(-0.3, 4.3), expand = c(0, 0)) +
    scale_y_continuous(limits = limits[[m$key]], expand = c(0, 0),
                       breaks = if (is.null(m$breaks)) waiver() else m$breaks) +
    labs(y = if (show_ylab) m$label else NULL, title = title) +
    panel_theme
}

note_cell <- function(text, title = NULL) {
  ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = text, size = fs$note / .pt,
             colour = "grey35", fontface = "italic", lineheight = 1.05) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    labs(title = title) +
    theme_void() +
    theme(plot.title          = panel_theme$plot.title,
          plot.title.position = "panel",
          plot.margin         = panel_theme$plot.margin)
}

case_cells <- function(m) {
  lapply(seq_along(cases), function(j) {
    cs <- cases[[j]]
    if (is.null(cs[[m$key]])) {
      note_cell(cs[[paste0(m$key, "_note")]], title = cs$name)
    } else {
      make_panel(filter(summary_df, case == cs$name, metric == m$key), m,
                 show_ylab = (j == 1), title = cs$name)
    }
  })
}

bin_caption <- function(fontsize = fs$caption) {
  items <- list(
    list("Tree shape bins:"),
    list("SB: SimPhy Balanced",      "Yule model trees"),
    list("B: Balanced",              quote({"0" <= "CCI"} < "0.15")),
    list("I: Imbalanced",            quote({"0.15" <= "CCI"} < "0.30")),
    list("HI: Highly Imbalanced",    quote({"0.30" <= "CCI"} < "0.45")),
    list("EI: Extremely Imbalanced", quote({"0.45" <= "CCI"} < "0.60"))
  )
  item_width <- function(it) {
    if (length(it) == 1) return(stringWidth(it[[1]]))
    max(stringWidth(it[[1]]), stringWidth(as.expression(it[2])))
  }
  widths <- lapply(items, item_width)
  n      <- length(items)
  edge   <- unit(6, "pt")
  gap    <- (unit(1, "npc") - Reduce(`+`, widths) - 2 * edge) * (1 / (n - 1))
  off    <- unit(fontsize * 0.6, "pt")
  mid    <- unit(0.5, "npc")

  grobs <- list()
  left  <- edge
  for (i in seq_len(n)) {
    it <- items[[i]]
    x  <- left + widths[[i]] * 0.5
    if (length(it) == 1) {
      grobs <- c(grobs, list(textGrob(it[[1]], x = x, y = mid)))
    } else {
      grobs <- c(grobs, list(textGrob(it[[1]], x = x, y = mid + off),
                             textGrob(it[[2]], x = x, y = mid - off)))
    }
    left <- left + widths[[i]] + gap
  }
  wrap_elements(full = do.call(grobTree, c(grobs, list(gp = gpar(fontsize = fontsize)))))
}

save_figure <- function(row, svg_path) {
  fig <- wrap_plots(row, bin_caption(), ncol = 1, heights = c(1, 0.17)) +
    plot_annotation(theme = theme(plot.margin = margin(t = 2, r = 4, b = 2, l = 2)))
  w <- fig_width_mm
  h <- fig_height_mm
  ggsave(svg_path, plot = fig, width = w, height = h, units = "mm")
  cat("Saved:", svg_path, "\n")
  pdf_path <- sub("\\.svg$", ".pdf", svg_path)
  ggsave(pdf_path, plot = fig, width = w, height = h, units = "mm",
         device = grDevices::pdf)
  cat("Saved:", pdf_path, "\n")
  invisible(fig)
}

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

shape_panel <- make_panel(shape_summary, shape_def, show_ylab = TRUE,
                          title = shape_def$title)
case_w  <- vapply(cases, function(cs) if (is.null(cs$ils)) note_w else 1, numeric(1))
ils_row <- wrap_plots(c(list(shape_panel, plot_spacer()), case_cells(ils_def)),
                      nrow = 1, widths = c(1, gap_w, case_w))
ils_fig <- save_figure(ils_row, output_ils_svg)

gtee_row <- wrap_plots(case_cells(gtee_def), nrow = 1)
gtee_fig <- save_figure(gtee_row, output_gtee_svg)

summary_out <- summary_df %>%
  mutate(bin = as.character(bin)) %>%
  select(case, metric, bin, n_trees, median = median_val, q1 = q1_val, q3 = q3_val)

write.csv(summary_out, summary_csv, row.names = FALSE)
cat("Saved:", summary_csv, "\n\n")

summary_print <- as.data.frame(summary_out)
num_cols <- vapply(summary_print, is.numeric, logical(1))
summary_print[num_cols] <- lapply(summary_print[num_cols], round, digits = 3)
print(summary_print, row.names = FALSE)
