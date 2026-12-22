#!/usr/bin/env Rscript
# Use this script to run all steps at once. steps 01-02.
.here <- local({
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f))
  else if (!is.null(sys.frames()[[1]]$ofile)) dirname(normalizePath(sys.frames()[[1]]$ofile))
  else getwd()
})

steps <- c(
  "01_rf_distance.R",
  "02_colless.R"
)

for (s in steps) {
  cat("\n\n##################### ", s, " #####################\n")
  source(file.path(.here, s), echo = FALSE)
}
cat("\nPipeline complete.\n")
