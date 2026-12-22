#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(ape))

BASE_DIR <- "/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/full_data"

ASTRAL_JAR <- "/fs/cbcb-lab/ekmolloy/yliu1276/ASTRAL/astral.5.7.8.jar"
JAVA_OPTS  <- "-Xmx64G"
IQTREE_BIN <- "/nfshomes/yliu1276/iqtree_gen/iqtree2"
CASTER_SITE_BIN <- "/fs/cbcb-lab/ekmolloy/yliu1276/ASTER/bin/caster-site"
CASTER_PAIR_BIN <- "/fs/cbcb-lab/ekmolloy/yliu1276/ASTER/bin/caster-pair"
THREADS <- 32 # or 16

RUN_ASTRAL <- TRUE
RUN_IQTREE <- TRUE

TOPOLOGIES <- c("astral-iv", "caster-pair", "caster-site", "wastral", "tree-qmc", "wtree-qmc", "reference")

GENE_TREES_FILE <- "cleaned_gene_trees.trees"
FASTA_LIST_FILE <- "input_fasta_list.txt"
DATASETS <- list(
  birds = list(
    outgroup = c("Struthio_camelus", "Casuarius_casuarius", "Apteryx_owenii",
                 "Rhea_americana", "Nothoprocta_ornata", "Nothoprocta_pentlandii"),
    ingroup  = "Alectura_lathami",
    gene_tree_runs = "/fs/cbcb-lab/ekmolloy/yliu1276/final_bio/bird10k/pipeline_output/iqtree_output",
    run_name = function(fasta) sub("\\.fasta$", "_fasta", sub("\\.1k\\.", "_1k_", fasta))
  ),
  fish   = list(outgroup = "cyprinus_carpio",     model = "GTR+G"),
  frogs  = list(outgroup = "Latimeria_chalumnae", model = "GTR+G+I"),
  plants = list(outgroup = c("ASZK", "IRZA", "DBYD"), ingroup = "ERIA", model = "GTR+G")
)

.get_script_dir <- function() {
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) return(dirname(normalizePath(f)))
  getwd()
}
source(file.path(.get_script_dir(), "root_at_outgroup.R"))

failed <- character(0)
fail <- function(...) {
  msg <- paste0(...)
  failed <<- c(failed, msg)
  cat("  FAILED:", msg, "\n")
  invisible(FALSE)
}

make_query <- function(in_tree, query_file, ds, label) {
  tr <- read.tree(in_tree)
  tr$node.label  <- NULL
  tr$edge.length <- NULL
  tr <- root_at_outgroup(tr, ds$outgroup, ds$ingroup, label)
  write.tree(tr, file = query_file)
}

rescore_astral <- function(query_file, gene_trees, out_tree, log_file, ds, label) {
  if (file.exists(out_tree) && rooted_on(read.tree(out_tree), ds$outgroup)) {
    cat("    ASTRAL-III: already done\n"); return(invisible(TRUE))
  }
  cmd <- paste("java", JAVA_OPTS, "-jar", shQuote(ASTRAL_JAR), "-t 2",
               "-i", shQuote(gene_trees), "-q", shQuote(query_file), "-o", shQuote(out_tree),
               ">", shQuote(log_file), "2>&1")
  if (system(cmd) != 0 || !file.exists(out_tree)) return(fail(label, ": ASTRAL-III failed (see ", log_file, ")"))
  if (!rooted_on(read.tree(out_tree), ds$outgroup)) return(fail(label, ": ASTRAL-III output is not rooted on the outgroup"))
  cat("    ASTRAL-III: done\n")
}

best_model <- function(report) {
  if (!file.exists(report)) stop("gene-tree run not found: ", report)
  hit <- grep("^Best-fit model according to BIC: ", readLines(report, n = 200), value = TRUE)
  if (length(hit) != 1) stop("no best-fit model in ", report)
  sub("^Best-fit model according to BIC: ", "", hit)
}

write_partitions <- function(fasta_files, ds, out_file) {
  models <- if (!is.null(ds$model)) rep(ds$model, length(fasta_files)) else
    vapply(fasta_files, function(f)
      best_model(file.path(ds$gene_tree_runs, paste0(ds$run_name(basename(f)), ".iqtree"))), "", USE.NAMES = FALSE)
  ids <- sprintf("locus%05d", seq_along(fasta_files))
  tmp <- tempfile("loci_partitions_", tmpdir = dirname(out_file), fileext = ".tmp")
  writeLines(c("#nexus", "begin sets;",
               sprintf("  charset %s = %s: *;", ids, fasta_files),
               "  charpartition loci =",
               paste0("    ", models, ": ", ids, c(rep(",", length(ids) - 1), ";")),
               "end;"), tmp)
  if (!file.rename(tmp, out_file)) { unlink(tmp); stop("could not write ", out_file) }
}

rescore_iqtree <- function(query_file, partition_file, prefix, rooted_file, ds, label) {
  if (file.exists(rooted_file)) { cat("    IQ-TREE: already done\n"); return(invisible(TRUE)) }
  log_file <- paste0(prefix, ".stdout.log")
  treefile <- paste0(prefix, ".treefile")
  finished <- file.exists(treefile) && file.exists(paste0(prefix, ".iqtree"))
  if (!finished) {
    cmd <- paste(shQuote(IQTREE_BIN), "-p", shQuote(partition_file), "-te", shQuote(query_file),
                 "-abayes", "-keep-ident", "-T", THREADS, "--prefix", shQuote(prefix),
                 ">", shQuote(log_file), "2>&1")
    if (system(cmd) != 0 || !file.exists(treefile)) return(fail(label, ": IQ-TREE failed (see ", log_file, ")"))
  }
  txt <- gsub("[0-9.eE+-]*/([0-9.eE+-]+):", "\\1:", readLines(treefile))   # "/0.98" -> "0.98"
  tr <- tryCatch(root_at_outgroup(read.tree(text = txt), ds$outgroup, ds$ingroup, label),
                 error = function(e) { fail(label, ": ", conditionMessage(e)); NULL })
  if (is.null(tr)) return(invisible(FALSE))
  write.tree(tr, file = rooted_file)
  cat("    IQ-TREE: done\n")
}

rescore_caster <- function(bin, query_file, fasta_list, out_dir, topo, ds, label) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out_tree    <- file.path(out_dir, paste0(topo, ".topology.scored.tree"))
  rooted_file <- file.path(out_dir, paste0(topo, ".topology.scored.rooted.tree"))
  log_file    <- file.path(out_dir, paste0(topo, "-rescoring.log"))
  if (!file.exists(out_tree)) {   # a finished run is reused
    cmd <- paste(shQuote(bin), "-t", THREADS, "-r", 1, "-s", 0, "-o", shQuote(out_tree),
                 "-c", shQuote(query_file), shQuote(fasta_list), ">", shQuote(log_file), "2>&1")
    if (system(cmd) != 0 || !file.exists(out_tree)) return(fail(label, ": ", basename(bin), " failed (see ", log_file, ")"))
  }
  tr <- tryCatch(root_at_outgroup(read.tree(out_tree), ds$outgroup, ds$ingroup, label),
                 error = function(e) { fail(label, ": ", conditionMessage(e)); NULL })
  if (is.null(tr)) return(invisible(FALSE))
  write.tree(tr, file = rooted_file)
  cat("    ", toupper(basename(bin)), ": done\n", sep = "")
}

run_dataset <- function(ds_name) {
  ds <- DATASETS[[ds_name]]
  data_dir   <- file.path(BASE_DIR, ds_name)
  est_dir    <- file.path(data_dir, "estimated-species-trees")
  query_dir  <- file.path(est_dir, "rooted_trees")
  astral_dir <- file.path(est_dir, "rescored_astral-iii_t2")
  iqtree_dir <- file.path(est_dir, "rescored_iqtree_abayes")
  for (d in c(query_dir, astral_dir, iqtree_dir)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
  cat("\n===", ds_name, "===\n")

  gene_trees     <- file.path(data_dir, GENE_TREES_FILE)
  partition_file <- file.path(iqtree_dir, "loci_partitions.nex")
  partition_ok   <- FALSE
  if (RUN_IQTREE) {
    fasta_files <- readLines(file.path(data_dir, FASTA_LIST_FILE))
    fasta_files <- fasta_files[nzchar(fasta_files)]
    n_trees <- if (file.exists(gene_trees)) sum(grepl(";", readLines(gene_trees), fixed = TRUE)) else 0L
    if (n_trees != length(fasta_files)) { 
      fail(ds_name, ": ", length(fasta_files), " loci in ", FASTA_LIST_FILE, " but ", n_trees,
           " gene trees in ", GENE_TREES_FILE)
    } else if (file.exists(partition_file)) {
      listed <- sub("^  charset locus[0-9]+ = (.*): \\*;$", "\\1",
                    grep("^  charset ", readLines(partition_file), value = TRUE))
      if (identical(listed, fasta_files)) {
        partition_ok <- TRUE
        cat(sprintf("  %d loci, reusing %s\n", length(fasta_files), partition_file))
      } else {
        fail(ds_name, ": ", partition_file, " does not list the loci in ", FASTA_LIST_FILE, " (delete it to rebuild)")
      }
    } else {
      partition_ok <- tryCatch({
        write_partitions(fasta_files, ds, partition_file)
        cat(sprintf("  %d loci -> %s\n", length(fasta_files), partition_file))
        TRUE
      }, error = function(e) fail(ds_name, ": partition file: ", conditionMessage(e)))
    }
  }

  for (topo in TOPOLOGIES) {
    label <- paste(ds_name, topo)
    cat(" ", topo, "\n")
    in_tree <- file.path(est_dir, paste0(topo, ".tree"))
    if (!file.exists(in_tree)) { fail(label, ": input tree not found: ", in_tree); next }
    query_file <- file.path(query_dir, paste0(topo, ".topology.rooted.tree"))
    ok <- tryCatch({ make_query(in_tree, query_file, ds, label); TRUE },
                   error = function(e) fail(label, ": ", conditionMessage(e)))
    if (!ok) next

    if (RUN_ASTRAL) {
      if (!file.exists(gene_trees)) fail(label, ": gene trees not found: ", gene_trees)
      else rescore_astral(query_file, gene_trees, file.path(astral_dir, paste0(topo, ".topology.scored.tree")),
                          file.path(astral_dir, paste0(topo, "-rescoring.log")), ds, label)
    }
    if (RUN_IQTREE && partition_ok) {
      rescore_iqtree(query_file, partition_file, file.path(iqtree_dir, topo),
                     file.path(iqtree_dir, paste0(topo, ".abayes.rooted.tree")), ds, label)
    }
    rescore_caster(CASTER_SITE_BIN, query_file, file.path(data_dir, FASTA_LIST_FILE),
                   file.path(est_dir, "rescored_caster-site"), topo, ds, label)
    rescore_caster(CASTER_PAIR_BIN, query_file, file.path(data_dir, FASTA_LIST_FILE),
                   file.path(est_dir, "rescored_caster-pair"), topo, ds, label)
  }
}

args <- commandArgs(trailingOnly = TRUE)
unknown <- setdiff(args, c(names(DATASETS), TOPOLOGIES))
if (length(unknown)) stop("unknown dataset(s) or topology(ies): ", paste(unknown, collapse = ", "))
run <- intersect(args, names(DATASETS))
if (!length(run)) run <- names(DATASETS)
if (length(intersect(args, TOPOLOGIES))) TOPOLOGIES <- intersect(args, TOPOLOGIES)
for (ds_name in run) run_dataset(ds_name)

if (length(failed)) {
  cat("\n", length(failed), " problem(s):\n", paste0("  ", failed, "\n"), sep = "")
  quit(status = 1)
}
cat("\nAll done.\n")
