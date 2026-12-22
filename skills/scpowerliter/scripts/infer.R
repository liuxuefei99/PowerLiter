#!/usr/bin/env Rscript
# Called by numbat.py in separate R processes for phasing and inference.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) > 0L)
if (packageVersion("numbat") != "1.5.2") stop("Use numbat 1.5.2")
set.seed(1234)

if (args[[1]] == "--label") {
  # Keep numeric barcodes as strings and propagate shell failures per library
  # and chromosome. These overrides apply only to the upstream script.
  stage <- Sys.getenv("SC_PHASE_DIR")
  run_shell <- function(step) {
    script <- file.path(stage, paste0("run_", step, ".sh"))
    if (step == "pileup") {
      expected <- jsonlite::fromJSON(Sys.getenv("SC_DEFAULT_CMDS"))
      selected <- jsonlite::fromJSON(Sys.getenv("SC_PILEUP_CMDS"))
      generated <- readLines(script, warn = FALSE)
      # Verify order, BAMs, barcodes, output paths, SNP input and parameters.
      if (!length(generated) || !identical(generated, expected)) {
        stop("Unexpected cellsnp-lite command or library order in ", script)
      }
      allowed <- " --UMItag (UB --cellTAG CB|Auto --cellTAG CB|UR --cellTAG CR)$"
      stopifnot(all(grepl(allowed, selected)),
                identical(sub(allowed, "", selected), sub(allowed, "", expected)))
      writeLines(selected, script)
    }
    status <- base::system2("sh", c("-e", shQuote(script)),
                            stdout = file.path(stage, paste0(step, ".log")))
    if (status != 0L) stop(step, " failed with status ", status)
  }
  system <- function(command, intern = FALSE, ...) {
    if (startsWith(command, paste0("sh ", stage, "/run_pileup.sh"))) {
      run_shell("pileup")
      if (intern) return(readLines(file.path(stage, "pileup.log"), warn = FALSE))
      return(invisible(0L))
    }
    base::system(command, intern = intern, ...)
  }
  system2 <- function(command, ...) {
    if (as.character(command) == file.path(stage, "run_phasing.sh")) {
      run_shell("phasing")
      return(invisible(0L))
    }
    base::system2(command, ...)
  }
  fread <- function(input, ...) {
    if (basename(input) == "cellSNP.samples.tsv") {
      return(data.table::data.table(V1 = readLines(input, warn = FALSE)))
    }
    data.table::fread(input, ...)
  }
  source(Sys.getenv("SC_PILEUP_SCRIPT"), local = TRUE)
  stopifnot(all(file.exists(file.path(stage, c("pileup.log", "phasing.log")))))
  quit(save = "no", status = 0)
}

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(numbat)
})
stopifnot(length(args) == 7L, args[[1]] %in% c("infer", "check"))
checking <- args[[1]] == "check"
id <- args[[2]]
donor <- args[[3]]
mex <- args[[4]]
allele_file <- args[[5]]
out <- args[[6]]
threads <- as.integer(args[[7]])
stopifnot(threads > 0L)
setDTthreads(threads)

read_gz <- function(name, reader) {
  con <- gzfile(file.path(mex, name), "rt")
  on.exit(close(con))
  reader(con)
}
tab <- function(path, ...) fread(file = path, sep = "\t", showProgress = FALSE, ...)
features <- tab(file.path(mex, "features.tsv.gz"), header = FALSE,
                colClasses = "character", na.strings = NULL, quote = "")
cells <- read_gz("barcodes.tsv.gz", readLines)
matrix_in <- read_gz("matrix.mtx.gz", Matrix::readMM)
stopifnot(ncol(features) == 3L, length(cells) > 0L, !anyDuplicated(cells),
          nrow(matrix_in) == nrow(features), ncol(matrix_in) == length(cells),
          methods::is(matrix_in, "dgTMatrix"),
          all(is.finite(matrix_in@x) & matrix_in@x >= 0 & matrix_in@x == floor(matrix_in@x)))
gex <- which(features[[3]] == "Gene Expression")
ids <- features[[1]][gex]
stopifnot(length(gex) == 36601L, all(nzchar(ids)), !anyDuplicated(ids))
symbols <- features[[2]][gex]
ambiguous <- duplicated(symbols) | duplicated(symbols, fromLast = TRUE)
usable <- symbols %in% intersect(gtf_hg38$gene, rownames(ref_hca)) & nzchar(symbols)
keep <- usable & !ambiguous
counts <- as(matrix_in, "CsparseMatrix")[gex[keep], , drop = FALSE]
rm(matrix_in)
dimnames(counts) <- list(symbols[keep], cells)
stopifnot(nrow(counts) > 0L, all(Matrix::colSums(counts) > 0))

cell_class <- list(character = "cell")
alleles <- tab(allele_file, colClasses = cell_class, header = TRUE, na.strings = c("", "NA"))
stopifnot(nrow(alleles) > 0L, all(alleles$cell %in% cells))
unmapped <- !is.finite(alleles$cM)
report <- list(sample = id, donor = donor, numbat_version = "1.5.2", seed = 1234L,
               genome = "hg38", expression_reference = "numbat::ref_hca",
               input_gene_ids = length(gex), shared_gene_symbols = nrow(counts),
               ambiguous_feature_rows_excluded = sum(usable & ambiguous),
               expression_cells = length(cells), allele_rows = nrow(alleles),
               allele_cells = uniqueN(alleles$cell), missing_genetic_distance_rows = sum(unmapped),
               missing_genetic_distance_sites = uniqueN(alleles$snp_id[unmapped]))
alleles <- alleles[!unmapped]
stopifnot(nrow(alleles) > 0L,
          setequal(sub("^chr", "", as.character(alleles$CHROM)), as.character(1:22)))
report$used_allele_rows <- nrow(alleles)
report$used_allele_cells <- uniqueN(alleles$cell)

receipt <- file.path(out, "validation.json")
if (checking) {
  saved <- jsonlite::read_json(receipt, simplifyVector = TRUE)
  status <- saved$result
} else {
  stopifnot(!file.exists(out), dir.create(out))
  status <- run_numbat(count_mat = counts, lambdas_ref = ref_hca, df_allele = alleles,
                       genome = "hg38", out_dir = out, ncores = threads,
                       ncores_nni = threads, plot = TRUE)
}
stopifnot(is.character(status), length(status) == 1L, !is.na(status))
report$result <- status
log_lines <- readLines(file.path(out, "log.txt"), warn = FALSE)
logged <- function(msg) any(grepl(msg, log_lines, fixed = TRUE))
last_round <- function(stem, ext) {
  rx <- paste0("^", stem, "_([0-9]+)", ext, "$")
  found <- list.files(out, pattern = rx)
  if (!length(found)) stop("Missing ", stem, " output")
  max(as.integer(sub(rx, "\\1", found)))
}
iteration <- last_round("bulk_subtrees", "\\.tsv\\.gz")
report$iterations <- iteration
path <- function(stem, ext = ".tsv") file.path(out, paste0(stem, "_", iteration, ext))
check_bulk <- function(file) {
  bulk <- tab(file, select = "CHROM", header = TRUE)
  stopifnot("CHROM" %in% names(bulk), nrow(bulk) > 0L)
}
check_joint <- function() {
  j <- tab(path("joint_post"), select = c("cell", "p_cnv"), colClasses = cell_class, header = TRUE)
  stopifnot(all(c("cell", "p_cnv") %in% names(j)), nrow(j) > 0L,
            all(j$cell %in% cells), all(is.finite(j$p_cnv) & j$p_cnv >= 0 & j$p_cnv <= 1))
  uniqueN(j$cell)
}
check_bulk(path("bulk_subtrees", ".tsv.gz"))
if (identical(status, "Success")) {
  stopifnot(logged("All done!"), iteration == last_round("segs_consensus", "\\.tsv"))
  report$consensus_segments <- nrow(tab(path("segs_consensus"), header = TRUE))
  report$joint_posterior_cells <- check_joint()
  clones <- tab(path("clone_post"), colClasses = cell_class, header = TRUE)
  stopifnot(report$consensus_segments > 0L, "cell" %in% names(clones),
            nrow(clones) > 0L, !anyDuplicated(clones$cell), all(clones$cell %in% cells),
            inherits(readRDS(path("tree_final", ".rds")), "tbl_graph"))
  check_bulk(file.path(out, "bulk_clones_final.tsv.gz"))
  for (png in c(path("panel", ".png"), file.path(out, "bulk_clones_final.png"))) {
    stopifnot(file.size(png) > 24L, identical(readBin(png, "raw", 8L),
              as.raw(c(137, 80, 78, 71, 13, 10, 26, 10))))
  }
  report$clone_posterior_cells <- nrow(clones)
  report$outcome <- "CNV_INFERRED"
} else {
  stops <- c(NO_CNV_AFTER_PSEUDOBULK_FILTER = "No CNV remains after filtering by LLR in pseudobulks.",
             NO_CLONE_AFTER_SIZE_FILTER = "No clones remain after filtering by size.",
             NO_CNV_AFTER_CELL_FILTER = "No CNV remains after filtering by entropy in single cells.")
  hit <- which(vapply(stops, function(s) startsWith(status, s), logical(1)))
  stopifnot(length(hit) == 1L, logged(status), !logged("All done!"))
  report$outcome <- names(stops)[hit]
  if (report$outcome == "NO_CNV_AFTER_CELL_FILTER") {
    report$joint_posterior_cells <- check_joint()
  }
}
report$passed <- TRUE
if (checking) {
  for (key in names(report)) {
    if (!isTRUE(all.equal(saved[[key]], report[[key]]))) stop("Stale validation field: ", key)
  }
} else {
  report$cores <- threads
  jsonlite::write_json(report, receipt, auto_unbox = TRUE, pretty = TRUE)
}
message(id, " ", report$outcome)
