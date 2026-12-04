# ---------------------------------------------------------------------------
# Build the test fixtures from the full THCA input (tcga_datasets.zip,
# extracted into scratch/tcga_datasets/):
#
#   tests/fixtures/thca_toy_<n_pat>.rda                 3 types (rnaseqT,
#                                                       methT, cnvsnpT,
#                                                       clinicalData)
#   tests/fixtures/thca_toy_<n_pat>.rnaseq.cnvsnp.rda   2 types (no methT)
#   tests/fixtures/go_extract.tsv                       k_go GO terms, each
#                                                       with >=1 fixture gene
#   tests/fixtures/kegg_extract.tsv                     k_kegg pathways,
#                                                       same rule
#   tests/fixtures/kegg_extract.ids                     same pathways, in the
#                                                       original .ids file
#                                                       order
#   tests/fixtures/manifest.txt                         parameters + source
#                                                       hash
#
# Patient selection (deterministic): ALL patients with a survival event
# (vitalstatus == "1"), plus as many first-sorted alive patients as needed
# to reach n_pat, then sorted.  The frozen pipeline scripts need
# n_pat >= 21 (SNF K=20 requires n >= K+1) and benefit from events (zero
# events makes every cox model degenerate), so the default n_pat is 24.
#
# Feature selection (deterministic, PER TYPE): first n_rna / n_meth /
# n_cnvsnp genes by sorted rowname.  The counts deliberately DIFFER across
# types (mirroring production, where rnaseq/meth/cnvsnp have very different
# feature counts) because the online LRAcluster script uses sapply() over
# the type matrices: identical shapes make sapply simplify to a 3-D array,
# which LRAcluster() rejects ("the input data must be a list!").
#
# Usage:  Rscript tests/make_fixture.R [n_pat=24] [n_rna=500] [n_meth=480]
#                                   [n_cnvsnp=420] [k_go=300] [k_kegg=40]
# (run from a tree that has scratch/tcga_datasets/ and data/)
# ---------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
n_pat    <- if (length(args) >= 1) as.integer(args[1]) else 24L
n_rna    <- if (length(args) >= 2) as.integer(args[2]) else 500L
n_meth   <- if (length(args) >= 3) as.integer(args[3]) else 480L
n_cnvsnp <- if (length(args) >= 4) as.integer(args[4]) else 420L
k_go     <- if (length(args) >= 5) as.integer(args[5]) else 300L
k_kegg   <- if (length(args) >= 6) as.integer(args[6]) else 40L

src <- file.path("scratch", "tcga_datasets", "rnaseq.meth.cnvsnp.T.comPatients.THCA.rda")
if (!file.exists(src))
  stop("missing ", src, " -- extract tcga_datasets.zip into scratch/ first")

e <- new.env(); load(src, envir = e)

common <- Reduce(intersect,
                 lapply(c("rnaseqT", "methT", "cnvsnpT"),
                        function(k) colnames(e[[k]])))
cl_all <- e[["clinicalData"]]
srt    <- sort(common)
vs     <- cl_all[srt, "vitalstatus"]
dead   <- srt[vs == "1"]
alive  <- srt[vs == "0"]
n_d    <- min(n_pat, length(dead))
n_a    <- n_pat - n_d
if (n_a > length(alive))
  stop("not enough alive patients for n_pat=", n_pat)
keep_s <- sort(c(dead[seq_len(n_d)], alive[seq_len(n_a)]))

mkmat <- function(k, n) e[[k]][head(sort(rownames(e[[k]])), n), keep_s, drop = FALSE]
rnaseqT <- mkmat("rnaseqT", n_rna)
methT   <- mkmat("methT", n_meth)
cnvsnpT <- mkmat("cnvsnpT", n_cnvsnp)
clinicalData <- cl_all[keep_s, , drop = FALSE]

dir.create("tests/fixtures", recursive = TRUE, showWarnings = FALSE)
f3 <- file.path("tests/fixtures", sprintf("thca_toy_%d.rda", length(keep_s)))
save(rnaseqT, methT, cnvsnpT, clinicalData, file = f3)
f2 <- sub("\\.rda$", ".rnaseq.cnvsnp.rda", f3)
save(rnaseqT, cnvsnpT, clinicalData, file = f2)

# --- annotation extracts ----------------------------------------------------
# pick the first k terms (file order) whose gene list contains >=1 fixture
# gene (genes = the rnaseq features)
sel_terms <- function(f, k, genes) {
  lines <- readLines(f, warn = FALSE)
  keep  <- vapply(lines, function(ln) {
    g <- unlist(strsplit(ln, "\t"))[-1]
    any(g %in% genes)
  }, logical(1))
  lines[keep][seq_len(min(k, sum(keep)))]
}
genes     <- rownames(rnaseqT)
go_lines  <- sel_terms("data/c5.bp.v6.0.symbols.tsv", k_go, genes)
keg_lines <- sel_terms("data/c2.cp.kegg.v6.0.symbols.tsv", k_kegg, genes)
if (length(go_lines) == 0 || length(keg_lines) == 0)
  stop("annotation extract came out empty -- fixture genes do not overlap tables?")
writeLines(go_lines,  file.path("tests/fixtures", "go_extract.tsv"))
writeLines(keg_lines, file.path("tests/fixtures", "kegg_extract.tsv"))

keg_names <- sub("\t.*", "", keg_lines)
ids <- readLines("data/c2.cp.kegg.v6.0.symbols.ids", warn = FALSE)
writeLines(ids[ids %in% keg_names], file.path("tests/fixtures", "kegg_extract.ids"))
if (length(ids[ids %in% keg_names]) != length(keg_lines))
  stop("kegg_extract.ids does not cover the kegg extract (stale .ids table?)")

writeLines(c(
  paste0("source=", src),
  paste0("src_md5=", as.character(tools::md5sum(src))),
  paste0("n_pat=", length(keep_s)),
  paste0("n_events=", n_d),
  paste0("n_alive=", n_a),
  paste0("n_rna=", nrow(rnaseqT)),
  paste0("n_meth=", nrow(methT)),
  paste0("n_cnvsnp=", nrow(cnvsnpT)),
  paste0("k_go=", length(go_lines)),
  paste0("k_kegg=", length(keg_lines))
), file.path("tests/fixtures", "manifest.txt"))

cat("fixtures written to tests/fixtures/:\n")
print(list.files("tests/fixtures"))
cat(sprintf("  3-type: %s   (rnaseqT %s | methT %s | cnvsnpT %s | clinical %d rows, %d events)\n",
            f3, paste(dim(rnaseqT), collapse = "x"), paste(dim(methT), collapse = "x"),
            paste(dim(cnvsnpT), collapse = "x"), nrow(clinicalData), n_d))
cat(sprintf("  2-type: %s\n", f2))
cat(sprintf("  extracts: %d GO terms, %d pathways\n", length(go_lines), length(keg_lines)))
