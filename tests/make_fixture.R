# ---------------------------------------------------------------------------
# Build the test fixtures from the full THCA input (tcga_datasets.zip,
# extracted into scratch/tcga_datasets/):
#
#   tests/fixtures/thca_toy_8x500.rda                  3 types (rnaseqT, methT,
#                                                       cnvsnpT, clinicalData)
#   tests/fixtures/thca_toy_8x500.rnaseq.cnvsnp.rda    2 types (no methT) --
#                                                       the case current code rejects
#   tests/fixtures/go_extract.tsv                      k_go GO terms, each with >=1
#                                                       fixture gene (file order)
#   tests/fixtures/kegg_extract.tsv                    k_kegg pathways, same rule
#   tests/fixtures/kegg_extract.ids                    same pathways, in the
#                                                       original .ids file order
#   tests/fixtures/manifest.txt                        parameters + source hash
#
# Deterministic: first n_pat common samples (sorted), first n_gen genes per
# type (sorted rownames), first K annotation terms in file order.
#
# Usage:  Rscript tests/make_fixture.R [n_pat=8] [n_gen=500] [k_go=300] [k_kegg=40]
# ---------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
n_pat  <- if (length(args) >= 1) as.integer(args[1]) else 8L
n_gen  <- if (length(args) >= 2) as.integer(args[2]) else 500L
k_go   <- if (length(args) >= 3) as.integer(args[3]) else 300L
k_kegg <- if (length(args) >= 4) as.integer(args[4]) else 40L

src <- file.path("scratch", "tcga_datasets", "rnaseq.meth.cnvsnp.T.comPatients.THCA.rda")
if (!file.exists(src))
  stop("missing ", src, " -- extract tcga_datasets.zip into scratch/ first")

e <- new.env(); load(src, envir = e)

common <- Reduce(intersect,
                 lapply(c("rnaseqT", "methT", "cnvsnpT"), function(k) colnames(e[[k]])))
keep_s <- sort(common)[seq_len(min(n_pat, length(common)))]

mkmat <- function(k) e[[k]][head(sort(rownames(e[[k]])), n_gen), keep_s, drop = FALSE]
rnaseqT <- mkmat("rnaseqT")
methT   <- mkmat("methT")
cnvsnpT <- mkmat("cnvsnpT")
clinicalData <- e[["clinicalData"]][keep_s, , drop = FALSE]

dir.create("tests/fixtures", recursive = TRUE, showWarnings = FALSE)
f3 <- file.path("tests/fixtures", sprintf("thca_toy_%dx%d.rda",
                                           length(keep_s), n_gen))
save(rnaseqT, methT, cnvsnpT, clinicalData, file = f3)
f2 <- sub("\\.rda$", ".rnaseq.cnvsnp.rda", f3)
save(rnaseqT, cnvsnpT, clinicalData, file = f2)

# --- annotation extracts ----------------------------------------------------
# pick the first k terms (file order) whose gene list contains >=1 fixture gene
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

keg_names <- sub("\\t.*", "", keg_lines)
ids <- readLines("data/c2.cp.kegg.v6.0.symbols.ids", warn = FALSE)
writeLines(ids[ids %in% keg_names], file.path("tests/fixtures", "kegg_extract.ids"))
if (length(ids[ids %in% keg_names]) != length(keg_lines))
  stop("kegg_extract.ids does not cover the kegg extract (stale .ids table?)")

writeLines(c(
  paste0("source=", src),
  paste0("src_md5=", as.character(tools::md5sum(src))),
  paste0("n_pat=", length(keep_s)),
  paste0("n_gen=", n_gen),
  paste0("k_go=", length(go_lines)),
  paste0("k_kegg=", length(keg_lines))
), file.path("tests/fixtures", "manifest.txt"))

cat("fixtures written to tests/fixtures/:\n")
print(list.files("tests/fixtures"))
cat(sprintf("  3-type: %s   (rnaseqT %s | methT %s | cnvsnpT %s | clinical %d rows)\n",
            f3, paste(dim(rnaseqT), collapse = "x"), paste(dim(methT), collapse = "x"),
            paste(dim(cnvsnpT), collapse = "x"), nrow(clinicalData)))
cat(sprintf("  2-type: %s\n", f2))
cat(sprintf("  extracts: %d GO terms, %d pathways\n", length(go_lines), length(keg_lines)))
