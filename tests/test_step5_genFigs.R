## tests/test_step5_genFigs.R -- end-to-end test for the merged step5
## (significant-model summary + figures, meta-driven, optional clinical).
## Merge step 5.
##
##   A. 24-patient full merged pipeline step1 -> 2 -> 3 -> 4a/4b/4c -> 5:
##      the real (seeded) fixture yields significant facets
##      (pmodel = 1): the result block EXECUTES (summary table + KM
##      curves + comparison figure); the table rows are the facet
##      expansion of the step4 stats (ViLoN cn2, SNF cn7/cn8 --
##      LRAcluster's stats rows all have empty log2HRs and expand to
##      zero rows); kmfor = best
##   B. 8-patient zero-event acceptance: 0-row stats tables -> clean
##      no-op (nonesig.txt marker, no table, no figures)
##   C. 24-patient without clinical: no stats tables at all -> clean no-op
##   D. filter-empty: real stats, pmodel = 0.0001 -> everything filtered
##      out -> clean no-op (the frozen code crashed here: max() on empty
##      under warn=2 / points() on NULL)
##   E. kmfor = all: KM curves for every existing (met, cn) of each
##      method PRESENT IN THE TABLE, the best cn under the km_best_
##      name (frozen semantics: a method without facet rows gets none)
##   F. kmfor = none: table + comparison figure, no KM curves
##   G. synthetic significant LRA facet (injected into the real LRA
##      stats rda, mirroring the harness's synsig design): proves the
##      KM prefix map resolves LRAcluster -> lra.clusters.<cn>.Rda (O6)
##   H. litbench opt-in (tcga_cell14_clinRiskRes.txt): the literature
##      rows are appended to the table (q < 0.05, AIC NA, q.model <- q)
##      and the real rows stay unchanged
##
## LONG-RUNNING (~15 min first time): every stage is memoized under
## /tmp/opencode (or $VILON_STEP5_TMP) with a done-marker, so a
## re-invocation resumes after a mid-run crash.  Bump VERSION below to
## invalidate all memoized stages.
##
## Run:  Rscript tests/test_step5_genFigs.R
## Exits 0 on success, 1 on any failure.

test_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE),
                                      value = TRUE)[1])
test_dir <- dirname(normalizePath(test_file))
repo_root <- normalizePath(file.path(test_dir, ".."))

fails <- 0
ok <- function(cond, msg) {
  if (isTRUE(cond)) cat("  ok:", msg, "\n")
  else { cat("FAIL:", msg, "\n"); fails <<- fails + 1 }
}

## the child Rscripts inherit VILON_ROOT from this process
Sys.setenv(VILON_ROOT = repo_root)

base <- Sys.getenv("VILON_STEP5_TMP", unset = "")
if (!nzchar(base)) base <- file.path("/tmp/opencode", "vilon_step5_test")
ver <- "v1"
vfile <- file.path(base, "VERSION")
if (!file.exists(vfile) || readLines(vfile, warn = FALSE)[1] != ver) {
  unlink(base, recursive = TRUE)
  dir.create(base, recursive = TRUE, showWarnings = FALSE)
}
writeLines(ver, vfile)
dir.create(file.path(base, "logs"), showWarnings = FALSE, recursive = TRUE)
done <- file.path(base, "done"); dir.create(done, showWarnings = FALSE)

## -- helpers ----------------------------------------------------------------

run_cmd <- function(label, cmd, wd = NULL) {
  full <- if (is.null(wd)) cmd else paste0("cd ", shQuote(wd), " && ", cmd)
  log <- file.path(base, "logs", paste0(label, ".log"))
  st <- system(paste0(full, " > ", shQuote(log), " 2>&1"))
  out <- if (file.exists(log)) readLines(log, warn = FALSE) else character(0)
  invisible(list(status = as.integer(st), out = out, log = log))
}

## run a stage unless its done-marker is present; the marker is written
## only when the exit status is 0 AND the stage's artifacts are complete
stage <- function(label, dname, ready, runner) {
  df <- file.path(done, dname)
  if (file.exists(df)) {
    cat("  [memo]", label, "\n")
    return(invisible(1L))
  }
  res <- runner()
  good <- res$status == 0L && isTRUE(ready())
  if (good) file.create(df) else unlink(df)
  if (!good) {
    cat("  [FAIL]", label, "(status", res$status, ")\n   log:", res$log, "\n   ",
        paste(tail(res$out, 8), collapse = "\n   "), "\n")
  }
  invisible(as.integer(good))
}

## write the input CSVs for a fixture rda; returns the patient barcodes
materialize <- function(dir, fxfile, can = "THCA") {
  fx <- new.env()
  load(file.path(repo_root, "tests", "fixtures", fxfile), envir = fx)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  for (t in c("rnaseq", "meth", "cnvsnp"))
    write.csv(as.data.frame(get(paste0(t, "T"), envir = fx)),
              file.path(dir, paste0(can, ".", t, ".csv")), row.names = TRUE)
  cl <- fx$clinicalData
  write.csv(data.frame(sample = rownames(cl),
                       as.data.frame(cl, stringsAsFactors = FALSE),
                       row.names = rownames(cl), check.names = FALSE),
            file.path(dir, paste0(can, ".clinical.csv")))
  invisible(colnames(fx$rnaseqT)) ## patients are COLUMNS
}

## the gene-set extracts (step3/step4 resolve them CWD-first)
seed_data <- function(wd) {
  dd <- file.path(wd, "data"); dir.create(dd, showWarnings = FALSE)
  fx <- file.path(repo_root, "tests", "fixtures")
  invisible(file.copy(file.path(fx, "go_extract.tsv"),
            file.path(dd, "c5.bp.v6.0.symbols.tsv"), overwrite = TRUE))
  invisible(file.copy(file.path(fx, "kegg_extract.tsv"),
            file.path(dd, "c2.cp.kegg.v6.0.symbols.tsv"), overwrite = TRUE))
  invisible(file.copy(file.path(fx, "kegg_extract.ids"),
            file.path(dd, "c2.cp.kegg.v6.0.symbols.ids"), overwrite = TRUE))
}

write_config <- function(dir, cores = "8") {
  writeLines(c("kmin\t2", "kmax\t9", "pmodel\t1", "ppairwise\t0.05",
               "coxfor\tall", "kmfor\tbest", "snf\tsnf", "lra\tlra",
               paste0("cores\t", cores), "snf.K\t5", "snf.alpha\t0.5",
               "snf.T\t10"),
             file.path(dir, "config.txt"))
}

r_step1 <- function(inroot, outroot) run_cmd("step1",
  paste0("Rscript ", shQuote(file.path(repo_root, "step1_getData.ViLoN.R")),
         " ", shQuote(inroot), " ", shQuote(outroot)))
r_step2 <- function(outroot) run_cmd("step2",
  paste0("Rscript ", shQuote(file.path(repo_root, "step2_normData.ViLoN.R")),
         " ", shQuote(outroot)))
r_step3 <- function(wd, j = 8) run_cmd("step3",
  paste0("snakemake -s ",
         shQuote(file.path(repo_root, "step3_genBPGs.ViLoN.py")),
         " -j ", j), wd = wd)
r_step4 <- function(label, script, wd) run_cmd(label,
  paste0("Rscript ", shQuote(file.path(repo_root, script))), wd = wd)
r_step5 <- function(label, wd) run_cmd(label,
  paste0("Rscript ", shQuote(file.path(repo_root, "step5_genFigs.R"))), wd = wd)

n_rnk <- function(wd) length(list.files(file.path(wd, "normalized"),
                              pattern = "\\.P\\.rnk$", full.names = FALSE))
n_bpg <- function(wd) length(list.files(file.path(wd, "bpgs"),
                              pattern = "\\.bpg$", full.names = FALSE))
comb <- function(wd, can = "THCA")
  file.path(wd, paste0("cnvsnp.meth.rnaseq.T.comPatients.", can, ".rda"))
meta_of <- function(wd, can = "THCA")
  file.path(wd, paste0("meta.T.comPatients.", can, ".rda"))

## rewrite one config key of the meta rda (step5 reads cfgTable from the
## meta, not from config.txt)
set_cfg <- function(wd, key, value) {
  f <- meta_of(wd)
  me <- new.env(); load(f, envir = me)
  me$cfgTable[[key]] <- value
  save(list = ls(me), file = f, envir = me) ## save() is NSE: list=ls(env)
}

## copy a finished workspace for a config-variant run, wiping the step5
## artifacts (and the done marker) so the run's outputs are fresh
copy_case <- function(src, dst, dname) {
  if (!dir.exists(dst))
    system(paste0("cp -r ", shQuote(src), " ", shQuote(dst)))
  unlink(file.path(dst, "results"), recursive = TRUE)
  unlink(file.path(done, paste0(dname, ".done")))
  invisible(dst)
}

TAB_COLS <- c("met", "model", "cn", "q", "q.model", "AIC", "grSize",
              "refSize", "fullSize", "absHR", "log2HR", "prod")

## the significant_model_results.csv contract; returns the table (or NULL)
## (nFull = NULL skips the fullSize check -- the litbench run's literature
## rows carry the TCGA cohort size, not the fixture's)
check_table <- function(wd, nFull, minRows,
                        mets = c("ViLoN", "SNF", "LRAcluster"),
                        models = "int") {
  f <- file.path(wd, "results", "significant_model_results.csv")
  if (!file.exists(f)) {
    ok(FALSE, paste("table missing in", wd))
    return(invisible(NULL))
  }
  tb <- read.csv(f, stringsAsFactors = FALSE)
  ok(identical(colnames(tb), TAB_COLS),
     paste("table schema (12 cols):", basename(wd)))
  ok(nrow(tb) >= minRows,
     paste("table has >= ", minRows, " row(s) (nrow =", nrow(tb), "):",
           basename(wd)))
  ok(all(tb$met %in% mets),
     paste("table met values are", paste(mets, collapse = "/"), ":",
           basename(wd)))
  ok(all(tb$model %in% models),
     paste("table model values are", paste(models, collapse = "/"), ":",
           basename(wd)))
  if (!is.null(nFull))
    ok(all(tb$fullSize == nFull),
       paste("table fullSize =", nFull, ":", basename(wd)))
  ok(all(tb$absHR >= 1) && all(tb$grSize >= 0) &&
     all(tb$refSize + tb$grSize <= tb$fullSize),
     paste("table geometry sane (absHR >= 1, ref+gr <= full):",
           basename(wd)))
  qn <- as.numeric(tb$q); qm <- as.numeric(tb$q.model)
  ok(all(qn >= 0 & qn <= 1) && all(qm >= 0 & qm <= 1),
     paste("table q/q.model in [0,1]:", basename(wd)))
  invisible(tb)
}

## the no-op contract: marker with the frozen line-1 text, nothing else
check_noop <- function(wd) {
  f <- file.path(wd, "results", "nonesig.txt")
  ok(file.exists(f), paste("nonesig.txt written:", basename(wd)))
  if (file.exists(f))
    ok(identical(readLines(f, n = 1, warn = FALSE)[1],
                 "No significant model found."),
       paste("nonesig.txt line 1 keeps the frozen marker text:",
             basename(wd)))
  ok(!file.exists(file.path(wd, "results", "significant_model_results.csv")),
     paste("no summary table:", basename(wd)))
  ok(length(list.files(file.path(wd, "results"), pattern = "\\.png$")) == 0,
     paste("no figures:", basename(wd)))
}

## a figure is a real PNG (magic bytes) of non-trivial size
is_png <- function(f) {
  vapply(f, function(x) {
    if (!file.exists(x) || file.size(x) < 1000) return(FALSE)
    identical(readBin(x, "raw", n = 8),
              as.raw(c(0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a)))
  }, logical(1))
}

## ------------------------------------------------------------------
cat("A. 24-patient full merged pipeline (step1 -> step5)\n")
wdA <- file.path(base, "A"); inA <- file.path(base, "A", "in")
patsA <- materialize(inA, "thca_toy_24.rda")
write_config(inA)
seed_data(wdA)

s <- stage("A.step1", "A.step1.done",
  function() file.exists(meta_of(wdA)) && file.exists(comb(wdA)),
  function() r_step1(inA, wdA))
ok(s == 1L, "A: step1 exit 0 + meta/combined rdas")

s <- stage("A.step2", "A.step2.done", function() n_rnk(wdA) == 72,
           function() r_step2(wdA))
ok(s == 1L, "A: step2 exit 0 + 72 ranked lists")

s <- stage("A.step3", "A.step3.done", function() n_bpg(wdA) == 72,
           function() r_step3(wdA))
ok(s == 1L, "A: step3 (snakemake) exit 0 + 72 bpgs")

cnsA <- 2:9
s <- stage("A.step4a", "A.step4a.done", function()
  all(file.exists(file.path(wdA, sprintf("vilon.clusters.%d.Rda", cnsA)))) &&
  file.exists(file.path(wdA, "THCA_cnvsnp.meth.rnaseq-int.ViLoN.Rda")),
  function() r_step4("A.step4a", "step4_ViLoN.R", wdA))
ok(s == 1L, "A: step4a (ViLoN) exit 0 + artifacts")

s <- stage("A.step4b", "A.step4b.done", function()
  all(file.exists(file.path(wdA, sprintf("snf.clusters.%d.Rda", cnsA)))) &&
  file.exists(file.path(wdA, "THCA_cnvsnp.meth.rnaseq-int.SNF.Rda")),
  function() r_step4("A.step4b", "step4_SNF.R", wdA))
ok(s == 1L, "A: step4b (SNF) exit 0 + artifacts")

s <- stage("A.step4c", "A.step4c.done", function()
  all(file.exists(file.path(wdA, sprintf("lra.clusters.%d.Rda", cnsA)))) &&
  file.exists(file.path(wdA, "THCA_cnvsnp.meth.rnaseq-int.LRAcluster.Rda")),
  function() r_step4("A.step4c", file.path("LRAcluster", "step4_LRAcluster.R"), wdA))
ok(s == 1L, "A: step4c (LRAcluster) exit 0 + artifacts")

s <- stage("A.step5", "A.step5.done", function()
  file.exists(file.path(wdA, "results", "significant_model_results.csv")) &&
  all(is_png(file.path(wdA, "results",
      c("km_best_ViLoN.png", "km_best_SNF.png", "comparison.png")))),
  function() r_step5("A.step5", wdA))
ok(s == 1L, "A: step5 exit 0 + result block executed (table + KM + figure)")

## the fixture's real, SEEDED stats (pmodel = 1) expand to exactly these
## facets: LRAcluster's stats rows all carry nSig = 0 (empty log2HRs)
## and expand to zero rows, so the table holds ViLoN + SNF only
tbA <- check_table(wdA, 24, 1)
if (!is.null(tbA)) {
  keys <- sort(paste(tbA$met, tbA$model, tbA$cn, sep = "."))
  wantKeys <- sort(c("ViLoN.int.2", "SNF.int.7", "SNF.int.8"))
  ok(identical(keys, wantKeys),
     paste("table rows are the facet expansion of the step4 stats: ",
           paste(keys, collapse = " ")))
}
## real-data coverage of the facet drop: the LRA stats table has model
## rows, but every row's log2HRs is empty -> zero facet rows
le <- new.env(); load(file.path(wdA, "THCA_cnvsnp.meth.rnaseq-int.LRAcluster.Rda"),
                      envir = le)
lra <- get("stats", envir = le)
ok(nrow(lra) > 0 && all(nzchar(as.character(lra$log2HRs)) == FALSE),
   paste("A: LRA stats rows exist but all have empty log2HRs (nrow =",
         nrow(lra), ") -> expand to zero facet rows"))
ok(!file.exists(file.path(wdA, "results", "nonesig.txt")),
   "A: no no-op marker on the significant path")
kmA <- list.files(file.path(wdA, "results"), pattern = "^km_")
ok(identical(sort(kmA), c("km_best_SNF.png", "km_best_ViLoN.png")),
   paste("A: kmfor = best -> one KM curve per method present in the",
         "table (LRA has no facet rows -> no LRA curve; the lra prefix",
         "map is covered by section G)"))

## ------------------------------------------------------------------
cat("B. 8-patient zero-event acceptance (0-row stats -> no-op)\n")
wdB <- file.path(base, "B"); inB <- file.path(base, "B", "in")
materialize(inB, "thca_toy_8x500.rda")
write_config(inB)
seed_data(wdB)

s <- stage("B.step1", "B.step1.done",
  function() file.exists(meta_of(wdB)) && file.exists(comb(wdB)),
  function() r_step1(inB, wdB))
ok(s == 1L, "B: step1 exit 0")
s <- stage("B.step2", "B.step2.done", function() n_rnk(wdB) == 24,
           function() r_step2(wdB))
ok(s == 1L, "B: step2 exit 0 + 24 ranked lists")
s <- stage("B.step3", "B.step3.done", function() n_bpg(wdB) == 24,
           function() r_step3(wdB))
ok(s == 1L, "B: step3 exit 0 + 24 bpgs")
cnsB <- 2:7 ## clamped to n-1 by step4
s <- stage("B.step4a", "B.step4a.done", function()
  all(file.exists(file.path(wdB, sprintf("vilon.clusters.%d.Rda", cnsB)))) &&
  file.exists(file.path(wdB, "THCA_cnvsnp.meth.rnaseq-int.ViLoN.Rda")),
  function() r_step4("B.step4a", "step4_ViLoN.R", wdB))
ok(s == 1L, "B: step4a exit 0")
s <- stage("B.step4b", "B.step4b.done", function()
  all(file.exists(file.path(wdB, sprintf("snf.clusters.%d.Rda", cnsB)))) &&
  file.exists(file.path(wdB, "THCA_cnvsnp.meth.rnaseq-int.SNF.Rda")),
  function() r_step4("B.step4b", "step4_SNF.R", wdB))
ok(s == 1L, "B: step4b exit 0")
s <- stage("B.step4c", "B.step4c.done", function()
  all(file.exists(file.path(wdB, sprintf("lra.clusters.%d.Rda", cnsB)))) &&
  file.exists(file.path(wdB, "THCA_cnvsnp.meth.rnaseq-int.LRAcluster.Rda")),
  function() r_step4("B.step4c", file.path("LRAcluster", "step4_LRAcluster.R"), wdB))
ok(s == 1L, "B: step4c exit 0")

s <- stage("B.step5", "B.step5.done", function()
  file.exists(file.path(wdB, "results", "nonesig.txt")),
  function() r_step5("B.step5", wdB))
ok(s == 1L, "B: step5 exit 0 on the 0-row stats")
check_noop(wdB)

## ------------------------------------------------------------------
cat("C. 24-patient without clinical (no stats tables -> no-op)\n")
wdC <- file.path(base, "C")
if (!dir.exists(wdC))
  system(paste0("cp -r ", shQuote(wdA), " ", shQuote(wdC)))

## strip clinicalData from the combined rda, flag the meta, and wipe A's
## run artifacts (C's expected outputs are exactly C's own runs')
de <- new.env(); load(comb(wdC), envir = de)
if (exists("clinicalData", envir = de)) rm(clinicalData, envir = de)
save(list = ls(de), file = comb(wdC), envir = de)
me <- new.env(); load(meta_of(wdC), envir = me)
me$cfgTable$clinical <- FALSE
save(list = ls(me), file = meta_of(wdC), envir = me)
for (f in list.files(wdC, pattern = "-int\\.[A-Za-z]+\\.Rda$|^vilon\\.clusters|^snf\\.clusters|^lra\\.clusters"))
  unlink(file.path(wdC, f))
unlink(file.path(wdC, "results"), recursive = TRUE)
for (d in c("C.step4a", "C.step4b", "C.step4c", "C.step5"))
  unlink(file.path(done, paste0(d, ".done")))

s <- stage("C.step4a", "C.step4a.done", function()
  all(file.exists(file.path(wdC, "results",
      sprintf("integrated_stratification_ViLoN.%d.clusters.csv", cnsA)))),
  function() r_step4("C.step4a", "step4_ViLoN.R", wdC))
ok(s == 1L, "C: step4a exit 0 without clinical")
s <- stage("C.step4b", "C.step4b.done", function()
  all(file.exists(file.path(wdC, "results",
      sprintf("integrated_stratification_SNF.%d.clusters.csv", cnsA)))),
  function() r_step4("C.step4b", "step4_SNF.R", wdC))
ok(s == 1L, "C: step4b exit 0 without clinical")
s <- stage("C.step4c", "C.step4c.done", function()
  all(file.exists(file.path(wdC, "results",
      sprintf("integrated_stratification_LRA.%d.clusters.csv", cnsA)))),
  function() r_step4("C.step4c", file.path("LRAcluster", "step4_LRAcluster.R"), wdC))
ok(s == 1L, "C: step4c exit 0 without clinical")

s <- stage("C.step5", "C.step5.done", function()
  file.exists(file.path(wdC, "results", "nonesig.txt")),
  function() r_step5("C.step5", wdC))
ok(s == 1L, "C: step5 exit 0 without stats tables")
check_noop(wdC)

## ------------------------------------------------------------------
cat("D. filter-empty (real stats, pmodel = 0.0001 -> no-op)\n")
wdD <- copy_case(wdA, file.path(base, "D"), "D.step5")
set_cfg(wdD, "pmodel", "0.0001")
s <- stage("D.step5", "D.step5.done", function()
  file.exists(file.path(wdD, "results", "nonesig.txt")),
  function() r_step5("D.step5", wdD))
ok(s == 1L, "D: step5 exit 0 when nothing clears the filter")
check_noop(wdD)
## the marker records the filter reason (line 2)
ld <- readLines(file.path(wdD, "results", "nonesig.txt"), warn = FALSE)
ok(length(ld) == 2 && grepl("significance filter", ld[2]),
   "D: no-op marker names the filter reason")

## ------------------------------------------------------------------
cat("E. kmfor = all (KM curves for every existing (met, cn) of a method",
    "present in the table)\n")
wdE <- copy_case(wdA, file.path(base, "E"), "E.step5")
set_cfg(wdE, "kmfor", "all")
s <- stage("E.step5", "E.step5.done", function()
  file.exists(file.path(wdE, "results", "significant_model_results.csv")) &&
  length(list.files(file.path(wdE, "results"), pattern = "^km_")) == 16 &&
  is_png(file.path(wdE, "results", "comparison.png")),
  function() r_step5("E.step5", wdE))
ok(s == 1L, "E: step5 exit 0 with kmfor = all")
check_table(wdE, 24, 1)
kmE <- list.files(file.path(wdE, "results"), pattern = "^km_")
## frozen semantics: kmfor = all iterates the methods present in the
## (filtered) table -- LRAcluster has no facet rows here, so no LRA curves
ok(identical(sort(kmE[grep("^km_best_", kmE)]),
             c("km_best_SNF.png", "km_best_ViLoN.png")),
   "E: one km_best per table method (the best cn takes the best name)")
ok(length(grep("^km_all_", kmE)) == 14,
   "E: 14 km_all curves (8 cn x 2 methods minus the 2 best)")
ok(length(grep("LRAcluster", kmE)) == 0,
   "E: no LRA curves (method absent from the table, frozen semantics)")
for (met in c("ViLoN", "SNF")) {
  cnsMet <- suppressWarnings(as.numeric(sub(
    paste0("km_all_", met, ".([0-9]+).png"), "\\1",
    kmE[grep(paste0("^km_all_", met, "\\."), kmE)])))
  ok(all(cnsMet %in% 2:9) && length(unique(cnsMet)) == 7,
     paste0("E: ", met, " km_all cn cover 7 of the run's 2..9"))
}
ok(is_png(file.path(wdE, "results", "comparison.png")),
   "E: comparison.png is a real PNG")

## ------------------------------------------------------------------
cat("F. kmfor = none (table + figure, no KM curves)\n")
wdF <- copy_case(wdA, file.path(base, "F"), "F.step5")
set_cfg(wdF, "kmfor", "none")
s <- stage("F.step5", "F.step5.done", function()
  file.exists(file.path(wdF, "results", "significant_model_results.csv")) &&
  length(list.files(file.path(wdF, "results"), pattern = "^km_")) == 0 &&
  is_png(file.path(wdF, "results", "comparison.png")),
  function() r_step5("F.step5", wdF))
ok(s == 1L, "F: step5 exit 0 with kmfor = none")
check_table(wdF, 24, 1)
ok(length(list.files(file.path(wdF, "results"), pattern = "^km_")) == 0,
   "F: no KM curves with kmfor = none")
ok(is_png(file.path(wdF, "results", "comparison.png")),
   "F: comparison.png is a real PNG")

## ------------------------------------------------------------------
cat("G. synthetic significant LRA facet (proves the O6 prefix map)\n")
wdG <- copy_case(wdA, file.path(base, "G"), "G.step5")
## the real (seeded) LRA stats have model rows but no significant
## facets (section A); inject one into the real LRA stats rda,
## mirroring the harness's synsig design, so the KM path has to resolve
## the LRAcluster -> lra cluster-rda prefix (O6: the frozen code loaded
## tolower(met) = "lracluster", a name no rda carries)
gf <- file.path(wdG, "THCA_cnvsnp.meth.rnaseq-int.LRAcluster.Rda")
inG <- new.env(); load(gf, envir = inG)
stG <- get("stats", envir = inG)
iG <- which(as.numeric(stG$cn) == 4)
stG$grSize[iG] <- "[15], 9"
stG$log2HRs[iG] <- "2.98"
stG$pFacs[iG] <- "0.01"
stG$nSig[iG] <- "1"
stG$pctSig[iG] <- "0.33"
inG$stats <- stG
save(list = "stats", file = gf, envir = inG)
s <- stage("G.step5", "G.step5.done", function()
  file.exists(file.path(wdG, "results", "significant_model_results.csv")) &&
  all(is_png(file.path(wdG, "results",
      c("km_best_LRAcluster.png", "km_best_SNF.png", "km_best_ViLoN.png",
        "comparison.png")))),
  function() r_step5("G.step5", wdG))
ok(s == 1L, "G: step5 exit 0 with the injected LRA facet")
tbG <- check_table(wdG, 24, 4)
if (!is.null(tbG)) {
  keys <- sort(paste(tbG$met, tbG$model, tbG$cn, sep = "."))
  wantKeys <- sort(c("ViLoN.int.2", "SNF.int.7", "SNF.int.8",
                     "LRAcluster.int.4"))
  ok(identical(keys, wantKeys),
     paste("G: table = real facets + injected LRA facet: ",
           paste(keys, collapse = " ")))
}
kmG <- list.files(file.path(wdG, "results"), pattern = "^km_")
ok(identical(sort(kmG), c("km_best_LRAcluster.png", "km_best_SNF.png",
                          "km_best_ViLoN.png")),
   paste("G: kmfor = best -> one KM curve per table method, INCLUDING",
         "LRAcluster (loading lra.clusters.4.Rda proves the O6 map)"))

## ------------------------------------------------------------------
cat("H. litbench = tcga_cell14_clinRiskRes.txt (opt-in literature",
    "benchmark)\n")
wdH <- copy_case(wdA, file.path(base, "H"), "H.step5")
set_cfg(wdH, "litbench", "tcga_cell14_clinRiskRes.txt")
s <- stage("H.step5", "H.step5.done", function()
  file.exists(file.path(wdH, "results", "significant_model_results.csv")) &&
  is_png(file.path(wdH, "results", "comparison.png")),
  function() r_step5("H.step5", wdH))
ok(s == 1L, "H: step5 exit 0 with the literature benchmark enabled")
tbH <- check_table(wdH, NULL, 3,
                   mets = c("ViLoN", "SNF", "LRAcluster", "clinical"),
                   models = c("int", "tcga14_macis", "tcga14_risk"))
if (!is.null(tbH)) {
  lit <- tbH[tbH$met == "clinical", ]
  ok(nrow(lit) == 3,
     paste("H: the 3 q < 0.05 literature rows are appended (nrow =",
           nrow(lit), ")"))
  ok(all(is.na(lit$AIC)),
     "H: literature rows carry AIC = NA (frozen semantics)")
  ok(identical(lit$q.model, lit$q),
     "H: literature rows set q.model <- q (frozen semantics)")
  real <- tbH[tbH$met != "clinical", ]
  ok(identical(sort(paste(real$met, real$model, real$cn, sep = ".")),
               sort(c("SNF.int.7", "SNF.int.8", "ViLoN.int.2"))),
     "H: the real facet rows are unchanged")
}
kmH <- list.files(file.path(wdH, "results"), pattern = "^km_")
ok(identical(sort(kmH), c("km_best_SNF.png", "km_best_ViLoN.png")),
   "H: KM curves are unaffected by the benchmark")
ok(is_png(file.path(wdH, "results", "comparison.png")),
   "H: comparison.png (with the literature reference points) is a real PNG")

## ------------------------------------------------------------------
cat(if (fails) sprintf("\n%d FAILURE(S)\n", fails) else "\nALL PASS\n")
quit(status = if (fails) 1L else 0L)
