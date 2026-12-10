## tests/test_step5_genFigs.R -- end-to-end test for the merged step5
## (significant-model summary + figures, meta-driven, optional clinical).
## Merge step 5.
##
##   A. 24-patient full merged pipeline step1 -> 2 -> 3 -> 4a/4b/4c -> 5:
##      end-to-end run of the REAL pipeline; the result block is
##      EXECUTED (summary table + KM curves + comparison figure) on the
##      REAL step4 cluster rdas.  Since the production-faithful
##      per-patient explore range (commit 1058202: 2..Inf) changed the
##      fixture's integrated clusters, the real fixture stats no longer
##      clear step5's q.model < 0.05 filter -- no toy fixture in the
##      repo does (testthat's 8-patient toy also lands on the no-op
##      path).  So, mirroring the frozen-compare harness's synsig case
##      (tests/compare/lib/compare-lib.R, cmp_inject_synsig_stats), the
##      three stats rdas are OVERWRITTEN with one synthetic significant
##      row per method (real schema, strata summing to n=24, cns that
##      exist in the real cluster rdas) right before step5.  Fixed
##      values: a code-path test, not a data claim.  kmfor = best.
##   B. 8-patient zero-event acceptance: 0-row stats tables -> clean
##      no-op (nonesig.txt marker, no table, no figures)
##   C. 24-patient without clinical: no stats tables at all -> clean no-op
##   D. filter-empty: synsig stats with the model q bumped above the
##      frozen q.model < 0.05 filter (O14: the filter is hard-coded;
##      pmodel only governs step4) -> everything filtered out -> clean
##      no-op (the frozen code crashed here: max() on empty under
##      warn=2 / points() on NULL)
##   E. kmfor = all: KM curves for every existing (met, cn) of each
##      method PRESENT IN THE TABLE, the best cn under the km_best_
##      name (frozen semantics: a method without facet rows gets none)
##   F. kmfor = none: table + comparison figure, no KM curves
##   G. single-facet LRA row (re-injected over A's synsig LRA row):
##      proves the KM prefix map resolves LRAcluster ->
##      lra.clusters.<cn>.Rda (O6) for a one-facet model row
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
## O27c (split tables) touches only step5: the slow step4 memoized
## stages stay valid, so v3 is KEPT -- clear the A.step5 done-marker by
## hand to force A.step5 against the changed step5
ver <- "v3" ## O27 (rounding kept, 3-col step4 schema, two-version comparison figure): invalidate memoized stages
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

## O27c: the N_eff tables are SPLIT by population, each keeping the
## ORIGINAL pipeline's 12 column names with the facet/stratum name in
## column 1.  significant_model_results.csv carries the SURVIVAL cohort
## (grSize/refSize = the fit-set strata, fullSize = the fit set, prod =
## N_eff on the fit set -- the primary score); a frozen world (fit set
## == network) reproduces the frozen table exactly in columns 2-13.
## significant_model_results_full.csv mirrors the schema on the full
## de-novo network, written only when the fit set is a proper subset of
## the network (same trigger as comparison_full.png)
TAB_COLS <- c("facet", "met", "model", "cn", "q", "q.model", "AIC",
              "grSize", "refSize", "fullSize", "absHR", "log2HR",
              "prod")

## the significant_model_results.csv contract; returns the table (or
## NULL) (nFull = NULL skips the fullSize check -- the litbench run's
## literature rows carry the TCGA cohort size, not the fixture's)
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
     paste("table schema (13 cols):", basename(wd)))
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
  ## the primary table's fullSize IS the fit set, so the strata must
  ## fit inside it (the lit rows' strata fit inside their own TCGA
  ## cohorts the same way)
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

## synsig injection -- mirrors cmp_inject_synsig_stats in the
## frozen-compare harness (tests/compare/lib/compare-lib.R): overwrite
## the three stats rdas with ONE synthetic significant row per method
## so the step5 result block (table + KM + figure) EXECUTES on the
## REAL step4 cluster rdas.  The real fixture stats no longer clear
## step5's q.model < 0.05 filter since the production-faithful
## per-patient explore range (2..Inf, commit 1058202) changed the
## fixture's integrated clusters, and no toy fixture in the repo yields
## a significant model (testthat's 8-patient toy lands on the no-op
## path too).  Fixed values: a code-path test, not a data claim.  The
## real table's row 1 is the schema template (fullSize stays INTEGER),
## the strata sum to the fixture's n = 24, and the cns exist in the
## real cluster rdas.  The O27 columns carry the complete-clinical
## identity (fit set == network: grSizeFull == grSize, fitSize == 24).
## Idempotent: each invocation rewrites the same three files.
SYNSIG_ROWS <- list(
  ViLoN      = list(cn = "6", AIC = "56.17", BIC = "66.18", p = "0.0012",
                    q = "0.0041", avgHR = "1.9", meanLog2HR = "0.93",
                    maxHR = "2.5", maxLog2HR = "1.32",
                    facs = "intF3 intF5",
                    log2HRs = "0.85, 1.12", pFacs = "0.012, 0.024",
                    grSize = "[18], 4, 2", grAve = "3", nSig = "2",
                    pctSig = "0.4", fitSize = "24", refSizeFull = "18",
                    grSizeFull = "4, 2"),
  SNF        = list(cn = "5", AIC = "52.44", BIC = "62.44", p = "0.0021",
                    q = "0.0062", avgHR = "1.8", meanLog2HR = "0.88",
                    maxHR = "2.3", maxLog2HR = "1.2",
                    facs = "intF2 intF4",
                    log2HRs = "0.72, 0.98", pFacs = "0.009, 0.031",
                    grSize = "[15], 5, 4", grAve = "4", nSig = "2",
                    pctSig = "0.5", fitSize = "24", refSizeFull = "15",
                    grSizeFull = "5, 4"),
  LRAcluster = list(cn = "4", AIC = "49.87", BIC = "59.87", p = "0.0011",
                    q = "0.0035", avgHR = "1.75", meanLog2HR = "0.82",
                    maxHR = "2.4", maxLog2HR = "1.05",
                    facs = "intF2 intF3 intF5",
                    log2HRs = "0.61, 0.88, 1.05",
                    pFacs = "0.007, 0.019, 0.042",
                    grSize = "[12], 5, 4, 3", grAve = "4", nSig = "3",
                    pctSig = "1", fitSize = "24", refSizeFull = "12",
                    grSizeFull = "5, 4, 3")
)

synsig_stats <- function(wd) {
  for (met in names(SYNSIG_ROWS)) {
    f <- file.path(wd, sprintf("THCA_cnvsnp.meth.rnaseq-int.%s.Rda", met))
    if (!file.exists(f)) stop("synsig injection: missing ", f)
    e <- new.env(); load(f, envir = e)
    st <- get("stats", envir = e)
    if (nrow(st) == 0)
      stop("synsig injection: ", met,
           " stats table is 0-row -- no schema template")
    r <- st[1, , drop = FALSE]
    r[] <- lapply(names(r), function(nm)
      if (nm == "fullSize") r[[nm]][1] else as.character(r[[nm]][1]))
    for (nm in names(SYNSIG_ROWS[[met]]))
      r[[nm]] <- as.character(SYNSIG_ROWS[[met]][[nm]])
    r$model <- "int"; r$met <- met
    e$stats <- data.frame(r, stringsAsFactors = FALSE)
    save(list = "stats", file = f, envir = e) ## NSE: list = name, not expr
  }
  invisible(NULL)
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

## the real (seeded) fixture stats no longer clear step5's q.model <
## 0.05 filter (production-faithful explore range, commit 1058202):
## inject the synsig rows so the result block executes on the REAL
## cluster rdas (see SYNSIG_ROWS).  Idempotent; runs before step5 and
## is inherited by the E/F/G/H copies of this workspace.  (step5 does
## not wipe its results dir -- clear the leftovers of a previous no-op
## run so the significant path is tested against fresh artifacts;
## only when A.step5 is actually going to run, a memoized stage keeps
## its artifacts)
synsig_stats(wdA)
if (!file.exists(file.path(done, "A.step5.done")))
  unlink(file.path(wdA, "results"), recursive = TRUE)
for (met in names(SYNSIG_ROWS)) {
  le <- new.env(); load(
    file.path(wdA, sprintf("THCA_cnvsnp.meth.rnaseq-int.%s.Rda", met)),
    envir = le)
  sr <- get("stats", envir = le)
  ok(nrow(sr) == 1 && as.numeric(sr$q) < 0.05 &&
       nzchar(as.character(sr$log2HRs)) &&
       as.character(sr$met) == met,
     paste("A: synsig row in place (", met, " cn=", sr$cn,
           " q=", sr$q, ")"))
}

s <- stage("A.step5", "A.step5.done", function()
  file.exists(file.path(wdA, "results", "significant_model_results.csv")) &&
  all(is_png(file.path(wdA, "results",
      c("km_best_ViLoN.png", "km_best_SNF.png",
        "km_best_LRAcluster.png", "comparison.png")))),
  function() r_step5("A.step5", wdA))
ok(s == 1L, "A: step5 exit 0 + result block executed (table + KM + figure)")

## the three synsig rows expand to exactly seven facet rows (2 + 2 + 3)
tbA <- check_table(wdA, 24, 7)
if (!is.null(tbA)) {
  ok(nrow(tbA) == 7, paste("A: 7 facet rows (2 + 2 + 3)"))
  keys <- sort(unique(paste(tbA$met, tbA$model, tbA$cn, sep = ".")))
  wantKeys <- sort(c("ViLoN.int.6", "SNF.int.5", "LRAcluster.int.4"))
  ok(identical(keys, wantKeys),
     paste("A: the model keys are the three synsig rows: ",
           paste(keys, collapse = " ")))
  ok(identical(sort(tbA$facet),
               c("intF2", "intF2", "intF3", "intF3", "intF4",
                 "intF5", "intF5")),
     "A: the facet expansion is 2 + 2 + 3 in the SYNSIG_ROWS order")
  ## the table order is the frozen one: descending primary N_eff
  ok(identical(tbA$prod, sort(tbA$prod, decreasing = TRUE)),
     "A: rows ordered by -prod (frozen table order)")
  ## one row pinned end-to-end (rounded-math N_eff on the fit set):
  ## ViLoN intF3, log2HR 0.85 -> absHR round(2^0.85, 2) = 1.80,
  ## floor(round((1.80-1)*4, 2) / 24 * 1000) = floor(133.33) = 133
  v <- tbA[tbA$met == "ViLoN" & tbA$facet == "intF3", , drop = FALSE]
  ok(nrow(v) == 1 && v$grSize[1] == 4 && v$refSize[1] == 18 &&
       v$absHR[1] == 1.8 && v$prod[1] == 133,
     paste("A: the ViLoN intF3 row (grSize 4 of 24, absHR",
           v$absHR[1], "-> prod", v$prod[1], ")"))
}
ok(!file.exists(file.path(wdA, "results", "nonesig.txt")),
   "A: no no-op marker on the significant path")
kmA <- list.files(file.path(wdA, "results"), pattern = "^km_")
ok(identical(sort(kmA), c("km_best_LRAcluster.png", "km_best_SNF.png",
                          "km_best_ViLoN.png")),
   paste("A: kmfor = best -> one KM curve per method present in the",
         "table, INCLUDING LRAcluster (loading lra.clusters.4.Rda",
         "proves the O6 prefix map; section G re-proves it for a",
         "single-facet row)"))
## O27 split contract: here the fit set equals the full network
## (complete clinical), so neither full-network artifact is written
ok(!file.exists(file.path(wdA, "results", "comparison_full.png")),
   "A: no comparison_full.png (fit set == full network, single figure)")
ok(!file.exists(file.path(wdA, "results", "significant_model_results_full.csv")),
   "A: no significant_model_results_full.csv (fit set == full network)")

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
cat("D. filter-empty (no model clears q.model < 0.05 -> no-op)\n")
wdD <- copy_case(wdA, file.path(base, "D"), "D.step5")
synsig_stats(wdD)
## O14: step5's significance filter is the frozen q.model < 0.05
## (pmodel only governs step4's model selection into the stats
## tables) -- so the filter-empty world is built by setting EVERY
## model row's q above the threshold
for (f in list.files(wdD, pattern = "-int\\.[A-Za-z]+\\.Rda$")) {
  e <- new.env(); load(file.path(wdD, f), envir = e)
  st <- get("stats", envir = e)
  st$q <- "0.42"
  e$stats <- st
  save(list = "stats", file = file.path(wdD, f), envir = e)
}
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
synsig_stats(wdE)
set_cfg(wdE, "kmfor", "all")
s <- stage("E.step5", "E.step5.done", function()
  file.exists(file.path(wdE, "results", "significant_model_results.csv")) &&
  length(list.files(file.path(wdE, "results"), pattern = "^km_")) == 24 &&
  is_png(file.path(wdE, "results", "comparison.png")),
  function() r_step5("E.step5", wdE))
ok(s == 1L, "E: step5 exit 0 with kmfor = all")
check_table(wdE, 24, 7)
kmE <- list.files(file.path(wdE, "results"), pattern = "^km_")
## frozen semantics: kmfor = all iterates the methods present in the
## (filtered) table -- here ALL three (the synsig table carries a row
## per method), 8 existing cns each, the best cn under the km_best_
## name and the other 7 under km_all_
ok(identical(sort(kmE[grep("^km_best_", kmE)]),
             c("km_best_LRAcluster.png", "km_best_SNF.png",
               "km_best_ViLoN.png")),
   "E: one km_best per table method (the best cn takes the best name)")
ok(length(grep("^km_all_", kmE)) == 21,
   "E: 21 km_all curves (8 cn x 3 methods minus the 3 best)")
ok(length(grep("^km_all_LRAcluster[.][0-9]+[.]png$", kmE)) == 7,
   "E: 7 LRA km_all curves (the lra prefix map under kmfor = all, O6)")
for (met in c("ViLoN", "SNF", "LRAcluster")) {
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
synsig_stats(wdF)
set_cfg(wdF, "kmfor", "none")
s <- stage("F.step5", "F.step5.done", function()
  file.exists(file.path(wdF, "results", "significant_model_results.csv")) &&
  length(list.files(file.path(wdF, "results"), pattern = "^km_")) == 0 &&
  is_png(file.path(wdF, "results", "comparison.png")),
  function() r_step5("F.step5", wdF))
ok(s == 1L, "F: step5 exit 0 with kmfor = none")
check_table(wdF, 24, 7)
ok(length(list.files(file.path(wdF, "results"), pattern = "^km_")) == 0,
   "F: no KM curves with kmfor = none")
ok(is_png(file.path(wdF, "results", "comparison.png")),
   "F: comparison.png is a real PNG")

## ------------------------------------------------------------------
cat("G. single-facet LRA row (re-proves the O6 prefix map)\n")
wdG <- copy_case(wdA, file.path(base, "G"), "G.step5")
synsig_stats(wdG)
## A's synsig LRA row is a 2-facet model; narrow it to ONE facet
## (grSize "[15], 9" = 15 reference + 9 stratum, nSig = 1) so the
## KM path has to resolve the LRAcluster -> lra cluster-rda prefix
## (O6: the frozen code loaded tolower(met) = "lracluster", a name no
## rda carries) for a one-facet model row
gf <- file.path(wdG, "THCA_cnvsnp.meth.rnaseq-int.LRAcluster.Rda")
inG <- new.env(); load(gf, envir = inG)
stG <- get("stats", envir = inG)
iG <- which(as.numeric(stG$cn) == 4)
stG$grSize[iG] <- "[15], 9"
stG$log2HRs[iG] <- "2.98"
stG$pFacs[iG] <- "0.01"
stG$nSig[iG] <- "1"
stG$pctSig[iG] <- "0.33"
## O27: keep the injected row self-consistent with step4's invariant
## (facs / log2HRs / grSize / grSizeFull are all built from the SAME
## significant-facet set): the facet name and the full-network strata
## (this complete-clinical world: the full strata == the fit-set
## strata, and both sum to fullSize)
stG$facs[iG] <- "intF3"
stG$grSizeFull[iG] <- "9"
stG$refSizeFull[iG] <- "15"
stG$fitSize[iG] <- "24"
inG$stats <- stG
save(list = "stats", file = gf, envir = inG)
s <- stage("G.step5", "G.step5.done", function()
  file.exists(file.path(wdG, "results", "significant_model_results.csv")) &&
  all(is_png(file.path(wdG, "results",
      c("km_best_LRAcluster.png", "km_best_SNF.png", "km_best_ViLoN.png",
        "comparison.png")))),
  function() r_step5("G.step5", wdG))
ok(s == 1L, "G: step5 exit 0 with the single-facet LRA row")
tbG <- check_table(wdG, 24, 5)
if (!is.null(tbG)) {
  keys <- sort(unique(paste(tbG$met, tbG$model, tbG$cn, sep = ".")))
  wantKeys <- sort(c("ViLoN.int.6", "SNF.int.5", "LRAcluster.int.4"))
  ok(identical(keys, wantKeys),
     paste("G: table = synsig facets + the single-facet LRA row: ",
           paste(keys, collapse = " ")))
  lr <- tbG[tbG$met == "LRAcluster", , drop = FALSE]
  ok(nrow(lr) == 1 && lr$facet[1] == "intF3" &&
       lr$grSize[1] == 9 && lr$refSize[1] == 15,
     paste("G: the LRA row is the single intF3 facet (grSize =",
           lr$grSize[1], ", refSize =", lr$refSize[1], ")"))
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
synsig_stats(wdH)
set_cfg(wdH, "litbench", "tcga_cell14_clinRiskRes.txt")
s <- stage("H.step5", "H.step5.done", function()
  file.exists(file.path(wdH, "results", "significant_model_results.csv")) &&
  is_png(file.path(wdH, "results", "comparison.png")),
  function() r_step5("H.step5", wdH))
ok(s == 1L, "H: step5 exit 0 with the literature benchmark enabled")
tbH <- check_table(wdH, NULL, 10,
                   mets = c("ViLoN", "SNF", "LRAcluster", "clinical"),
                   models = c("int", "tcga14_macis", "tcga14_risk"))
if (!is.null(tbH)) {
  lit <- tbH[tbH$met == "clinical", ]
  ok(nrow(lit) == 3,
     paste("H: the 3 q < 0.05 literature rows are appended (nrow =",
           nrow(lit), ")"))
  ok(all(is.na(lit$AIC)),
     "H: literature rows carry AIC = NA (frozen semantics)")
  ok(all(is.na(lit$facet)),
     "H: literature rows carry facet = NA (their strata name no facet)")
  ok(identical(lit$q.model, lit$q),
     "H: literature rows set q.model <- q (frozen semantics)")
  real <- tbH[tbH$met != "clinical", ]
  ok(identical(sort(unique(paste(real$met, real$model, real$cn,
                                sep = "."))),
               sort(c("SNF.int.5", "LRAcluster.int.4", "ViLoN.int.6"))),
     "H: the synsig facet rows are unchanged")
}
## the literature rows belong to the PRIMARY table only (their strata
## are relative to their own cohorts), and they never trigger the
## full-network artifacts
ok(!file.exists(file.path(wdH, "results", "significant_model_results_full.csv")),
   "H: no significant_model_results_full.csv (lit rows never trigger it)")
kmH <- list.files(file.path(wdH, "results"), pattern = "^km_")
ok(identical(sort(kmH), c("km_best_LRAcluster.png", "km_best_SNF.png",
                          "km_best_ViLoN.png")),
   "H: KM curves are unaffected by the benchmark")
ok(is_png(file.path(wdH, "results", "comparison.png")),
   "H: comparison.png (with the literature reference points) is a real PNG")

## ------------------------------------------------------------------
cat(if (fails) sprintf("\n%d FAILURE(S)\n", fails) else "\nALL PASS\n")
quit(status = if (fails) 1L else 0L)
