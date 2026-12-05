## tests/test_step4_stratification.R -- end-to-end test for the merged
## step4 (ViLoN / SNF / LRAcluster stratification, meta-driven, optional
## clinical).  Merge step 4.
##
##   A. 24-patient full merged pipeline step1 -> 2 -> 3 -> 4a/4b/4c:
##      artifact contract (bpgs, cluster CSVs, KM rdas, stats rdas) and
##      the 20-column stats schema (frozen 17 + fullSize + meth + met)
##   B. 8-patient zero-event acceptance (O10): all three methods exit 0,
##      the cluster range is clamped to 2..7, and the stats rdas are
##      0-row (full-schema) tables
##   C. 24-patient without clinical data: cluster CSVs only, no KM rdas
##      and no stats rdas
##
## LONG-RUNNING (~5-10 min first time): every stage is memoized under
## /tmp/opencode (or $VILON_STEP4_TMP) with a done-marker, so a
## re-invocation resumes after a mid-run crash.  Bump VERSION below to
## invalidate all memoized stages.
##
## Run:  Rscript tests/test_step4_stratification.R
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

base <- Sys.getenv("VILON_STEP4_TMP", unset = "")
if (!nzchar(base)) base <- file.path("/tmp/opencode", "vilon_step4_test")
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

## the gene-set extracts (the compare-harness run dirs carry the same
## files in their CWD data/; step3 and step4 resolve them CWD-first)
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

n_rnk <- function(wd) length(list.files(file.path(wd, "normalized"),
                              pattern = "\\.P\\.rnk$", full.names = FALSE))
n_bpg <- function(wd) length(list.files(file.path(wd, "bpgs"),
                              pattern = "\\.bpg$", full.names = FALSE))
comb <- function(wd, can = "THCA")
  ## paste0 inside: file.path() with a leading-dot last component treats
  ## it as a directory (".../comPatients./THCA/.rda")
  file.path(wd, paste0("cnvsnp.meth.rnaseq.T.comPatients.", can, ".rda"))

STATS_COLS <- c("model", "AIC", "BIC", "cn", "facs", "p", "q", "avgHR",
                "meanLog2HR", "maxHR", "maxLog2HR", "log2HRs", "grSize",
                "grAve", "nSig", "pctSig", "pFacs", "fullSize", "meth", "met")

## the stats schema + sanity of the rows; returns the table (or NULL)
check_stats <- function(f, met, nFull, cnLo, cnHi, minRows) {
  if (!file.exists(f)) {
    ok(FALSE, paste0("stats rda missing: ", basename(f)))
    return(invisible(NULL))
  }
  e <- new.env(); load(f, envir = e)
  st <- get("stats", envir = e)
  ok(is.data.frame(st), paste("stats rda is a data.frame:", basename(f)))
  ok(identical(colnames(st), STATS_COLS),
     paste("20-col schema (frozen 17 + fullSize + meth + met):", basename(f)))
  ok(is.numeric(st$fullSize) && all(st$fullSize == nFull),
     paste("fullSize =", nFull, "on all rows:", basename(f)))
  ok(all(st$met == met) && all(st$meth == met),
     paste("met == meth ==", met, ":", basename(f)))
  if (nrow(st) > 0) {
    cns <- suppressWarnings(as.numeric(st$cn))
    ok(all(cns >= cnLo & cns <= cnHi),
       paste("cn values in", cnLo, "..", cnHi, ":", basename(f)))
    pn <- suppressWarnings(as.numeric(st$p))
    qn <- suppressWarnings(as.numeric(st$q))
    ok(all(pn >= 0 & pn <= 1) && all(qn >= 0 & qn <= 1),
       paste("p and q in [0,1]:", basename(f)))
    nsg <- suppressWarnings(as.numeric(st$nSig))
    ok(all(nsg >= 0 & nsg <= cns - 1),
       paste("0 <= nSig <= cn-1:", basename(f)))
  }
  ok(nrow(st) >= minRows,
     paste("at least", minRows, "model row(s) (nrow =", nrow(st), "):",
           basename(f)))
  invisible(st)
}

check_cluster_csvs <- function(wd, prefix, cns) {
  got <- sort(list.files(file.path(wd, "results"),
    pattern = paste0("^", prefix, "[.][0-9]+[.]clusters\\.csv$"),
    full.names = FALSE))
  want <- sort(sprintf("%s.%d.clusters.csv", prefix, cns))
  ok(identical(got, want),
     paste(prefix, "cluster CSVs exactly for k =",
           paste(cns, collapse = ","), "(found", length(got), ")"))
}

check_km_rdias <- function(wd, prefix, cns) {
  got <- sort(list.files(wd,
    pattern = paste0("^", prefix, "[.][0-9]+[.]Rda$"), full.names = FALSE))
  want <- sort(sprintf("%s.%d.Rda", prefix, cns))
  ok(identical(got, want),
     paste(prefix, "KM rdas exactly for k =",
           paste(cns, collapse = ","), "(found", length(got), ")"))
}

## ------------------------------------------------------------------
cat("A. 24-patient full merged pipeline (step1 -> step4c)\n")
wdA <- file.path(base, "A"); inA <- file.path(base, "A", "in")
patsA <- materialize(inA, "thca_toy_24.rda")
write_config(inA)
seed_data(wdA)

s <- stage("A.step1", "A.step1.done",
  function() file.exists(file.path(wdA, "meta.T.comPatients.THCA.rda")) &&
             file.exists(comb(wdA)),
  function() r_step1(inA, wdA))
ok(s == 1L, "A: step1 exit 0 + meta/combined rdas")
me <- new.env()
load(file.path(wdA, "meta.T.comPatients.THCA.rda"), envir = me)
ok(identical(me$dataTypes, c("cnvsnp", "meth", "rnaseq")),
   "A: meta dataTypes in dir() (alphabetical) order")
ok(all(c("kmin", "kmax", "pmodel", "ppairwise", "coxfor", "kmfor", "snf",
         "lra", "cores", "snf.K", "snf.alpha", "snf.T")
       %in% colnames(me$cfgTable)),
   "A: cfgTable carries the full config contract")

s <- stage("A.step2", "A.step2.done", function() n_rnk(wdA) == 72,
           function() r_step2(wdA))
ok(s == 1L, "A: step2 exit 0 + 72 ranked lists")

s <- stage("A.step3", "A.step3.done", function() n_bpg(wdA) == 72,
           function() r_step3(wdA))
ok(s == 1L, "A: step3 (snakemake) exit 0 + 72 bpgs")
bpgsA <- sort(list.files(file.path(wdA, "bpgs"), pattern = "\\.bpg$"))
methOf <- c(rnaseq = "limmaTMMVoom", meth = "scaleLimma", cnvsnp = "scaleLimma")
wantA <- sort(unlist(lapply(names(methOf), function(t)
  sprintf("THCA.%s.%s.%s.prior01.bpg", t, methOf[[t]], patsA))))
ok(identical(bpgsA, wantA),
   "A: bpg names are exact <can>.<type>.<method>.<patient>.prior01.bpg")

cnsA <- 2:9
s <- stage("A.step4a", "A.step4a.done", function()
  all(file.exists(file.path(wdA, sprintf("vilon.clusters.%d.Rda", cnsA)))) &&
  all(file.exists(file.path(wdA, "results",
      sprintf("integrated_stratification_ViLoN.%d.clusters.csv", cnsA)))) &&
  file.exists(file.path(wdA, "THCA_cnvsnp.meth.rnaseq-int.ViLoN.Rda")),
  function() r_step4("A.step4a", "step4_ViLoN.R", wdA))
ok(s == 1L, "A: step4a (ViLoN) exit 0 + all artifacts")

s <- stage("A.step4b", "A.step4b.done", function()
  all(file.exists(file.path(wdA, sprintf("snf.clusters.%d.Rda", cnsA)))) &&
  all(file.exists(file.path(wdA, "results",
      sprintf("integrated_stratification_SNF.%d.clusters.csv", cnsA)))) &&
  file.exists(file.path(wdA, "THCA_cnvsnp.meth.rnaseq-int.SNF.Rda")),
  function() r_step4("A.step4b", "step4_SNF.R", wdA))
ok(s == 1L, "A: step4b (SNF) exit 0 + all artifacts")

s <- stage("A.step4c", "A.step4c.done", function()
  all(file.exists(file.path(wdA, sprintf("lra.clusters.%d.Rda", cnsA)))) &&
  all(file.exists(file.path(wdA, "results",
      sprintf("integrated_stratification_LRA.%d.clusters.csv", cnsA)))) &&
  file.exists(file.path(wdA, "THCA_cnvsnp.meth.rnaseq-int.LRAcluster.Rda")),
  function() r_step4("A.step4c", file.path("LRAcluster", "step4_LRAcluster.R"), wdA))
ok(s == 1L, "A: step4c (LRAcluster) exit 0 + all artifacts")

## artifact details
check_cluster_csvs(wdA, "integrated_stratification_ViLoN", cnsA)
check_cluster_csvs(wdA, "integrated_stratification_SNF", cnsA)
check_cluster_csvs(wdA, "integrated_stratification_LRA", cnsA)
check_km_rdias(wdA, "vilon.clusters", cnsA)
check_km_rdias(wdA, "snf.clusters", cnsA)
check_km_rdias(wdA, "lra.clusters", cnsA)

cv <- read.csv(file.path(wdA, "results",
                         "integrated_stratification_ViLoN.2.clusters.csv"))
ok(nrow(cv) == 24 && setequal(rownames(cv), patsA),
   "A: ViLoN k=2 CSV: 24 patient rows (default row.names)")
ok(all(cv$cluster %in% 1:2), "A: ViLoN k=2 hard labels in 1..2")
ok(all(cv[, 1:2] >= 0 & cv[, 1:2] <= 1), "A: ViLoN k=2 soft Z in [0,1]")
sv <- read.csv(file.path(wdA, "results",
                         "integrated_stratification_SNF.2.clusters.csv"))
ok(nrow(sv) == 24 && setequal(sv$sample, patsA) && all(sv$int %in% 1:2),
   "A: SNF k=2 CSV: sample,int for the 24 patients")
lv <- read.csv(file.path(wdA, "results",
                         "integrated_stratification_LRA.2.clusters.csv"))
ok(nrow(lv) == 24 && setequal(lv$sample, patsA) && all(lv$int %in% 1:2),
   "A: LRA k=2 CSV: sample,int for the 24 patients")

e <- new.env(); load(file.path(wdA, "vilon.clusters.2.Rda"), envir = e)
ok(is.data.frame(e$dat) && nrow(e$dat) == 24 &&
   all(c("sample", "time", "censor", "status", "sex", "int", "intF")
       %in% colnames(e$dat)),
   "A: vilon.clusters.2.Rda dat frame (24 rows, int/intF present)")
ok(sum(e$dat$censor) == 16, "A: ViLoN KM frame carries the 16 events")
e <- new.env(); load(file.path(wdA, "snf.clusters.2.Rda"), envir = e)
ok(all(c("age", "stage") %in% colnames(e$dat)),
   "A: SNF KM frame carries age/stage")
e <- new.env(); load(file.path(wdA, "lra.clusters.2.Rda"), envir = e)
ok(all(c("age", "stage") %in% colnames(e$dat)),
   "A: LRA KM frame carries age/stage")

## stats tables: frozen 17-col schema + fullSize + meth + met
check_stats(file.path(wdA, "THCA_cnvsnp.meth.rnaseq-int.ViLoN.Rda"),
            "ViLoN", 24, 2, 9, 1)
check_stats(file.path(wdA, "THCA_cnvsnp.meth.rnaseq-int.SNF.Rda"),
            "SNF", 24, 2, 9, 1)
check_stats(file.path(wdA, "THCA_cnvsnp.meth.rnaseq-int.LRAcluster.Rda"),
            "LRAcluster", 24, 2, 9, 0)

## ------------------------------------------------------------------
cat("B. 8-patient zero-event acceptance (O10)\n")
wdB <- file.path(base, "B"); inB <- file.path(base, "B", "in")
patsB <- materialize(inB, "thca_toy_8x500.rda")
write_config(inB)
seed_data(wdB)

s <- stage("B.step1", "B.step1.done",
  function() file.exists(file.path(wdB, "meta.T.comPatients.THCA.rda")) &&
             file.exists(comb(wdB)),
  function() r_step1(inB, wdB))
ok(s == 1L, "B: step1 exit 0")
s <- stage("B.step2", "B.step2.done", function() n_rnk(wdB) == 24,
           function() r_step2(wdB))
ok(s == 1L, "B: step2 exit 0 + 24 ranked lists")
s <- stage("B.step3", "B.step3.done", function() n_bpg(wdB) == 24,
           function() r_step3(wdB))
ok(s == 1L, "B: step3 exit 0 + 24 bpgs")

cnsB <- 2:7 ## n=8: clamped to min(kmax, n-1)
s <- stage("B.step4a", "B.step4a.done", function()
  all(file.exists(file.path(wdB, sprintf("vilon.clusters.%d.Rda", cnsB)))) &&
  all(file.exists(file.path(wdB, "results",
      sprintf("integrated_stratification_ViLoN.%d.clusters.csv", cnsB)))) &&
  file.exists(file.path(wdB, "THCA_cnvsnp.meth.rnaseq-int.ViLoN.Rda")),
  function() r_step4("B.step4a", "step4_ViLoN.R", wdB))
ok(s == 1L, "B: step4a (ViLoN) exit 0 with n=8 (no k>n-1 run)")
s <- stage("B.step4b", "B.step4b.done", function()
  all(file.exists(file.path(wdB, sprintf("snf.clusters.%d.Rda", cnsB)))) &&
  all(file.exists(file.path(wdB, "results",
      sprintf("integrated_stratification_SNF.%d.clusters.csv", cnsB)))) &&
  file.exists(file.path(wdB, "THCA_cnvsnp.meth.rnaseq-int.SNF.Rda")),
  function() r_step4("B.step4b", "step4_SNF.R", wdB))
ok(s == 1L, "B: step4b (SNF) exit 0 with n=8")
s <- stage("B.step4c", "B.step4c.done", function()
  all(file.exists(file.path(wdB, sprintf("lra.clusters.%d.Rda", cnsB)))) &&
  all(file.exists(file.path(wdB, "results",
      sprintf("integrated_stratification_LRA.%d.clusters.csv", cnsB)))) &&
  file.exists(file.path(wdB, "THCA_cnvsnp.meth.rnaseq-int.LRAcluster.Rda")),
  function() r_step4("B.step4c", file.path("LRAcluster", "step4_LRAcluster.R"), wdB))
ok(s == 1L, "B: step4c (LRAcluster) exit 0 with n=8")

check_cluster_csvs(wdB, "integrated_stratification_ViLoN", cnsB)
check_cluster_csvs(wdB, "integrated_stratification_SNF", cnsB)
check_cluster_csvs(wdB, "integrated_stratification_LRA", cnsB)
check_km_rdias(wdB, "vilon.clusters", cnsB)
check_km_rdias(wdB, "snf.clusters", cnsB)
check_km_rdias(wdB, "lra.clusters", cnsB)

## zero events -> every cox fit is skipped -> 0-row (full-schema) stats
for (met in c("ViLoN", "SNF", "LRAcluster")) {
  stB <- check_stats(file.path(wdB, paste0("THCA_cnvsnp.meth.rnaseq-int.",
                                           met, ".Rda")),
                     met, 8, 2, 7, 0)
  if (!is.null(stB))
    ok(nrow(stB) == 0, paste0("B: ", met, " stats is a 0-row table"))
}

## ------------------------------------------------------------------
cat("C. 24-patient without clinical data (CSVs only)\n")
wdC <- file.path(base, "C")
if (!dir.exists(wdC))
  system(paste0("cp -r ", shQuote(wdA), " ", shQuote(wdC)))

## strip clinicalData from the combined rda and flag the meta
combC <- comb(wdC)
de <- new.env(); load(combC, envir = de)
if (exists("clinicalData", envir = de)) rm(clinicalData, envir = de)
save(list = ls(de), file = combC, envir = de)
meC <- file.path(wdC, "meta.T.comPatients.THCA.rda")
## save() NSE: it takes each ... expression's NAME (a non-symbol like
## "me$nData" is looked up literally and fails) — use list=ls(env),
## like the combined-rda save above
me <- new.env(); load(meC, envir = me)
me$cfgTable$clinical <- FALSE
save(list = ls(me), file = meC, envir = me)

## wipe A's run artifacts: C's expected outputs are exactly what C's own
## three step4 runs write (cluster CSVs; no stats, no KM rdas)
for (f in list.files(wdC, pattern = "-int\\.[A-Za-z]+\\.Rda$|^vilon\\.clusters|^snf\\.clusters|^lra\\.clusters"))
  unlink(file.path(wdC, f))
unlink(file.path(wdC, "results"), recursive = TRUE)
for (d in c("C.step4a", "C.step4b", "C.step4c"))
  unlink(file.path(done, paste0(d, ".done"))) ## stale under the wiped state

s <- stage("C.step4a", "C.step4a.done", function()
  all(file.exists(file.path(wdC, "results",
      sprintf("integrated_stratification_ViLoN.%d.clusters.csv", cnsA)))),
  function() r_step4("C.step4a", "step4_ViLoN.R", wdC))
ok(s == 1L, "C: step4a (ViLoN) exit 0 without clinical")
s <- stage("C.step4b", "C.step4b.done", function()
  all(file.exists(file.path(wdC, "results",
      sprintf("integrated_stratification_SNF.%d.clusters.csv", cnsA)))),
  function() r_step4("C.step4b", "step4_SNF.R", wdC))
ok(s == 1L, "C: step4b (SNF) exit 0 without clinical")
s <- stage("C.step4c", "C.step4c.done", function()
  all(file.exists(file.path(wdC, "results",
      sprintf("integrated_stratification_LRA.%d.clusters.csv", cnsA)))),
  function() r_step4("C.step4c", file.path("LRAcluster", "step4_LRAcluster.R"), wdC))
ok(s == 1L, "C: step4c (LRAcluster) exit 0 without clinical")

check_cluster_csvs(wdC, "integrated_stratification_ViLoN", cnsA)
check_cluster_csvs(wdC, "integrated_stratification_SNF", cnsA)
check_cluster_csvs(wdC, "integrated_stratification_LRA", cnsA)
ok(length(list.files(wdC, pattern = "-int\\.[A-Za-z]+\\.Rda$")) == 0,
   "C: no stats rdas written")
ok(length(list.files(wdC,
       pattern = "^(vilon|snf|lra)\\.clusters[.][0-9]+[.]Rda$")) == 0,
   "C: no KM rdas written")

## ------------------------------------------------------------------
cat(if (fails) sprintf("\n%d FAILURE(S)\n", fails) else "\nALL PASS\n")
quit(status = if (fails) 1L else 0L)
