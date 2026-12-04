# ---------------------------------------------------------------------------
# One-shot: run the [PIN]ned pipeline on the 3-type toy fixture and (re)write
# tests/golden/A-3type/; additionally document the 2-type failure mode under
# tests/golden/B-2type/.
#
#   Usage:  Rscript tests/capture_golden.R
#
# Stability protocol for the stochastic steps (step4 ViLoN / SNF / LRA):
#   the whole pipeline is run TWICE into two independent case dirs
#   (A-3type and A-3type-b) and compared.  If a step's outputs agree, its
#   golden is stable and the tests expect exact equality; if they differ,
#   STABLE=false is written and the tests fall back to structural invariants.
#
# NOTE: golden files are machine/R-version bound (single-threaded BLAS,
# pinned seeds).  After an R or key-package upgrade, re-capture.
# ---------------------------------------------------------------------------
local({
  args <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", args)
  script_dir <- dirname(normalizePath(sub("^--file=", "", args[[f[1]]])))
  REPO <- dirname(script_dir)
  Sys.setenv(VILON_REPO_ROOT = REPO)
})
source(file.path(REPO, "tests", "lib", "pipeline.R"))

FIX3 <- "thca_toy_8x500.rda"
FIX2 <- "thca_toy_8x500.rnaseq.cnvsnp.rda"

for (f in c(FIX3, FIX2, "go_extract.tsv", "kegg_extract.tsv", "kegg_extract.ids",
            "manifest.txt"))
  if (!file.exists(file.path(REPO, "tests", "fixtures", f)))
    stop("missing fixture: ", f, " -- run  Rscript tests/make_fixture.R  first")

# --- run the whole pipeline once (into the given case dir) ------------------
runA <- function(case_id) {
  t0 <- Sys.time()
  cd <- vilon_case(case_id, FIX3, "rnaseq.meth.cnvsnp", "extract", REPO)
  vilon_run_step2(cd, REPO)
  vilon_run_step3(cd, REPO)
  vilon_run_step4_vilon(cd, REPO)
  vilon_run_step4_snf(cd, REPO)
  vilon_run_step4_lra(cd, REPO)
  vilon_run_step5(cd, REPO)
  cat(sprintf("  case %s done in %.0fs\n", case_id,
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  cd
}

cat("== capture: run 1 (A-3type) ==\n")
  cd1 <- runA("A-3type")
cat("== capture: run 2 (A-3type-b, stability check) ==\n")
  cd2 <- runA("A-3type-b")

# --- stability comparison ----------------------------------------------------
same_text <- function(a, b) {
  file.exists(a) && file.exists(b) &&
    identical(readLines(a, warn = FALSE), readLines(b, warn = FALSE))
}
same_stats <- function(a, b) {
  if (!file.exists(a) || !file.exists(b)) return(FALSE)
  e1 <- new.env(); load(a, envir = e1)
  e2 <- new.env(); load(b, envir = e2)
  identical(e1[["stats"]], e2[["stats"]])
}
stable_of <- function(step_out, rda) {
  same_text(file.path(cd1, step_out), file.path(cd2, step_out)) &&
    same_stats(file.path(cd1, rda),  file.path(cd2, rda))
}
stab_v   <- stable_of("step4vilon.out", "THCA_rnaseq.meth-int.ViLoN.Rda")
stab_s   <- stable_of("step4snf.out",   "THCA_rnaseq.meth-int.SNF.Rda")
stab_l   <- stable_of("step4lra.out",   "THCA_rnaseq.meth-int.LRAcluster.Rda")
cat(sprintf("stability (run1 == run2): ViLoN=%s  SNF=%s  LRAcluster=%s\n",
            stab_v, stab_s, stab_l))

# --- copy goldens (from run 1) ----------------------------------------------
gd <- file.path(REPO, "tests", "golden")
unlink(gd, recursive = TRUE)
dir.create(gd, recursive = TRUE)

cp <- function(from, todir, to = NULL) {
  dir.create(todir, recursive = TRUE, showWarnings = FALSE)
  if (is.null(to)) to <- basename(from)
  file.copy(from, file.path(todir, to), overwrite = TRUE)
}
gA <- file.path(gd, "A-3type")

# step2: all .P.rnk files
r2 <- list.files(file.path(cd1, "tmp/THCA/intermediate_files/normalized"),
                 pattern = "\\.P\\.rnk$", full.names = TRUE)
for (f in r2) cp(f, file.path(gA, "step2"))

# step3: all .bpg files
r3 <- list.files(file.path(cd1, "tmp/THCA/intermediate_files/bpgs"),
                 pattern = "\\.bpg$", full.names = TRUE)
for (f in r3) cp(f, file.path(gA, "step3"))

# step4 (pinned): stdout + stats rda + STABLE flag
cp(file.path(cd1, "step4vilon.out"), file.path(gA, "step4vilon"), "stdout.txt")
cp(file.path(cd1, "THCA_rnaseq.meth-int.ViLoN.Rda"), file.path(gA, "step4vilon"))
writeLines(ifelse(stab_v, "true", "false"), file.path(gA, "step4vilon", "STABLE"))
cp(file.path(cd1, "step4snf.out"), file.path(gA, "step4snf"), "stdout.txt")
cp(file.path(cd1, "THCA_rnaseq.meth-int.SNF.Rda"), file.path(gA, "step4snf"))
writeLines(ifelse(stab_s, "true", "false"), file.path(gA, "step4snf", "STABLE"))
cp(file.path(cd1, "step4lra.out"), file.path(gA, "step4lra"), "stdout.txt")
cp(file.path(cd1, "THCA_rnaseq.meth-int.LRAcluster.Rda"), file.path(gA, "step4lra"))
writeLines(ifelse(stab_l, "true", "false"), file.path(gA, "step4lra", "STABLE"))

# step5: summary table
cp(file.path(cd1, "THCA.all.tab"), file.path(gA, "step5"))

# --- case B: document the 2-type failure mode --------------------------------
cat("== capture: case B (B-2type) expected-failure documentation ==\n")
cdB <- vilon_case("B-2type", FIX2, "rnaseq.cnvsnp", "extract", REPO)
st2 <- run_cmd(cdB,
               paste0("Rscript ", shq(file.path(REPO, "step2_normData.ViLoN.R")),
                      " > b2.out"),
               file.path(cdB, "b2.err"))
if (st2 == 0) stop("case B: step2 unexpectedly SUCCEEDED -- limitation gone?")
st4 <- run_cmd(cdB,
               paste0("Rscript ", shq(file.path(REPO, "step4_ViLoN.R")),
                      " > b4.out"),
               file.path(cdB, "b4.err"))
if (st4 == 0) stop("case B: step4_ViLoN unexpectedly SUCCEEDED -- limitation gone?")
gB <- file.path(gd, "B-2type")
cp(file.path(cdB, "b2.err"), gB, "step2.err.golden")
cp(file.path(cdB, "b4.err"), gB, "step4.err.golden")

# --- summary ------------------------------------------------------------------
cat("\n== golden captured into tests/golden/ ==\n")
for (f in list.files(gd, recursive = TRUE, full.names = TRUE)) {
  if (dir.exists(f)) next
  cat(sprintf("  %s  (%s)\n", sub(paste0(gd, "/"), "", f),
              format(file.info(f)$size, big.mark = ",")))
}
cat("\ndone. Run the suite with:  Rscript tests/run_tests.R\n")
