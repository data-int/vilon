# ---------------------------------------------------------------------------
# Auto-sourced by testthat for every test file in this directory.
# ---------------------------------------------------------------------------
## tests/lib/pipeline.R defines vilon_repo_root(), so it must be sourced
## BEFORE first use.  The old order (REPO <- vilon_repo_root() first) made
## the suite unrunnable in any fresh R process; locate pipeline.R with a
## minimal walk-up (same marker file as vilon_repo_root itself) to break
## the circular dependency.
.d <- getwd()
repeat {
  if (file.exists(file.path(.d, "tests", "lib", "pipeline.R"))) break
  .p <- dirname(.d)
  if (identical(.p, .d)) stop("cannot locate ViLoN repo root; set VILON_REPO_ROOT")
  .d <- .p
}
source(file.path(.d, "tests", "lib", "pipeline.R"))
REPO <- vilon_repo_root()

CASE_A <- "A-3type"  # 3-type toy: the full default pipeline (manuscript setup)
CASE_B <- "B-2type"  # 2-type toy (rnaseq+cnvsnp): pre-merge limitation, supported post-merge (test-08)

FIX3 <- "thca_toy_8x500.rda"
FIX2 <- "thca_toy_8x500.rnaseq.cnvsnp.rda"

# --- memoized case + step runners -------------------------------------------
# (steps re-run only when vilon_case_hash() changes, i.e. when any pipeline
#  input -- scripts, fixtures, annotation extracts, pin spec -- changes)

vilon_ensure_case <- function(case_id, fixture, input_name,
                              annotation = "extract", root = REPO,
                              force = FALSE) {
  man <- file.path(root, "tests", "run", paste0(case_id, ".manifest"))
  ## the meta rda is synthesized at seed time from the repo's config.txt +
  ## vilon_common.R defaults (vilon_make_meta): include their content in
  ## the manifest, or a config-contract change (a new key) would leave the
  ## stale meta in a cached case and the steps would crash on the missing
  ## key (vilon_case_hash covers them for step re-runs, not for the
  ## one-time seed)
  want <- paste(sort(c(case_id, fixture, input_name, annotation,
                       root, R.version.string,
                       hash_of(c(file.path(root, "config.txt"),
                                 file.path(root, "vilon_common.R")),
                               extra = "config-contract"))))
  cd <- file.path(root, "tests", "run", case_id)
  ## marker of a fully seeded flat-layout case: the synthesized step1 meta.
  ## Compare ALL manifest lines: want is a vector, so the old
  ## readLines(man, n = 1) never matched and re-seeded (wiped) the case
  ## dir on every call -- fine while only steps were memoized, but it
  ## destroyed scratch dirs a test created inside the case dir
  if (!force && file.exists(man) &&
      file.exists(file.path(cd, "meta.T.comPatients.THCA.rda")) &&
      identical(trimws(readLines(man)), want)) return(cd)
  vilon_case(case_id, fixture, input_name, annotation, root)
  writeLines(want, man)
  cd
}

RUNNERS <- list(
  step2      = vilon_run_step2,
  step3      = vilon_run_step3,
  step4vilon = vilon_run_step4_vilon,
  step4snf   = vilon_run_step4_snf,
  step4lra   = vilon_run_step4_lra,
  step5      = vilon_run_step5
)
STEP_CHAIN <- c("step2", "step3", "step4vilon", "step4snf", "step4lra", "step5")

# Run (or reuse) case A up to and including the step `up_to`; return the case dir.
ensure_a <- function(up_to = "step2", force = FALSE) {
  upto <- match(up_to, STEP_CHAIN)
  if (is.na(upto)) stop("unknown step: ", up_to)
  cd <- vilon_ensure_case(CASE_A, FIX3, "rnaseq.meth.cnvsnp", "extract")
  h  <- vilon_case_hash(CASE_A, FIX3)
  for (s in STEP_CHAIN[seq_len(upto)]) {
    runner <- RUNNERS[[s]]
    vilon_ensure_step(cd, s, h, function(cd) runner(cd, REPO), force)
  }
  cd
}

ensure_case_b <- function(force = FALSE) {
  vilon_ensure_case(CASE_B, FIX2, "rnaseq.cnvsnp", "extract")
}

# --- golden helpers -----------------------------------------------------------
gdir <- function(sub, case_id = CASE_A)
  file.path(REPO, "tests", "golden", case_id, sub)

expect_text_file_equal <- function(f, gf, label = NULL) {
  if (!file.exists(gf))
    stop("missing golden file: ", gf,
         "  (run  Rscript tests/capture_golden.R )")
  if (!file.exists(f))
    stop("missing produced file: ", f)
  a <- readLines(f, warn = FALSE)
  b <- readLines(gf, warn = FALSE)
  expect_identical(a, b, label = label %||% paste0("content of ", basename(f)))
}

# structural invariants used as fallback when a pinned stochastic step
# proves unstable across repeated runs (see tests/golden/.../STABLE)
check_stats_invariants <- function(stats, fullSize, met) {
  expect_true(is.data.frame(stats) || is.list(stats))
  if (is.data.frame(stats) && nrow(stats) > 0) {
    expect_true(all(c("model", "cn", "p", "q", "fullSize", "meth") %in%
                    colnames(stats)), label = "stats columns")
    expect_true(all(stats$cn %in% 2:9))
    expect_true(all(stats$meth == met))
    expect_true(all(stats$fullSize == fullSize))
    expect_true(all(stats$model == "int"))
  }
}
