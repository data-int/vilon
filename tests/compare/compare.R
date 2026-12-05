# ---------------------------------------------------------------------------
# ViLoN compare harness -- entry point
#
#   Usage:
#     Rscript tests/compare/compare.R [options]
#
#     --cases all|3type,2type,noclin
#     --versions all|main,online[,merged]
#     --steps all|step1,step2,step3,step4a,step4b,step4c,step5
#     --force            ignore step memoization
#     --quiet            less console output
#
# Runs every (case, version, step) combination, checks each outcome against
# the case's expectations, collects normalized artifacts, compares versions
# pairwise, and writes:
#   tests/compare/run/report.md     -- human-readable summary
#   tests/compare/run/report.rda    -- full structured results
#
# Exit code: 0 when all outcomes match expectations and all deterministic
# (step2/step3) comparisons are equal; 1 otherwise.  Stochastic step
# differences are reported, never failing -- except where flagged.
# ---------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
opts <- list(cases = "all", versions = "all", steps = "all",
             force = FALSE, quiet = FALSE)
while (length(args) > 0) {
  a <- args[1]; args <- args[-1]
  switch(a,
    "--cases"    = { opts$cases    <- args[1]; args <- args[-1] },
    "--versions" = { opts$versions <- args[1]; args <- args[-1] },
    "--steps"    = { opts$steps    <- args[1]; args <- args[-1] },
    "--force"    = opts$force <- TRUE,
    "--quiet"    = opts$quiet <- TRUE,
    stop("unknown option: ", a))
}

here <- dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, "lib", "compare-lib.R"))

all_cases    <- names(cmp_cases())
all_versions <- names(cmp_versions())
sel <- function(which, all) {
  if (which == "all") all else intersect(strsplit(which, ",")[[1]], all)
}
sel_cases    <- sel(opts$cases, all_cases)
sel_versions <- sel(opts$versions, all_versions)
sel_steps    <- sel(opts$steps, CMP_STEPS)
cases    <- cmp_cases()[sel_cases]
versions <- cmp_versions()[sel_versions]
run_dir  <- file.path(cmp_root(), "run")
dir.create(run_dir, showWarnings = FALSE)

cat("== ViLoN compare harness ==\n")
cat("R:", R.version.string, "| seed:", CMP_SEED, "\n")
cat("cases:", paste(names(cases), collapse = ", "), "\n")
cat("versions:", paste(names(versions), collapse = ", "), "\n")
cat("steps:", paste(sel_steps, collapse = ", "), "\n\n")

## ---------------------------------------------------------------------------
## Run
## ---------------------------------------------------------------------------
status <- list()    # status[[case]][[version]][step] = "ok"/"fail"/"skip"
errors <- list()    # errors[[case]][[version]][step] = error message (fails)
n_pat  <- list()    # status[[case]]$n_pat (from the fixture)
for (case_id in names(cases)) {
  case_spec <- cases[[case_id]]
  for (vn in names(versions)) {
    ver <- versions[[vn]]
    cd <- file.path(run_dir, case_id, vn)
    t0 <- Sys.time()
    if (!opts$quiet)
      cat(sprintf("[%s / %s] materialize + run ...\n", case_id, vn))
    cmp_ensure_case_dir(case_id, case_spec, ver, cd, force = opts$force)
    status[[case_id]][[vn]] <- character()
    for (step_id in sel_steps) {
      res <- cmp_ensure_step(case_id, case_spec, ver, cd, step_id,
                             force = opts$force)
      status[[case_id]][[vn]][[step_id]] <- res$status
      if (!opts$quiet)
        cat(sprintf("    %-6s %s%s\n", step_id, res$status,
                    if (res$reused) " (reused)" else ""))
      if (length(res$error) > 0 && nzchar(res$error)) {
        if (!opts$quiet) cat("         ERR:", res$error, "\n")
        errors[[case_id]][[vn]][[step_id]] <- res$error
      }
    }
    e <- new.env(); load(file.path(cmp_repo_root(), "tests", "fixtures",
                                   case_spec$fixture), envir = e)
    mats <- Filter(is.matrix, as.list(e))
    n_pat[[case_id]] <- ncol(mats[[1]])
    if (!opts$quiet)
      cat(sprintf("    done in %.0fs\n\n",
                  as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
}

## ---------------------------------------------------------------------------
## Expectation verdicts
## ---------------------------------------------------------------------------
verdicts <- list()
n_unexpected <- 0
for (case_id in names(cases)) {
  case_spec <- cases[[case_id]]
  for (vn in names(versions)) {
    exp <- case_spec$expect[[vn]]
    if (is.null(exp)) next
    for (step_id in sel_steps) {
      actual <- status[[case_id]][[vn]][[step_id]]
      want <- exp[[step_id]]
      ok <- identical(actual, want)
      verdicts[[case_id]][[vn]][[step_id]] <-
        if (ok) "as-expected" else paste0("UNEXPECTED (got ", actual,
                                          ", wanted ", want, ")")
      n_unexpected <- n_unexpected + (!ok)
    }
  }
}

## ---------------------------------------------------------------------------
## Collect + compare
## ---------------------------------------------------------------------------
cmp_res <- list()
n_det_mismatch <- 0

collect_for <- function(case_id, case_spec, vn, cd) {
  ver <- versions[[vn]]
  list(
    step1 = cmp_collect_step1(cd, ver),
    step2 = cmp_collect_rnk_bpg(cd, ver, "rnk"),
    step3 = cmp_collect_rnk_bpg(cd, ver, "bpg"),
    step4a = list(stats = cmp_collect_stats(cd, "ViLoN", case_spec),
                  clusters = cmp_collect_clusters(cd, "ViLoN"),
                  km = cmp_collect_km(cd, "ViLoN")),
    step4b = list(stats = cmp_collect_stats(cd, "SNF", case_spec),
                  clusters = cmp_collect_clusters(cd, "SNF"),
                  km = cmp_collect_km(cd, "SNF")),
    step4c = list(stats = cmp_collect_stats(cd, "LRAcluster", case_spec),
                  clusters = cmp_collect_clusters(cd, "LRAcluster"),
                  km = cmp_collect_km(cd, "LRAcluster")),
    step5 = list(table = cmp_collect_table(cd, ver),
                 figures = cmp_collect_figures(cd, ver))
  )
}

pair_summary <- function(case_id, va, vb, step_id) {
  ca <- file.path(run_dir, case_id, va)
  cb <- file.path(run_dir, case_id, vb)
  A <- collect_for(case_id, cases[[case_id]], va, ca)
  B <- collect_for(case_id, cases[[case_id]], vb, cb)
  detail <- list()

  if (step_id == "step1") {
    xa <- A[[step_id]]; xb <- B[[step_id]]
    if (is.null(xa) || is.null(xb)) {
      detail$summary <- "no step1 artifacts on one/both sides (step1 is merged-only)"
      detail$ok <- is.null(xa) && is.null(xb)
    } else {
      problems <- character()
      if (!identical(xa$can, xb$can))
        problems <- c(problems, paste0("can: ", xa$can, " vs ", xb$can))
      if (!setequal(xa$types, xb$types))
        problems <- c(problems, "data types differ")
      common <- intersect(names(xa$mats), names(xb$mats))
      for (ty in common) {
        r <- cmp_bpg_equal(xa$mats[[ty]], xb$mats[[ty]])
        if (!r$ok) problems <- c(problems, paste0(ty, ": ", r$detail))
      }
      detail$summary <- if (length(problems)) paste(problems, collapse = "; ")
                        else "step1 combined rda + meta agree"
      detail$ok <- length(problems) == 0 &&
                   setequal(names(xa$mats), names(xb$mats))
    }
  } else if (step_id == "step2" || step_id == "step3") {
    xa <- A[[step_id]]; xb <- B[[step_id]]
    common <- intersect(names(xa), names(xb))
    only_a <- setdiff(names(xa), names(xb))
    only_b <- setdiff(names(xb), names(xa))
    eq <- 0; neq <- 0; details <- character()
    for (k in common) {
      r <- if (step_id == "step2") cmp_rnk_lists_equal(xa[[k]], xb[[k]])
           else cmp_bpg_equal(xa[[k]], xb[[k]])
      if (r$ok) eq <- eq + 1
      else { neq <- neq + 1; details <- c(details, paste0(k, ": ", r$detail)) }
    }
    detail$key_eq <- eq; detail$key_neq <- neq
    detail$only_a <- only_a; detail$only_b <- only_b
    detail$neq_details <- details
    detail$ok <- neq == 0 && length(only_a) == 0 && length(only_b) == 0
    detail$summary <- sprintf("%d/%d common artifacts equal%s%s", eq,
      length(common),
      if (length(only_a)) paste0("; only-", va, ":",
                                 paste(head(only_a, 3), collapse = ",")) else "",
      if (length(only_b)) paste0("; only-", vb, ": ",
                                 paste(head(only_b, 3), collapse = ",")) else "")
  } else if (step_id %in% c("step4a", "step4b", "step4c")) {
    sa <- A[[step_id]]$stats; sb <- B[[step_id]]$stats
    if (!is.null(sa) && !is.null(sb)) {
      r <- cmp_stats_tables(sa, sb, n_pat[[case_id]])
      detail$stats <- r$detail
      detail$ok <- r$ok
    } else {
      detail$stats <- "no stats table on one/both sides (see step outcomes above)"
      detail$ok <- is.null(sa) && is.null(sb)
    }
    kla <- names(A[[step_id]]$clusters); klb <- names(B[[step_id]]$clusters)
    common_k <- intersect(kla, klb)
    detail$clusters <- if (length(common_k) == 0) "none on both sides"
      else {
        cl_eq <- 0; cl_neq <- 0
        for (k in common_k) {
          r <- cmp_frames_equal(
            A[[step_id]]$clusters[[k]][order(A[[step_id]]$clusters[[k]]$sample), ],
            B[[step_id]]$clusters[[k]][order(B[[step_id]]$clusters[[k]]$sample), ],
            CMP_TOL)
          if (r$ok) cl_eq <- cl_eq + 1 else cl_neq <- cl_neq + 1
        }
        sprintf("%d common K equal, %d differ (patient keys are version-specific; informative only)",
                cl_eq, cl_neq)
      }
  } else if (step_id == "step5") {
    ta <- A$step5$table; tb <- B$step5$table
    if (!is.null(ta) && !is.null(tb)) {
      ka <- paste(ta$met, ta$model, ta$cn, sep = ".")
      kb <- paste(tb$met, tb$model, tb$cn, sep = ".")
      common <- intersect(ka, kb)
      detail$summary <- sprintf(
        "table rows: %s=%d %s=%d; common keys: %d; only-%s: %d; only-%s: %d%s",
        va, nrow(ta), vb, nrow(tb), length(common),
        va, length(setdiff(ka, kb)), vb, length(setdiff(kb, ka)),
        if (!identical(sort(colnames(ta)), sort(colnames(tb))))
          "  (column sets differ)" else "")
      detail$ok <- length(common) > 0 &&
        identical(sort(colnames(ta)), sort(colnames(tb))) &&
        length(setdiff(ka, kb)) == 0 && length(setdiff(kb, ka)) == 0
    } else {
      detail$summary <- "no summary table on one/both sides"
      detail$ok <- is.null(ta) && is.null(tb)
    }
    detail$figures_a <- A$step5$figures
    detail$figures_b <- B$step5$figures
  }
  detail$expected_diffs <- cmp_expected_diffs(case_id, cases[[case_id]],
                                              step_id, va, vb)
  detail
}

for (case_id in names(cases)) {
  for (step_id in sel_steps) {
    for (i in seq_len(length(versions) - 1)) {
      for (j in seq(i + 1, length(versions))) {
        va <- names(versions)[i]; vb <- names(versions)[j]
        # only compare when both actually produced something to compare
        r <- pair_summary(case_id, va, vb, step_id)
        r$va <- va; r$vb <- vb; r$step <- step_id
        ## deterministic (step2/3) equality is meaningful only when both
        ## sides' steps succeeded; a step that fails on one side (as
        ## expected, e.g. main/2type step2) leaves nothing to compare
        r$comparable <- identical(status[[case_id]][[va]][[step_id]], "ok") &&
                        identical(status[[case_id]][[vb]][[step_id]], "ok")
        cmp_res[[paste(case_id, step_id, va, vb, sep = "|")]] <- r
        if (step_id %in% c("step1", "step2", "step3") && r$comparable && !isTRUE(r$ok))
          n_det_mismatch <- n_det_mismatch + 1
      }
    }
  }
}

## ---------------------------------------------------------------------------
## Report
## ---------------------------------------------------------------------------
md <- c(
  "# ViLoN cross-version comparison report",
  "",
  sprintf("- generated: %s", format(Sys.time())),
  sprintf("- R %s | pin seed %d | steps: %s",
          R.version.string, CMP_SEED, paste(sel_steps, collapse = ", ")),
  "",
  "## Version snapshots",
  ""
)
for (vn in names(versions)) {
  m <- cmp_manifest_lines(versions[[vn]])
  md <- c(md, sprintf("- **%s**: %s | git `%s` | dirty lines: %s",
                      vn,
                      sub("^source=", "", m[2]),
                      sub("^git_head=", "", m[3]),
                      sub("^git_dirty_lines=", "", m[4])))
}
md <- c(md, "", "## Step outcomes (expected vs actual)", "",
        paste0("| case | version | ", paste(sel_steps, collapse = " | "), " |"),
        paste0("|---|---|", paste(rep("---", length(sel_steps)), collapse = "|"), "|"))
for (case_id in names(cases)) {
  for (vn in names(versions)) {
    if (is.null(status[[case_id]][[vn]])) next
    cells <- vapply(sel_steps, function(s) {
      st <- status[[case_id]][[vn]][[s]] %||% "-"
      v  <- verdicts[[case_id]][[vn]][[s]]
      if (is.null(v) || v == "as-expected") st else paste0(st, " !")
    }, character(1))
    md <- c(md, sprintf("| %s | %s | %s |", case_id, vn,
                        paste(cells, collapse = " | ")))
  }
}
md <- c(md, "",
        "Cells with `!` are UNEXPECTED outcomes (see verdicts below).",
        "", "## Verdicts", "")
for (case_id in names(cases)) {
  for (vn in names(versions)) {
    if (is.null(verdicts[[case_id]][[vn]])) next
    for (s in sel_steps) {
      v <- verdicts[[case_id]][[vn]][[s]]
      if (!is.null(v) && v != "as-expected")
        md <- c(md, sprintf("- **%s / %s / %s**: %s", case_id, vn, s, v))
    }
  }
}
all_verdicts_ok <- length(unlist(verdicts)) > 0 &&
  all(vapply(unlist(verdicts), function(v) identical(v, "as-expected"),
             logical(1)))
if (all_verdicts_ok) md <- c(md, "- (all outcomes as expected)")
md <- c(md, "", "## Failure messages (expected and unexpected)", "")
n_err <- 0
for (case_id in names(cases)) {
  for (vn in names(versions)) {
    if (is.null(errors[[case_id]][[vn]])) next
    for (s in sel_steps) {
      e <- errors[[case_id]][[vn]][[s]]
      if (!is.null(e)) {
        n_err <- n_err + 1
        md <- c(md, sprintf("- **%s / %s / %s**: %s", case_id, vn, s, e))
      }
    }
  }
}
if (n_err == 0) md <- c(md, "- (no failures)")
md <- c(md, "", "## Artifact comparisons", "")
for (case_id in names(cases)) {
  for (step_id in sel_steps) {
    for (i in seq_len(length(versions) - 1)) {
      for (j in seq(i + 1, length(versions))) {
        va <- names(versions)[i]; vb <- names(versions)[j]
        r <- cmp_res[[paste(case_id, step_id, va, vb, sep = "|")]]
        if (is.null(r)) next
        if (step_id %in% c("step1", "step2", "step3") && !isTRUE(r$comparable)) {
          tag <- paste0("n/a (step not ok on one/both sides: ",
                        va, "=", status[[case_id]][[va]][[step_id]], ", ",
                        vb, "=", status[[case_id]][[vb]][[step_id]], ")")
        } else if (step_id %in% c("step1", "step2", "step3")) {
          tag <- if (isTRUE(r$ok)) "EQUAL" else "**MISMATCH**"
        } else {
          tag <- if (length(r$expected_diffs)) "expected-diff" else "check"
        }
        line <- sprintf("- **%s** %s vs %s [%s]", case_id, va, vb, tag)
        d <- r$summary %||% r$stats %||% r$clusters %||% r$detail
        if (!is.null(d)) line <- paste0(line, ": ", d)
        if (length(r$neq_details))
          line <- paste0(line, "\n  - ",
                         paste(r$neq_details, collapse = "\n  - "))
        if (length(r$expected_diffs))
          line <- paste0(line, "\n  - expected to differ: ",
                         paste(r$expected_diffs, collapse = "; "))
        md <- c(md, line)
      }
    }
  }
}
md <- c(md, "", "## Summary", "",
        sprintf("- unexpected outcomes: **%d**", n_unexpected),
        sprintf("- deterministic (step1/step2/step3) mismatches: **%d**",
                n_det_mismatch),
        "",
        sprintf("**overall: %s**",
                if (n_unexpected == 0 && n_det_mismatch == 0) "PASS"
                else "FAIL"),
        "",
        "---",
        "",
        "Characterized quirks / bugs in the source versions (for the merge):",
        "",
        "**Small-n / zero-event crashes (the `tiny` case: 8 patients,**",
        "**both source versions):**",
        "1. **step4a**: final patient-clustering loop runs cn = 2:9 (main",
        "   hard-coded; online kmin:kmax) as `BM_gaussian(explore_min=max=cn)`",
        "   on the 8x8 patient matrix -> cn=9: blockmodelskmeans `vectors[,1:Q]`",
        "   subscript out of bounds.",
        "2. **step4b**: `affinityMatrix(Dist, K=20)` (K hard-coded in BOTH)",
        "   versions -> `sortedColumns[, 1:K+1]` subscript out of bounds for",
        "   n=8 (needs K+1 <= n).",
        "3. **step4c**: main: `kmeans(t(rlist$coordinate), cn)` with cn up",
        "   to 9 on 8 patients -> `number of cluster centres must lie",
        "   between 1 and nrow(x)`. online: earlier still, `sapply` over the",
        "   identically-shaped type matrices (8x500 each) returns a 3-D",
        "   array and LRAcluster() stops with `the input data must be a",
        "   list!` (latent online bug; production type dimensions differ).",
        "4. **step5**: main: step-4 rda outputs never written (crashes 1-3)",
        "   -> `load()` cannot open the connection. online: no stats rda",
        "   survives the step-4 crashes, so the (shimmed) 'no significant",
        "   model found' no-op path runs cleanly (ok). online/noclin:",
        "   clinical-free no-op (ok).",
        "",
        "**Step5 cannot complete with clinical data (both versions, any**",
        "**fixture):**",
        "5. **online**: `if (!is.na(dd))` -- `is.na()` on a data.frame returns",
        "   a *matrix*, so the test errors whenever `dd` is a data frame,",
        "   i.e. in EVERY world where models were found.  The 'no significant",
        "   model' no-op is only reachable via an accidental mixed-column",
        "   rbind error -- i.e. only where real results get discarded.  With",
        "   all stats NULL, `d` is NA and `d$id<-seq(NROW(d))` crashes on the",
        "   atomic.  Production evidence: the 2023 run left no step5 artifacts",
        "   at all (no table, no no-op marker, no figure).",
        "6. **main**: `max(dd$id)` on the empty post-filter set (no model",
        "   beats the hard-coded q<0.05) -> warning -> error under",
        "   `options(warn=2)`; `100*max(ddd$absHR)+1` hits the same trap on",
        "   the empty frame.",
        "   The harness shim (patched copy only, asserted line-for-line) makes",
        "   these paths do what the surrounding code intends, and",
        "   `CMP_TEST_NONSIGNIF=1` (set by the harness when no step-4 model",
        "   has a significant facet) keeps the result block -- table + KM",
        "   curves + plot -- EXECUTING instead of skipped.",
        "",
        "**Zero-event fixture (all 8 patients alive, vitalstatus=0):**",
        "7. cox models are degenerate (no events -> HRs undefined); the",
        "   coxphf call warns/errors and is caught by `try()`, so the stats",
        "   tables merely degrade (no significant models). A merged version",
        "   must handle the empty-models path explicitly.",
        "",
        "**Other characterized bugs:**",
        "8. **online patient-ID parsing** (`last 3 dot-tokens`) only works for",
        "   3-token dot-separated sample names; the merge should strip the",
        "   known `1t_nt.` prefix instead.",
        "9. **online step4b `fullSize`** assumes a rnaseqT object exists.",
        "10. **main step2 positional indexing** of the loaded rda objects",
        "    (breaks for any save order / type set).",
        "11. **step2 tie-break**: online sorts ranked lists by (P, logFC),",
        "    main by P only -- content identical, order may differ on ties.",
        "12. **coxphf version trap**: the step scripts set barcode rownames",
        "    on the survival frame; coxphf 1.13.4 (2026 release) indexes",
        "    `linear.predictors` with `as.numeric(rownames(data))` -> 'NAs",
        "    are not allowed in subscripted assignments' -> EVERY cox fit",
        "    becomes a try-error in both versions.  The harness pins coxphf",
        "    1.13.1 (current at the 2023 production runs) via CMP_RLIB; the",
        "    merged version should reset rownames before fitting (or pin",
        "    coxphf).",
        "13. **online `met`/`meth` typo**: all three online step4 scripts",
        "    save `stats$meth <- met`, but step5 reads `d$met` everywhere ->",
        "    `dd$met` is NULL -> the per-method BH loop never runs and the",
        "    result block is a no-op REGARDLESS of significance (root cause",
        "    of the missing production step5 artifacts).  Shimmed in the",
        "    per-run step4 copies (`stats$met <- met`).",
        "14. **online KM cluster-filename mismatch**: step5 loads",
        "    `paste0('./', tolower(met), '.clusters.', cn, '.Rda')` but LRA",
        "    step4 saves `lra.clusters.<cn>.Rda`; `tolower('LRAcluster')` is",
        "    'lracluster' -> file-not-found whenever LRAcluster is a best",
        "    model.  Shimmed (LRA prefix mapped).",
        "",
        "Full register with line numbers, evidence and merge check-off:",
        "`MERGE_NOTES.md` at the repo root.")

report_file <- file.path(run_dir, "report.md")
writeLines(md, report_file)
save(list = c("status", "errors", "verdicts", "cmp_res", "n_pat"),
     file = file.path(run_dir, "report.rda"))

cat("\n== summary ==\n")
cat("unexpected outcomes:        ", n_unexpected, "\n")
cat("deterministic mismatches:   ", n_det_mismatch, "\n")
cat("report:", report_file, "\n")
quit(save = "no",
     status = if (n_unexpected == 0 && n_det_mismatch == 0) 0L else 1L)
