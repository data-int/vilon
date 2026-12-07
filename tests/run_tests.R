# ---------------------------------------------------------------------------
# Run the ViLoN characterization test suite:
#     Rscript tests/run_tests.R
# ---------------------------------------------------------------------------
args <- commandArgs(trailingOnly = FALSE)
f <- grep("^--file=", args)
if (length(f) == 0) stop("run via: Rscript tests/run_tests.R")
script_dir <- dirname(normalizePath(sub("^--file=", "", args[[f[1]]])))
repo_root  <- dirname(script_dir)
Sys.setenv(VILON_REPO_ROOT = repo_root)

library(testthat)
res <- test_dir(file.path(repo_root, "tests", "testthat"),
                reporter = "summary", stop_on_failure = FALSE)
df <- as.data.frame(res)
## an ERRORed test has failed == 0 (no expectation could complete) but
## error == TRUE; count both, or the gate exits 0 on a crashed test
nerr <- if ("error" %in% names(df)) sum(df$error) else 0L
nfail <- sum(df$failed) + nerr
cat("\n== summary ==",
    "passed:", sum(df$passed),
    "failed:", sum(df$failed),
    "errors:", nerr,
    "warnings:", sum(df$warning),
    "skipped:", sum(df$skipped), "\n")
quit(status = if (nfail > 0) 1L else 0L)
