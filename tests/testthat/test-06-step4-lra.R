# ---------------------------------------------------------------------------
# step4 LRAcluster (latent representation aggregation on rnaseq+meth,
# kmeans on the 2-D coordinate, Firth cox).
# Stochastic parts (runif inside LRAcluster's EM-like loop, kmeans init)
# are [PIN]ned with a fixed seed set before LRAcluster().
# ---------------------------------------------------------------------------

LRA_RDA <- "THCA_rnaseq.meth.cnvsnp-int.LRAcluster.Rda"

test_that("step4 LRAcluster [pinned] matches the golden", {
  skip_if(!dir.exists(gdir("step4lra")),
          "no step4lra golden yet (run: Rscript tests/capture_golden.R)")
  cd <- ensure_a("step4lra")

  expect_text_file_equal(file.path(cd, "step4lra.out"),
                         file.path(gdir("step4lra"), "stdout.txt"),
                         label = "step4lra stdout")

  g <- file.path(gdir("step4lra"), LRA_RDA)
  a <- new.env(); load(file.path(cd, LRA_RDA), envir = a)
  b <- new.env(); load(g, envir = b)
  expect_false(is.null(a[["stats"]]), label = "stats object saved")

  stable <- file.exists(file.path(gdir("step4lra"), "STABLE")) &&
            identical(trimws(readLines(file.path(gdir("step4lra"), "STABLE"), n = 1)),
                      "true")
  if (stable) {
    expect_identical(a[["stats"]], b[["stats"]], label = "stats table (exact)")
  } else {
    cat("note: step4lra pinned run not stable -> invariants only\n")
    check_stats_invariants(a[["stats"]], 8, "LRAcluster")
  }
})
