# ---------------------------------------------------------------------------
# step4 SNF (similarity network fusion on rnaseq+meth, spectral clustering,
# Firth cox).  Stochastic part (spectralClustering's kmeans init) is [PIN]ned
# with a fixed seed; compare against the golden (exact if stable, else
# invariants).
# ---------------------------------------------------------------------------

SNF_RDA <- "THCA_rnaseq.meth.cnvsnp-int.SNF.Rda"

test_that("step4 SNF [pinned] matches the golden", {
  skip_if(!dir.exists(gdir("step4snf")),
          "no step4snf golden yet (run: Rscript tests/capture_golden.R)")
  cd <- ensure_a("step4snf")

  expect_text_file_equal(file.path(cd, "step4snf.out"),
                         file.path(gdir("step4snf"), "stdout.txt"),
                         label = "step4snf stdout")

  g <- file.path(gdir("step4snf"), SNF_RDA)
  a <- new.env(); load(file.path(cd, SNF_RDA), envir = a)
  b <- new.env(); load(g, envir = b)
  expect_false(is.null(a[["stats"]]), label = "stats object saved")

  stable <- file.exists(file.path(gdir("step4snf"), "STABLE")) &&
            identical(trimws(readLines(file.path(gdir("step4snf"), "STABLE"), n = 1)),
                      "true")
  if (stable) {
    expect_identical(a[["stats"]], b[["stats"]], label = "stats table (exact)")
  } else {
    cat("note: step4snf pinned run not stable -> invariants only\n")
    check_stats_invariants(a[["stats"]], 8, "SNF")
  }
})
