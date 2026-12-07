# ---------------------------------------------------------------------------
# step4 ViLoN (SBM per patient network + VI patient-patient + SBM clustering
# + Firth cox).  Stochastic -> run [PIN]ned (sequential backend + fixed seed,
# see tests/lib/pipeline.R).  If the pinned run proved stable across repeated
# captures, compare EXACTLY against the golden; otherwise fall back to
# structural invariants (flag in tests/golden/A-3type/step4vilon/STABLE).
# ---------------------------------------------------------------------------

VILOn_RDA <- "THCA_rnaseq.meth.cnvsnp-int.ViLoN.Rda"

test_that("step4 ViLoN [pinned] matches the golden", {
  skip_if(!dir.exists(gdir("step4vilon")),
          "no step4vilon golden yet (run: Rscript tests/capture_golden.R)")
  cd <- ensure_a("step4vilon")

  # 1) the printed survival-stats table (scientific output)
  expect_text_file_equal(file.path(cd, "step4vilon.out"),
                         file.path(gdir("step4vilon"), "stdout.txt"),
                         label = "step4vilon stdout")

  # 2) the saved stats object
  g <- file.path(gdir("step4vilon"), VILOn_RDA)
  a <- new.env(); load(file.path(cd, VILOn_RDA), envir = a)
  b <- new.env(); load(g, envir = b)
  expect_false(is.null(a[["stats"]]), label = "stats object saved")

  stable <- file.exists(file.path(gdir("step4vilon"), "STABLE")) &&
            identical(trimws(readLines(file.path(gdir("step4vilon"), "STABLE"), n = 1)),
                      "true")
  if (stable) {
    expect_identical(a[["stats"]], b[["stats"]], label = "stats table (exact)")
  } else {
    cat("note: step4vilon pinned run not stable -> invariants only\n")
    check_stats_invariants(a[["stats"]], 8, "ViLoN")
  }
})
