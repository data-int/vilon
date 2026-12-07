# ---------------------------------------------------------------------------
# step5 (aggregate ViLoN/SNF/LRAcluster stats + literature table -> summary
# table + figures).  Deterministic given the three stats RDAs; the summary
# artifact is golden-matched (the PNGs are cosmetic, not checked).
# Merged contract: results/significant_model_results.csv when a model clears
# the filter, results/nonesig.txt otherwise (the toy fixture lands on the
# no-significant-model path).  Runs under xvfb-run when available (headless
# X).
# ---------------------------------------------------------------------------

test_that("step5 summary table matches the golden exactly", {
  skip_if(!dir.exists(gdir("step5")),
          "no step5 golden yet (run: Rscript tests/capture_golden.R)")
  cd <- ensure_a("step5")
  a <- if (file.exists(file.path(gdir("step5"), "significant_model_results.csv")))
      "significant_model_results.csv" else "nonesig.txt"
  out <- file.path(cd, "results", a)
  expect_true(file.exists(out), label = "step5 summary artifact produced")
  expect_text_file_equal(out,
                         file.path(gdir("step5"), a))
})
