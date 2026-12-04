# ---------------------------------------------------------------------------
# step5 (aggregate ViLoN/SNF/LRAcluster stats + literature table ->
# THCA.all.tab + scatter plot).  Deterministic given the three stats RDAs;
# the summary TABLE is golden-matched (the PDF is cosmetic, not checked).
# Runs under xvfb-run when available (headless X).
# ---------------------------------------------------------------------------

test_that("step5 summary table matches the golden exactly", {
  skip_if(!dir.exists(gdir("step5")),
          "no step5 golden yet (run: Rscript tests/capture_golden.R)")
  cd <- ensure_a("step5")
  expect_true(file.exists(file.path(cd, "THCA.all.tab")),
              label = "THCA.all.tab produced")
  expect_text_file_equal(file.path(cd, "THCA.all.tab"),
                         file.path(gdir("step5"), "THCA.all.tab"))
})
