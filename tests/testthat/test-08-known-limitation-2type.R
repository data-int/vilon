# ---------------------------------------------------------------------------
# 2-type input (rnaseq+cnvsnp), post-merge behaviour.
#
# Pre-merge, step2/step4 hard-coded dataTypes <- c("rnaseq","meth","cnvsnp")
# and can <- "THCA", so an input that is only available as rnaseq+cnvsnp
# (as for the real COADREAD / CESC datasets in tcga_datasets.zip) could not
# be loaded at all: the expected filename
# "rnaseq.meth.cnvsnp.T.comPatients.THCA.rda" did not exist.
#
# The Phase-3 configurability work (the web->standalone merge; can and
# dataTypes are now auto-derived from the input file name, see MERGE_NOTES
# and CONFIG_DELTA.md) removed the limitation.  This file is the FLIPPED
# version of the old characterization test: the 2-type toy must now run
# step2 -> step3 -> step4 successfully end-to-end.
# ---------------------------------------------------------------------------

test_that("step2 accepts the 2-type input (was a documented limitation)", {
  cd <- ensure_case_b()
  h  <- vilon_case_hash(CASE_B, FIX2)
  vilon_ensure_step(cd, "step2", h, function(cd) vilon_run_step2(cd, REPO))
  norm <- file.path(cd, "normalized")
  a <- sort(list.files(norm, pattern = "\\.P\\.rnk$", full.names = FALSE))
  # 8 patients x 2 auto-derived types (rnaseq, cnvsnp); expect_length has
  # no label arg in this testthat (3.3.2), hence expect_equal on length
  expect_equal(length(a), 16, label = "step2 .rnk file count (8 patients x 2 types)")
  expect_true(all(grepl("^THCA\\.(rnaseq|cnvsnp)\\.", a)),
              label = "rnk names carry the two auto-derived types")
})

test_that("step4 ViLoN accepts the 2-type input (was a documented limitation)", {
  cd <- ensure_case_b()
  h  <- vilon_case_hash(CASE_B, FIX2)
  vilon_ensure_step(cd, "step2", h, function(cd) vilon_run_step2(cd, REPO))
  vilon_ensure_step(cd, "step3", h, function(cd) vilon_run_step3(cd, REPO))
  vilon_ensure_step(cd, "step4vilon", h, function(cd) vilon_run_step4_vilon(cd, REPO))
  out <- file.path(cd, "THCA_rnaseq.cnvsnp-int.ViLoN.Rda")
  expect_true(file.exists(out), label = "step4 integrated rda (2-type name)")
})
