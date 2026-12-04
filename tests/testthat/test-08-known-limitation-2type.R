# ---------------------------------------------------------------------------
# Characterization of a KNOWN LIMITATION of the current code:
#
#   step2 / step4 hard-code  dataTypes <- c("rnaseq","meth","cnvsnp")  and
#   can <- "THCA", so an input that is only available as rnaseq+cnvsnp
#   (as for the real COADREAD / CESC datasets in tcga_datasets.zip) cannot
#   be loaded at all: the expected filename
#   "rnaseq.meth.cnvsnp.T.comPatients.THCA.rda" does not exist.
#
# These tests pin down that failure mode.  After the Phase-3
# configurability work this file must be FLIPPED to expect a successful
# run end-to-end on the 2-type input.
# ---------------------------------------------------------------------------

test_that("current step2 rejects the 2-type input (documented limitation)", {
  cd <- ensure_case_b()
  st <- run_cmd(cd,
                paste0("Rscript ", shq(file.path(REPO, "step2_normData.ViLoN.R")),
                       " > b2.out"),
                file.path(cd, "b2.err"))
  expect_false(st == 0, label = "step2 must fail on 2-type input (for now)")
  err <- paste(readLines(file.path(cd, "b2.err"), warn = FALSE), collapse = "\n")
  expect_match(err, "rnaseq\\.meth\\.cnvsnp\\.T\\.comPatients\\.THCA\\.rda",
               label = "error refers to the hard-coded 3-type filename")
})

test_that("current step4 ViLoN rejects the 2-type input (documented limitation)", {
  cd <- ensure_case_b()
  st <- run_cmd(cd,
                paste0("Rscript ", shq(file.path(REPO, "step4_ViLoN.R")),
                       " > b4.out"),
                file.path(cd, "b4.err"))
  expect_false(st == 0, label = "step4_ViLoN must fail on 2-type input (for now)")
  err <- paste(readLines(file.path(cd, "b4.err"), warn = FALSE), collapse = "\n")
  expect_match(err, "rnaseq\\.meth\\.cnvsnp\\.T\\.comPatients\\.THCA\\.rda",
               label = "error refers to the hard-coded 3-type filename")
})
