# ---------------------------------------------------------------------------
# Contract of the step-1-style input fixture(s) that the downstream steps
# assume.  (step1 itself needs GDC access and is out of test scope; the
# fixtures play its role.)
# ---------------------------------------------------------------------------

test_that("3-type toy fixture honours the input contract", {
  e <- new.env()
  load(file.path(REPO, "tests", "fixtures", FIX3), envir = e)
  expect_setequal(ls(e), c("rnaseqT", "methT", "cnvsnpT", "clinicalData"))

  m <- lapply(c("rnaseqT", "methT", "cnvsnpT"), function(k) e[[k]])
  # common patient set across all types, in identical column order
  expect_identical(colnames(m[[2]]), colnames(m[[1]]))
  expect_identical(colnames(m[[3]]), colnames(m[[1]]))
  expect_true(nrow(m[[1]]) > 0 && ncol(m[[1]]) > 1)

  cl <- e[["clinicalData"]]
  need <- c("daystolastfollowup", "daystodeath", "vitalstatus", "gender",
            "yearstobirth", "pathologicstage")
  expect_true(all(need %in% colnames(cl)), label = "clinical columns")
  expect_identical(rownames(cl), colnames(m[[1]]))

  # survival times valid for the toy set (step4 drops rows with time <= 0)
  tim <- ifelse(is.na(as.numeric(cl[, "daystolastfollowup"])),
                as.numeric(cl[, "daystodeath"]),
                as.numeric(cl[, "daystolastfollowup"]))
  expect_true(all(tim > 0), label = "positive survival times")
})

test_that("2-type toy fixture honours the input contract (no meth)", {
  e <- new.env()
  load(file.path(REPO, "tests", "fixtures", FIX2), envir = e)
  expect_setequal(ls(e), c("rnaseqT", "cnvsnpT", "clinicalData"))

  m <- lapply(c("rnaseqT", "cnvsnpT"), function(k) e[[k]])
  expect_identical(colnames(m[[2]]), colnames(m[[1]]))

  cl <- e[["clinicalData"]]
  expect_identical(rownames(cl), colnames(m[[1]]))
})

test_that("annotation extracts are consistent with the fixture", {
  fx <- new.env()
  load(file.path(REPO, "tests", "fixtures", FIX3), envir = fx)
  genes <- rownames(fx[["rnaseqT"]])

  go_lines <- readLines(file.path(REPO, "tests", "fixtures", "go_extract.tsv"),
                        warn = FALSE)
  ke_lines <- readLines(file.path(REPO, "tests", "fixtures", "kegg_extract.tsv"),
                        warn = FALSE)
  ids <- scan(file.path(REPO, "tests", "fixtures", "kegg_extract.ids"),
              what = "", quiet = TRUE)

  expect_gt(length(go_lines), 0)
  expect_gt(length(ke_lines), 0)

  # same pathway SET as the kegg extract (original .ids order preserved,
  # which differs from the tsv order -- a pre-existing quirk, see README)
  ke_names <- sub("\\t.*", "", ke_lines)
  expect_setequal(ids, ke_names)
  expect_true(length(ids) == length(ke_lines))

  # every extracted term contains at least one fixture gene, so .bpg files
  # are non-degenerate (otherwise BM_gaussian would get an all-zero adj)
  for (ln in c(go_lines, ke_lines)) {
    g <- unlist(strsplit(ln, "\t"))[-1]
    expect_true(any(g %in% genes), label = paste0("term with fixture gene: ",
                                                   substr(ln, 1, 40)))
  }
})

test_that("fixture manifest records the parameters used", {
  man <- readLines(file.path(REPO, "tests", "fixtures", "manifest.txt"),
                   warn = FALSE)
  ## value = the part AFTER the first '=' (the old sub("=", "", man)
  ## stripped the '=' but KEPT both sides concatenated: "n_pat=24" ->
  ## "n_pat24")
  m <- setNames(sub("^[^=]*=", "", man), sub("=.*", "", man))
  expect_equal(m[["n_pat"]], "24")
  expect_equal(m[["n_rna"]], "500")
  expect_equal(m[["k_go"]], "300")
  expect_equal(m[["k_kegg"]], "40")
})
