# ---------------------------------------------------------------------------
# O27: N_eff population consistency.  The paper's N_eff (Eq. 1:
# 1000 * Ng * (2^|log2HR| - 1) / N) needs ONE population for Ng and N.
# With clustfor=full the survival fit set is a strict SUBSET of the
# de-novo network, and the frozen prod mixed the two (Ng from the fit
# set, N from the network).  O27 writes the summary tables SPLIT by
# population (O27c), each keeping the original pipeline's 12 column
# names with the facet/stratum name prepended as column 1:
#
#   significant_model_results.csv         -- the SURVIVAL cohort:
#       grSize/refSize the fit-set strata, fullSize the fit set,
#       prod = N_eff on the fit set (the primary score: table order,
#       symbol size).  The Cox fit is the model, the network is what
#       it extrapolates to
#   significant_model_results_full.csv    -- the FULL de-novo network
#       (the same schema; the Cox fit is post-hoc for it), written
#       only when the fit set is a proper subset of the network --
#       the same trigger as comparison_full.png
#
# step4 stores the missing populations (fitSize, refSizeFull,
# grSizeFull); step5 computes both variants and names the facet.  The
# hazard-ratio math stays on the paper's rounded HR (absHR =
# round(2^|log2HR|, 2) from the stats table's 2-dp log2HRs) -- that is
# exactly the value Eq. 1 was fed when the paper's tables were
# generated, so the frozen numbers are reproduced bit-exactly.
#
#   (a) step4 schema: the three N_eff columns are present on the stats
#       tables of all three methods -- including the 0-row (no-event)
#       schema
#   (b) partial clinical x clustfor=full: the fit set is the KM rda
#       (6 of 8), the network stays 8, the fit-set NOTE is printed
#   (c) step5 tables: a pre-O27 stats table (no new columns)
#       reproduces the frozen table exactly in columns 2-13 (fit set
#       <- network, so ONE table -- no _full file, no full-network
#       figure); an O27 table computes the primary prod on the
#       survival cohort (6) and the _full mirror's prod on the full
#       network (8), both from the paper's 2-dp HR (absHR =
#       round(2^|log2HR|, 2)); the full-network table + figure are
#       written only when the two populations differ
# ---------------------------------------------------------------------------

## -- scratch builder (test-10's design; test files don't share
## top-level definitions): case A with 2 of 8 clinical rows dropped and
## clustfor=full, so the network = 8 and the fit set = 6 (all-censored
## toy: 0 events, 0 model rows) --
vilon_neff_scratch <- function(case_cd, name, root = REPO) {
  cd <- file.path(case_cd, paste0("neff_scratch_", name))
  unlink(cd, recursive = TRUE)
  dir.create(cd)
  for (f in c("bpgs", "data", "vilon_common.R",
              "rnaseq.meth.cnvsnp.T.comPatients.THCA.rda"))
    file.copy(file.path(case_cd, f), cd, recursive = TRUE)
  file.symlink(file.path(root, "literature"), file.path(cd, "literature"))
  file.symlink(file.path(root, "LRAcluster", "R"), file.path(cd, "R"))

  cf <- file.path(cd, "rnaseq.meth.cnvsnp.T.comPatients.THCA.rda")
  objs <- new.env()
  load(cf, envir = objs)
  cl <- get("clinicalData", envir = objs)
  wasMatrix <- is.matrix(cl)
  if (wasMatrix) cl <- as.data.frame(cl, stringsAsFactors = FALSE)
  cl <- cl[-c(1, 2), , drop = FALSE] ## partial clinical: 6 of 8
  assign("clinicalData", if (wasMatrix) as.matrix(cl) else cl, envir = objs)
  save(list = ls(objs), file = cf, envir = objs)

  writeLines("clustfor\tfull", file.path(cd, "config.txt"))
  vilon_make_meta(cd, "thca_toy_8x500.rda", "rnaseq.meth.cnvsnp", root)
  invisible(cd)
}

## kmfor=none in the scratch meta: the toy has no events, so the KM
## curve path would plot a 0-event survival fit -- the table math is
## the unit under test
vilon_neff_set_kmfor <- function(cd, value = "none") {
  f <- file.path(cd, "meta.T.comPatients.THCA.rda")
  me <- new.env(); load(f, envir = me)
  me$cfgTable[["kmfor"]] <- value
  save(list = ls(me), file = f, envir = me)
  invisible(NULL)
}

## one synthetic significant-facet row, self-consistent with step4's
## per-facet invariant (facs / log2HRs / grSize / grSizeFull all from
## the same significant-facet set; every stratum fits its own
## population):
##   8-network world, 6 fit set, reference stratum 1 (fit) / 1 (full),
##   significant stratum 5 (fit) / 7 (full) -- 1 + 5 = 6, 1 + 7 = 8 --
##   log2HR 0.77 (the 2-dp the stats table stores; 2^0.77 -> 1.71)
vilon_neff_row <- function(schema) {
  base <- c(model = "int", AIC = "100.5", BIC = "110.2", cn = "5",
            facs = "intF2", p = "0.001", q = "0.002",
            avgHR = "1.71", meanLog2HR = "0.77", maxHR = "1.71",
            maxLog2HR = "0.77", log2HRs = "0.77", grSize = "[1], 5",
            grAve = "5", nSig = "1", pctSig = "0.333333333333333",
            pFacs = "0.001")
  neff <- if (schema == "new")
      c(fitSize = "6", refSizeFull = "1", grSizeFull = "7")
  else character(0) ## pre-O27 table: the three columns absent
  ## as.data.frame on a named ATOMIC vector makes one column of n
  ## ROWS (the names become row labels) -- a 1-row x n-col frame needs
  ## the list form; fullSize is the one numeric column in the real
  ## step4 schema (integer nPatients), the rest are character
  d <- as.data.frame(as.list(c(base, neff, fullSize = "8", meth = "ViLoN",
                               met = "ViLoN")),
                     stringsAsFactors = FALSE)
  d$fullSize <- as.integer(d$fullSize)
  d
}

## run step5 on a scratch with the synthetic stats row; returns the
## PRIMARY summary table (the survival cohort).  The full-network
## mirror, when written, is significant_model_results_full.csv
## (read directly where the test needs it)
vilon_neff_step5 <- function(cd, schema, root = REPO) {
  vilon_run_step4_vilon(cd, root)
  sf <- file.path(cd, "THCA_rnaseq.meth.cnvsnp-int.ViLoN.Rda")
  in_ <- new.env()
  in_$stats <- vilon_neff_row(schema)
  save(list = "stats", file = sf, envir = in_)
  vilon_neff_set_kmfor(cd)
  vilon_run_step5(cd, root)
  read.csv(file.path(cd, "results", "significant_model_results.csv"),
           stringsAsFactors = FALSE)
}

## the 13-column table schema: the facet/stratum name in column 1 +
## the ORIGINAL pipeline's 12 column names in the original order
NEFF_TAB_COLS <- c("facet", "met", "model", "cn", "q", "q.model", "AIC",
                   "grSize", "refSize", "fullSize", "absHR", "log2HR",
                   "prod")

test_that("O27 (a): the stats schema gains the N_eff bookkeeping (0-row safe, all methods)", {
  metOf <- c(step4vilon = "ViLoN", step4snf = "SNF",
             step4lra = "LRAcluster")
  for (st in names(metOf)) {
    cd <- ensure_a(st)
    f <- file.path(cd, paste0("THCA_rnaseq.meth.cnvsnp-int.",
                              metOf[[st]], ".Rda"))
    e <- new.env(); load(f, envir = e)
    s <- get("stats", envir = e)
    expect_true(all(c("fitSize", "refSizeFull",
                      "grSizeFull") %in% colnames(s)),
                label = paste0(st, ": the O27 columns exist"))
    ## the toy is all-censored: 0 model rows, and the 0-row schema
    ## still carries the new columns (character, like its neighbors)
    expect_equal(nrow(s), 0, label = paste0(st, ": all-censored toy"))
    for (cl in c("fitSize", "refSizeFull",
                 "grSizeFull"))
      expect_true(is.character(s[[cl]]),
                  label = paste0(st, ": ", cl, " is character"))
  }
})

test_that("O27 (b): partial clinical x clustfor=full keeps both populations", {
  cd0 <- ensure_a("step3")
  cd <- vilon_neff_scratch(cd0, "partial")
  vilon_run_step4_vilon(cd, REPO)
  out <- readLines(file.path(cd, "step4vilon.out"), warn = FALSE)
  expect_true(any(grepl("survival analysis restricted to 6 of 8", out)),
              label = "the fit-set NOTE (6 of 8 clustered)")
  e <- new.env()
  load(file.path(cd, "THCA_rnaseq.meth.cnvsnp-int.ViLoN.Rda"), envir = e)
  s <- get("stats", envir = e)
  expect_equal(nrow(s), 0, label = "all-censored: 0 model rows")
  expect_true(all(c("fitSize", "refSizeFull",
                    "grSizeFull") %in% colnames(s)),
              label = "the O27 columns on the 0-row table")
  ## the KM rda IS the fit set: 6 of the 8 network patients
  km <- new.env(); load(file.path(cd, "vilon.clusters.2.Rda"), envir = km)
  expect_equal(nrow(km$dat), 6, label = "fit set = 6 (the KM rda)")
  ## and the network kept all 8 patients (the de-novo cohort)
  csv <- read.csv(file.path(cd, "results",
                            "integrated_stratification_ViLoN.2.clusters.csv"),
                  check.names = FALSE, stringsAsFactors = FALSE)
  expect_equal(nrow(csv), 8, label = "network = all 8 (the cluster CSV)")
})

test_that("O27 (c): step5 splits the summary tables by population (frozen fallback + exact math)", {
  cd0 <- ensure_a("step3")

  ## pre-O27 table: the frozen math is reproduced exactly -- the fit
  ## set falls back to the full network (so the two populations
  ## coincide: ONE table, no _full file, no full-network figure), the
  ## 2-dp absHR is in the formula, and columns 2-13 are the frozen
  ## 12 columns with the frozen values
  cdO <- vilon_neff_scratch(cd0, "step5old")
  tbO <- vilon_neff_step5(cdO, "old")
  expect_identical(colnames(tbO), NEFF_TAB_COLS,
                   label = "the 13-column table schema (facet + the frozen 12)")
  expect_equal(nrow(tbO), 1)
  expect_equal(tbO$facet, "intF2",
               label = "the facet is named (column 1)")
  expect_equal(as.numeric(tbO$grSize), 5)
  expect_equal(as.numeric(tbO$refSize), 1)
  expect_equal(as.numeric(tbO$fullSize), 8,
               label = "pre-O27 fallback: fullSize = fit set <- network")
  expect_equal(as.numeric(tbO$absHR), 1.71,
               label = "the 2-dp absHR (frozen display)")
  ## floor(round((1.71-1)*5, 2) / 8 * 1000) = floor(443.75) = 443
  expect_equal(as.numeric(tbO$prod), 443, label = "frozen prod")
  expect_false(file.exists(file.path(cdO, "results",
                                     "significant_model_results_full.csv")),
               label = "no _full table when populations coincide")
  expect_true(file.exists(file.path(cdO, "results", "comparison.png")),
              label = "the trade-off figure (kmfor=none world)")
  expect_false(file.exists(file.path(cdO, "results",
                                     "comparison_full.png")),
               label = "no full-network figure when populations coincide")

  ## O27 tables: prod on the SURVIVAL cohort (6) in the primary, the
  ## _full mirror's prod on the FULL network (8), both from the
  ## paper's 2-dp HR (absHR = round(2^|0.77|, 2) = 1.71):
  ##   primary: floor(round((1.71-1)*5, 2) / 6 * 1000) = 591
  ##   _full:   floor(round((1.71-1)*7, 2) / 8 * 1000) = 621
  cdN <- vilon_neff_scratch(cd0, "step5new")
  tbN <- vilon_neff_step5(cdN, "new")
  tbF <- read.csv(file.path(cdN, "results",
                            "significant_model_results_full.csv"),
                  stringsAsFactors = FALSE)
  expect_identical(colnames(tbN), NEFF_TAB_COLS)
  expect_identical(colnames(tbF), NEFF_TAB_COLS,
                   label = "the _full table keeps the same 13-column schema")
  ## the same model row in both populations
  expect_equal(tbN$facet, "intF2")
  expect_equal(tbF$facet, tbN$facet)
  expect_equal(as.numeric(tbF$cn), as.numeric(tbN$cn))
  ## the primary: the survival cohort
  expect_equal(as.numeric(tbN$grSize), 5)
  expect_equal(as.numeric(tbN$refSize), 1)
  expect_equal(as.numeric(tbN$fullSize), 6,
               label = "primary: fullSize = the survival cohort")
  expect_equal(as.numeric(tbN$absHR), 1.71,
               label = "absHR rounded to 2 dp (display)")
  expect_equal(tbN$log2HR, 0.77,
               label = "the log2HR column keeps the 2-dp display")
  expect_equal(as.numeric(tbN$prod), 591,
               label = "N_eff on the survival cohort")
  ## the _full mirror: the full de-novo network
  expect_equal(as.numeric(tbF$grSize), 7,
               label = "full: the full-network stratum")
  expect_equal(as.numeric(tbF$refSize), 1)
  expect_equal(as.numeric(tbF$fullSize), 8,
               label = "full: fullSize = the de-novo network")
  expect_equal(as.numeric(tbF$absHR), 1.71)
  expect_equal(as.numeric(tbF$log2HR), 0.77)
  expect_equal(as.numeric(tbF$prod), 621,
               label = "N_eff on the full de-novo network")
  ## the N_eff geometry: each table's strata fit its own population
  expect_true(as.numeric(tbN$refSize) + as.numeric(tbN$grSize) <=
                as.numeric(tbN$fullSize))
  expect_true(as.numeric(tbF$refSize) + as.numeric(tbF$grSize) <=
                as.numeric(tbF$fullSize))
  ## the populations differ (fit set 6 != network 8): the
  ## full-network table + figure are written as well
  expect_true(file.exists(file.path(cdN, "results", "comparison.png")),
              label = "the survival-cohort figure")
  expect_true(file.exists(file.path(cdN, "results",
                                    "comparison_full.png")),
              label = "the full-network figure (populations differ)")
})
