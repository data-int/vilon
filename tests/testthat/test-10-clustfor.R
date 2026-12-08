# ---------------------------------------------------------------------------
# O22: clustfor -- de-novo clustering with partial clinical data.
#
#   (a) config contract: default, step1 validation, meta freezing
#   (b) clustfor=full on case A (8/8 complete clinical rows) must be
#       OUTPUT-IDENTICAL to the clinical-mode run (the frozen behavior on
#       complete-clinical cohorts: same patient set, same outputs)
#   (c) partial clinical (2 of 8 rows dropped) x both modes x the three
#       methods: full mode clusters all 8 patients, the survival fit set
#       is the 6 with data (explicit NOTE), SNF no longer hard-stops,
#       clinical mode still clusters the 6 (ViLoN/LRA) or the full 8
#       (SNF, O13 network)
#   (d) boundary: a clinical set with no usable row at all still hits
#       the frozen align_clinical hard stop (unchanged behavior)
# ---------------------------------------------------------------------------

## -- scratch-case builder ----------------------------------------------------
## Derive a step4-only scratch case from the memoized case A dir: copy the
## step4 inputs, rewrite the combined rda's clinicalData (row drops / NA
## times), and synthesize the meta from a scratch config (clustfor value).
## Returns the scratch dir.
SCRATCH_BASE <- "clustfor_scratch"

vilon_clustfor_scratch <- function(case_cd, name, clustfor,
                                   drop_rows = integer(0),
                                   na_times = FALSE, root = REPO) {
  cd <- file.path(case_cd, paste0(SCRATCH_BASE, "_", name))
  unlink(cd, recursive = TRUE)
  dir.create(cd)
  for (f in c("bpgs", "data", "vilon_common.R",
              "rnaseq.meth.cnvsnp.T.comPatients.THCA.rda"))
    file.copy(file.path(case_cd, f), cd, recursive = TRUE)
  ## the symlinks the scripts may resolve (LRA sources R/ via the code
  ## root; the step4 scripts only need the bpgs + annotation + rda)
  file.symlink(file.path(root, "literature"), file.path(cd, "literature"))
  file.symlink(file.path(root, "LRAcluster", "R"), file.path(cd, "R"))

  ## rewrite clinicalData in the combined rda (keep the combined-rda
  ## alphabetical object order: save via ls(), as step1 does)
  cf <- file.path(cd, "rnaseq.meth.cnvsnp.T.comPatients.THCA.rda")
  objs <- new.env()
  load(cf, envir = objs)
  cl <- get("clinicalData", envir = objs)
  wasMatrix <- is.matrix(cl)
  if (wasMatrix) cl <- as.data.frame(cl, stringsAsFactors = FALSE)
  if (length(drop_rows) > 0) cl <- cl[-drop_rows, , drop = FALSE]
  if (na_times) {
    cl[["daystolastfollowup"]] <- NA
    cl[["daystodeath"]] <- NA
  }
  assign("clinicalData", if (wasMatrix) as.matrix(cl) else cl, envir = objs)
  save(list = ls(objs), file = cf, envir = objs)

  ## scratch config: only clustfor is non-default
  writeLines(paste0("clustfor\t", clustfor), file.path(cd, "config.txt"))
  vilon_make_meta(cd, "thca_toy_8x500.rda", "rnaseq.meth.cnvsnp", root)
  invisible(cd)
}

## run a pinned step4 script from the scratch dir (CWD-relative scripts)
run_step4 <- function(cd, script, root = REPO) {
  p <- patch_script(script, cd, root)
  out <- sub("[.]R$", ".out", basename(script))
  st <- run_cmd(cd, paste0("Rscript ", shq(p), " > ", out),
                file.path(cd, paste0(basename(script), ".err")),
                extra_env = vilon_ver_env(root))
  if (st != 0) {
    cat(readLines(file.path(cd, paste0(basename(script), ".err")),
                  warn = FALSE), sep = "\n")
    stop(sprintf("%s failed (status %d)", script, st))
  }
  invisible(readLines(file.path(cd, out), warn = FALSE))
}

## sample IDs of a step4 cluster CSV (ViLoN writes row.names=TRUE -> an
## empty first header cell, so read.csv lifts the patient IDs into the
## ROWNAMES; SNF/LRA write an explicit 'sample' column)
clust_csv_samples <- function(f) {
  d <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  if ("sample" %in% colnames(d)) d$sample else rownames(d)
}

test_that("clustfor config contract (default, validation, freezing)", {
  cfg <- vilon_config_defaults()
  expect_equal(cfg$clustfor, "clinical",
               label = "default is the frozen behavior")

  ## known key: parses without the unknown-key warning
  tf <- tempfile("vilon_clustfor_"); dir.create(tf)
  on.exit(unlink(tf, recursive = TRUE))
  writeLines("clustfor\tfull", file.path(tf, "config.txt"))
  expect_no_warning(cfgT <- vilon_read_config(file.path(tf, "config.txt")))
  ## cfgTable columns are length-1 lists (t(as.list()) construction);
  ## vilon_check_choice consumes them via as.character, as do the steps
  expect_equal(as.character(cfgT$clustfor), "full",
               label = "clustfor is a known key")

  ## step1's validator accepts exactly the two values
  expect_equal(vilon_check_choice("clustfor", "clinical",
                                  c("clinical", "full")), "clinical")
  expect_equal(vilon_check_choice("clustfor", "full",
                                  c("clinical", "full")), "full")
  expect_error(vilon_check_choice("clustfor", "bogus",
                                  c("clinical", "full")),
               label = "unknown value is a hard error")

  ## the case meta carries the frozen value (step1 freezes the config);
  ## seed the case (no pipeline step) so the synthesized meta exists
  cd <- vilon_ensure_case(CASE_A, FIX3, "rnaseq.meth.cnvsnp", "extract")
  e <- new.env(); load(file.path(cd, "meta.T.comPatients.THCA.rda"), envir = e)
  expect_equal(as.character(e$cfgTable$clustfor), "clinical",
               label = "meta freezes the default clustfor")
})

test_that("clustfor=full on a complete-clinical cohort is output-identical", {
  ## the clinical-mode baseline is case A's OWN step4 outputs (run here,
  ## memoized) -- the full-mode scratch run must match them exactly
  cd  <- ensure_a("step4lra")
  sc  <- vilon_clustfor_scratch(cd, "full", "full")
  all8 <- read.csv(file.path(cd, "results",
               "integrated_stratification_ViLoN.2.clusters.csv"),
               check.names = FALSE, stringsAsFactors = FALSE)
  n8 <- nrow(all8) ## the clinical-mode run clustered all 8 (8/8 clinical)

  ## ViLoN: stdout, cluster CSVs and the stats rda are byte/identical to
  ## the clinical-mode (frozen behavior) outputs of case A
  out <- run_step4(sc, "step4_ViLoN.R")
  expect_equal(out,
               readLines(file.path(cd, "step4vilon.out"), warn = FALSE),
               label = "ViLoN stdout identical (no NOTE: fit set is full)")
  ## kmin=2..kmax=9 clamped to n-1 = 2:7 for the 8-patient fixture
  for (k in 2:7) {
    f <- sprintf("results/integrated_stratification_ViLoN.%d.clusters.csv", k)
    expect_equal(clust_csv_samples(file.path(sc, f)),
                 clust_csv_samples(file.path(cd, f)),
                 label = paste0("ViLoN k=", k, " cluster CSV identical"))
  }
  a <- new.env(); load(file.path(sc, "THCA_rnaseq.meth.cnvsnp-int.ViLoN.Rda"), envir = a)
  b <- new.env(); load(file.path(cd, "THCA_rnaseq.meth.cnvsnp-int.ViLoN.Rda"), envir = b)
  expect_identical(a$stats, b$stats, label = "ViLoN stats rda identical")

  ## SNF and LRA: stdout + cluster CSVs identical
  out <- run_step4(sc, "step4_SNF.R")
  expect_equal(out, readLines(file.path(cd, "step4snf.out"), warn = FALSE),
               label = "SNF stdout identical")
  out <- run_step4(sc, "step4_LRAcluster.R")
  expect_equal(out, readLines(file.path(cd, "step4lra.out"), warn = FALSE),
               label = "LRA stdout identical")
  for (m in c("SNF", "LRA")) {
    f <- sprintf("results/integrated_stratification_%s.2.clusters.csv", m)
    expect_equal(clust_csv_samples(file.path(sc, f)),
                 clust_csv_samples(file.path(cd, f)),
                 label = paste0(m, " k=2 cluster CSV identical"))
  }
  expect_true(n8 == 8, label = "sanity: case A clusters all 8 patients")
})

test_that("partial clinical: clustfor=full clusters all, fits on the subset", {
  cd <- ensure_a("step3")
  drop <- c(1, 2) ## two rows without survival data
  e <- new.env()
  load(file.path(cd, "rnaseq.meth.cnvsnp.T.comPatients.THCA.rda"), envir = e)
  cl <- e$clinicalData
  if (is.matrix(cl)) cl <- as.data.frame(cl, stringsAsFactors = FALSE)
  s6 <- rownames(cl)[3:8]

  sc <- vilon_clustfor_scratch(cd, "full_partial", "full", drop_rows = drop)

  ## -- ViLoN: network on all 8, fit set 6, NOTE printed --
  out <- run_step4(sc, "step4_ViLoN.R")
  expect_true(any(grepl("Patients with bpgs in all 3 data types: 8", out)),
              label = "ViLoN clusters all 8 patients")
  expect_true(any(grepl("survival analysis restricted to 6 of 8", out)),
              label = "ViLoN NOTE: fit set 6 of 8")
  ## kmin=2..kmax=9 clamped to n-1 = 2:7 for the 8-patient fixture
  for (k in 2:7) {
    s <- clust_csv_samples(file.path(sc,
          sprintf("results/integrated_stratification_ViLoN.%d.clusters.csv", k)))
    expect_equal(sort(s), sort(rownames(cl)),
                 label = paste0("ViLoN k=", k, " assigns all 8 patients"))
    rda <- file.path(sc, sprintf("vilon.clusters.%d.Rda", k))
    expect_true(file.exists(rda), label = paste0("k=", k, " KM rda"))
    ee <- new.env(); load(rda, envir = ee)
    expect_equal(nrow(ee$dat), 6, label = paste0("k=", k, " KM rda = fit set 6"))
    expect_equal(sort(rownames(ee$dat)), sort(s6),
                 label = paste0("k=", k, " KM rda = the 6 with data"))
  }
  st <- new.env(); load(file.path(sc, "THCA_rnaseq.meth.cnvsnp-int.ViLoN.Rda"),
                       envir = st)
  expect_false(is.null(st$stats), label = "stats rda written (0 rows: toy is all-censored)")
  expect_equal(nrow(st$stats), 0, label = "no events in the fit set -> 0 model rows")

  ## -- SNF: no hard stop; network 8, fit set 6 --
  out <- run_step4(sc, "step4_SNF.R")
  expect_true(any(grepl("SNF survival analysis restricted to 6 of 8", out)),
              label = "SNF NOTE: fit set 6 of 8")
  s <- clust_csv_samples(file.path(sc,
       "results/integrated_stratification_SNF.2.clusters.csv"))
  expect_equal(sort(s), sort(rownames(cl)), label = "SNF assigns all 8 patients")
  ee <- new.env(); load(file.path(sc, "snf.clusters.2.Rda"), envir = ee)
  expect_equal(nrow(ee$dat), 6, label = "SNF KM rda = fit set 6")
  expect_equal(sort(rownames(ee$dat)), sort(s6), label = "SNF KM rda patients")

  ## -- LRA: network 8, fit set 6 --
  out <- run_step4(sc, "step4_LRAcluster.R")
  expect_true(any(grepl("LRAcluster survival analysis restricted to 6 of 8", out)),
              label = "LRA NOTE: fit set 6 of 8")
  s <- clust_csv_samples(file.path(sc,
       "results/integrated_stratification_LRA.2.clusters.csv"))
  expect_equal(sort(s), sort(rownames(cl)), label = "LRA assigns all 8 patients")
  ee <- new.env(); load(file.path(sc, "lra.clusters.2.Rda"), envir = ee)
  expect_equal(nrow(ee$dat), 6, label = "LRA KM rda = fit set 6")
})

test_that("partial clinical: clustfor=clinical (default) keeps the frozen behavior", {
  cd <- ensure_a("step3")
  sc <- vilon_clustfor_scratch(cd, "clin_partial", "clinical", drop_rows = c(1, 2))
  e <- new.env()
  load(file.path(cd, "rnaseq.meth.cnvsnp.T.comPatients.THCA.rda"), envir = e)
  cl <- e$clinicalData
  if (is.matrix(cl)) cl <- as.data.frame(cl, stringsAsFactors = FALSE)
  s6 <- sort(rownames(cl)[3:8])

  ## ViLoN: the frozen patient set = the 6 with usable survival data
  out <- run_step4(sc, "step4_ViLoN.R")
  expect_true(any(grepl("Patients with bpgs in all 3 data types: 6", out)),
              label = "ViLoN (clinical) clusters the 6 with data")
  expect_false(any(grepl("restricted to", out)), label = "no fit-set NOTE")
  s <- clust_csv_samples(file.path(sc,
       "results/integrated_stratification_ViLoN.2.clusters.csv"))
  expect_equal(sort(s), s6, label = "ViLoN (clinical) assigns the 6 only")

  ## SNF: the network still covers all 8 (O13); fit set 6
  out <- run_step4(sc, "step4_SNF.R")
  expect_true(any(grepl("SNF survival analysis restricted to 6 of 8", out)),
              label = "SNF (clinical) NOTE: fit set 6 of 8")
  s <- clust_csv_samples(file.path(sc,
       "results/integrated_stratification_SNF.2.clusters.csv"))
  expect_equal(length(s), 8, label = "SNF (clinical) still clusters all 8")

  ## LRA: the frozen patient set = the 6 with usable survival data
  out <- run_step4(sc, "step4_LRAcluster.R")
  expect_true(any(grepl("Common patients across 3 data types: 6", out)),
              label = "LRA (clinical) clusters the 6 with data")
  s <- clust_csv_samples(file.path(sc,
       "results/integrated_stratification_LRA.2.clusters.csv"))
  expect_equal(sort(s), s6, label = "LRA (clinical) assigns the 6 only")
})

test_that("no usable clinical row at all: loud error, unchanged from frozen", {
  ## clinical rows exist but carry no usable time (both columns NA):
  ## every method's pre-filter drops all of them, and align_clinical
  ## hard-stops on a zero-row clinical object (frozen behavior -- a
  ## clinical file matching no patient is a data-integrity error).  The
  ## clustfor feature does not change that boundary: partial clinical
  ## data (at least one usable row) is the supported case.
  cd <- ensure_a("step3")
  sc <- vilon_clustfor_scratch(cd, "empty_full", "full", na_times = TRUE)
  p <- patch_script("step4_SNF.R", sc, REPO)
  st <- run_cmd(sc, paste0("Rscript ", shq(p), " > snf.out"),
                file.path(sc, "snf.err"), extra_env = vilon_ver_env(REPO))
  expect_false(st == 0, label = "SNF stops on a zero-row clinical set")
  err <- readLines(file.path(sc, "snf.err"), warn = FALSE)
  expect_true(any(grepl("No clinical row matches any data column", err)),
              label = "the frozen align_clinical error is the one")
})
