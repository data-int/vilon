# ---------------------------------------------------------------------------
# O24: step4 robustness for long production runs (the epu25 200/389-patient
# runs).  All subtests ride on the memoized case A (8x500 3-type toy):
#
#   (a) ppmon config contract (default 0 = frozen behavior, validation,
#       meta freezing)
#   (b) F1: per-patient slot validator -- synthetic dead-worker shapes and
#       the REAL preview fixture (38 healthy 1319-dim slots + the 2
#       genuine try-error objects left by SIGINTed mclapply workers)
#   (c) F2: a REAL doMC run (dynamic dispatch, cores=2) is VALUE-identical
#       to the sequential pinned run -- the scheduling-independence claim
#       (BM_gaussian consumes no R RNG stream) verified end to end
#   (d) ppmon=1: checkpoint + progress lines, artifacts unchanged, and
#       resume (deleted + corrupted checkpoints recompute only the missing
#       slots, outputs identical, happy path writes no raw dump)
#   (e) interim: read-only analysis on the completed checkpoints --
#       outputs under results/interim/ with the INTERIM label, k clamped
#       to the finished subset, final root-level artifacts byte-identical
#   (f) O25: a degenerate bpg (all plogis-mapped edges within ~1e-5 of
#       0.5, the epu25p389 TXHQ11A0163 shape) makes BM_gaussian throw an
#       internal get1index error; the guarded task body leaves the slot
#       empty, F1 drops the patient with a NOTE + raw dump, and the run
#       COMPLETES on the remaining patients (before O25 the error
#       aborted the whole foreach after all other slots had finished)
#   (g) O26: a single-data-type cohort (humannrelab-only, the epu25p389
#       shape) runs to completion: SNFtool::SNF is undefined for one view
#       (divides by LW-1 = 0 -> all-NaN fused matrix -> eigen abort), so
#       SNF applies the package's own per-view pipeline (normalize +
#       symmetrize + dominateset) to the single view, with a NOTE; the
#       LRA types map fell to NA for non-trio names ("unknown type NA"),
#       so the view now follows the preprocess contract (non-rnaseq =
#       gaussian) with a NOTE
#   (h) O26c: a time=0 DEATH (an event at the minimum time) makes the
#       Firth fit infeasible (coxphf diverges: "NA/NaN/Inf in foreign
#       function call" -> every k model aborts -> 0 stats rows).  The
#       SNF fit set excludes only the t=0 death(s) with a NOTE naming
#       them (O13's time=0 CENSORED patients are kept; the network and
#       cluster CSVs are untouched)
# ---------------------------------------------------------------------------

## -- scratch-case builder (pattern: test-10's clustfor scratch) ----------
SCRATCH_BASE <- "step4robust_scratch"

vilon_robust_scratch <- function(case_cd, name, config_lines, root = REPO) {
  cd <- file.path(case_cd, paste0(SCRATCH_BASE, "_", name))
  unlink(cd, recursive = TRUE)
  dir.create(cd)
  for (f in c("bpgs", "data", "vilon_common.R",
              "rnaseq.meth.cnvsnp.T.comPatients.THCA.rda"))
    file.copy(file.path(case_cd, f), cd, recursive = TRUE)
  file.symlink(file.path(root, "literature"), file.path(cd, "literature"))
  file.symlink(file.path(root, "LRAcluster", "R"), file.path(cd, "R"))
  writeLines(config_lines, file.path(cd, "config.txt"))
  vilon_make_meta(cd, "thca_toy_8x500.rda", "rnaseq.meth.cnvsnp", root)
  invisible(cd)
}

## pinned (sequential backend + fixed seed, via the [PIN] patch) step4
run_step4_pinned <- function(cd, root = REPO) {
  p <- patch_script("step4_ViLoN.R", cd, root)
  st <- run_cmd(cd, paste0("Rscript ", shq(p), " > step4vilon.out"),
                file.path(cd, "step4vilon.err"),
                extra_env = vilon_ver_env(root))
  if (st != 0) {
    cat(readLines(file.path(cd, "step4vilon.err"), warn = FALSE), sep = "\n")
    stop("pinned step4 failed (status ", st, ")")
  }
  invisible(readLines(file.path(cd, "step4vilon.out"), warn = FALSE))
}

## UNpatched step4 (the real backend; the F2 doMC test + the interim pass)
run_step4_raw <- function(cd, root = REPO, extra_env = NULL) {
  st <- run_cmd(cd, paste0("Rscript ", shq(file.path(root, "step4_ViLoN.R")),
                           " > step4vilon.out"),
                file.path(cd, "step4vilon.err"),
                extra_env = c(extra_env, vilon_ver_env(root)))
  if (st != 0) {
    cat(readLines(file.path(cd, "step4vilon.err"), warn = FALSE), sep = "\n")
    stop("step4 failed (status ", st, ")")
  }
  invisible(readLines(file.path(cd, "step4vilon.out"), warn = FALSE))
}

## sample IDs of a step4 ViLoN cluster CSV (row.names=TRUE -> the empty
## first header cell lifts the patient IDs into the ROWNAMES)
robust_clust_samples <- function(f) {
  d <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  if ("sample" %in% colnames(d)) d$sample else rownames(d)
}

## patient IDs from the case bpg file names (prefix/suffix stripping: no
## dot-parsing, so it is safe for dotted IDs as well)
robust_bpg_ids <- function(cd) {
  rnk <- list.files(file.path(cd, "bpgs"),
                    pattern = "^THCA\\.rnaseq\\..*\\.bpg$")
  ids <- sub("\\.prior01\\.bpg$", "", rnk)
  sub("^THCA\\.rnaseq\\.[^.]+\\.", "", ids)
}

## the bpg column count of a scratch case (the comm vector length)
robust_ncol_bpg <- function(cd) {
  f <- list.files(file.path(cd, "bpgs"), pattern = "\\.bpg$", full.names = TRUE)
  ncol(read.table(f[1], header = FALSE, nrows = 2))
}

test_that("ppmon config contract (default, validation, freezing)", {
  cfg <- vilon_config_defaults()
  expect_equal(cfg$ppmon, "0", label = "default is the frozen behavior")

  ## known key: parses without the unknown-key warning
  tf <- tempfile("vilon_ppmon_"); dir.create(tf)
  on.exit(unlink(tf, recursive = TRUE))
  writeLines("ppmon\t1", file.path(tf, "config.txt"))
  expect_no_warning(cfgT <- vilon_read_config(file.path(tf, "config.txt")))
  expect_equal(as.character(cfgT$ppmon), "1", label = "ppmon is a known key")

  ## the validator accepts exactly 0/1 (step1 fail-fast + step4 consume)
  expect_equal(vilon_check_choice("ppmon", "0", c("0", "1")), "0")
  expect_equal(vilon_check_choice("ppmon", "1", c("0", "1")), "1")
  expect_error(vilon_check_choice("ppmon", "2", c("0", "1")),
               label = "unknown value is a hard error")

  ## the case meta carries the frozen default (step1 freezes the config)
  cd <- vilon_ensure_case(CASE_A, FIX3, "rnaseq.meth.cnvsnp", "extract")
  e <- new.env()
  load(file.path(cd, "meta.T.comPatients.THCA.rda"), envir = e)
  expect_equal(as.character(e$cfgTable$ppmon), "0",
               label = "meta freezes the default ppmon")
})

test_that("F1: the slot validator accepts healthy slots, rejects dead-worker shapes", {
  ## synthetic shapes (5-dim stand-in for the 1319-dim comm vector)
  expect_false(vilon_pp_slot_bad(list(p = 1:5), 5), label = "healthy slot")
  expect_true(vilon_pp_slot_bad(list(p = 1:4), 5), label = "wrong length")
  expect_true(vilon_pp_slot_bad(list(p = c(1, NA, 3)), 3), label = "NA value")
  expect_true(vilon_pp_slot_bad(list(p = 1:5, q = 1:5), 5),
              label = "2-element slot")
  expect_true(vilon_pp_slot_bad(try(stop("fatal error in wrapper code")), 5),
              label = "try-error (the mclapply dead-wrapper marker)")
  expect_true(vilon_pp_slot_bad(NULL, 5), label = "NULL (SIGKILL slot)")

  ## the filter keeps the healthy slots and names the dropped patients
  slots <- list(list(A = 1:5), try(stop("boom")), NULL, list(D = 1:5))
  f <- vilon_pp_slots_filter(slots, c("A", "B", "C", "D"), 5)
  expect_equal(length(f$slots), 2, label = "2 kept")
  expect_equal(f$badIds, c("B", "C"), label = "the 2 dead workers named")

  ## REAL-WORLD fixture: the 40-patient preview run lost 2 workers to a
  ## SIGINT experiment; the fixture holds their exact slot shapes in
  ## production form (38 healthy 1319-dim slots + 2 try-error objects)
  x <- readRDS(file.path(REPO, "tests", "fixtures", "pp40_ppClust.rds"))
  patIds <- paste0("pat", seq_along(x))
  f <- vilon_pp_slots_filter(x, patIds, 1319)
  expect_equal(length(f$slots), 38, label = "38 of 40 slots healthy")
  expect_equal(f$badIds, c("pat27", "pat30"),
               label = "exactly the 2 SIGINTed workers")
})

test_that("F2: a real doMC run is value-identical to the sequential pinned run", {
  cd <- ensure_a("step4vilon")
  sc <- vilon_robust_scratch(cd, "domc", c("cores\t2"))
  out <- run_step4_raw(sc)
  expect_true(any(grepl("Using 2 cores", out)), label = "doMC(2) active")
  expect_true(any(grepl("Patients with bpgs in all 3 data types: 8", out)))

  ## the per-patient results are scheduling-independent (BM_gaussian
  ## consumes no R RNG stream), so every artifact value matches the
  ## sequential pinned run exactly (kmin=2..kmax=9 clamped to 2:7)
  for (k in 2:7) {
    f <- sprintf("results/integrated_stratification_ViLoN.%d.clusters.csv", k)
    expect_equal(robust_clust_samples(file.path(sc, f)),
                 robust_clust_samples(file.path(cd, f)),
                 label = paste0("ViLoN k=", k, " cluster CSV identical"))
  }
  a <- new.env()
  load(file.path(sc, "THCA_rnaseq.meth.cnvsnp-int.ViLoN.Rda"), envir = a)
  b <- new.env()
  load(file.path(cd, "THCA_rnaseq.meth.cnvsnp-int.ViLoN.Rda"), envir = b)
  expect_identical(a$stats, b$stats, label = "ViLoN stats rda identical")
})

test_that("ppmon=1: checkpoints + progress, resume recovers, happy path writes nothing extra", {
  cd <- ensure_a("step4vilon")
  sc <- vilon_robust_scratch(cd, "ppmon1", c("ppmon\t1", "cores\t8"))

  ## -- full run: 3 types x 8 patients = 24 checkpoint files + 24 done
  ##    lines; artifacts identical to the ppmon=0 pinned run --
  out <- run_step4_pinned(sc)
  expect_true(any(grepl("STEP4 pp resume \\(rnaseq\\): 0 of 8", out)),
              label = "fresh run: nothing to resume")
  expect_equal(length(grep("STEP4 pp .*: done", out)), 24,
               label = "one done line per patient per type")
  for (t in c("rnaseq", "meth", "cnvsnp")) {
    ck <- list.files(file.path(sc, "results", paste0("ppClust_", t)),
                     pattern = "\\.pp\\.rds$")
    expect_equal(length(ck), 8, label = paste0(t, ": 8 checkpoints"))
  }
  for (k in 2:7) {
    f <- sprintf("results/integrated_stratification_ViLoN.%d.clusters.csv", k)
    expect_equal(robust_clust_samples(file.path(sc, f)),
                 robust_clust_samples(file.path(cd, f)),
                 label = paste0("ViLoN k=", k, " cluster CSV identical"))
  }
  a <- new.env()
  load(file.path(sc, "THCA_rnaseq.meth.cnvsnp-int.ViLoN.Rda"), envir = a)
  b <- new.env()
  load(file.path(cd, "THCA_rnaseq.meth.cnvsnp-int.ViLoN.Rda"), envir = b)
  expect_identical(a$stats, b$stats, label = "stats rda identical (ppmon 0/1)")
  expect_false(file.exists(file.path(sc, "results",
                                     "step4_ppClust_rnaseq.raw.rds")),
               label = "no dead-worker raw dump on the happy path")

  ## -- simulate lost checkpoints: 2 patients deleted in ALL 3 types, 1
  ##    more corrupted (a worker killed mid saveRDS) in rnaseq --
  ids <- robust_bpg_ids(sc)
  pick2 <- ids[c(2, 5)]
  pickCorrupt <- ids[7]
  nBpg <- robust_ncol_bpg(sc)
  for (t in c("rnaseq", "meth", "cnvsnp")) {
    for (id in pick2) {
      f <- list.files(file.path(sc, "results", paste0("ppClust_", t)),
                      paste0("\\.", id, "\\.prior01\\.pp\\.rds$"))
      expect_equal(length(f), 1, label = "checkpoint found")
      file.remove(file.path(sc, "results", paste0("ppClust_", t), f))
    }
  }
  fc <- list.files(file.path(sc, "results", "ppClust_rnaseq"),
                   paste0("\\.", pickCorrupt, "\\.prior01\\.pp\\.rds$"))
  expect_equal(length(fc), 1)
  writeLines("garbage", file.path(sc, "results", "ppClust_rnaseq", fc))

  ## -- resume run: only the 3 missing rnaseq slots + 2 per other type
  ##    recompute (7 done lines); outputs identical to the full run --
  out2 <- run_step4_pinned(sc)
  expect_true(any(grepl("STEP4 pp resume \\(rnaseq\\): 5 of 8", out2)),
              label = "rnaseq: 2 deleted + 1 corrupted recomputed")
  expect_true(any(grepl("STEP4 pp resume \\(meth\\): 6 of 8", out2)))
  expect_true(any(grepl("STEP4 pp resume \\(cnvsnp\\): 6 of 8", out2)))
  expect_equal(length(grep("STEP4 pp .*: done", out2)), 7,
               label = "exactly the missing slots recomputed")
  for (k in 2:7) {
    f <- sprintf("results/integrated_stratification_ViLoN.%d.clusters.csv", k)
    expect_equal(robust_clust_samples(file.path(sc, f)),
                 robust_clust_samples(file.path(cd, f)),
                 label = paste0("ViLoN k=", k, " identical after resume"))
  }
  a2 <- new.env()
  load(file.path(sc, "THCA_rnaseq.meth.cnvsnp-int.ViLoN.Rda"), envir = a2)
  expect_identical(a2$stats, b$stats, label = "stats identical after resume")
  ## the corrupted checkpoint was rewritten as a valid one
  z <- readRDS(file.path(sc, "results", "ppClust_rnaseq", fc))
  expect_false(vilon_pp_slot_bad(stats::setNames(list(z$comm), z$p1), nBpg),
               label = "corrupted checkpoint re-validated")
  ## the happy-path raw dump still absent
  expect_false(file.exists(file.path(sc, "results",
                                     "step4_ppClust_rnaseq.raw.rds")))
})

test_that("interim: read-only analysis on completed checkpoints, finals untouched", {
  cd <- ensure_a("step4vilon")
  sc <- vilon_robust_scratch(cd, "interim", c("ppmon\t1", "cores\t8"))
  run_step4_pinned(sc) ## full run: 8 checkpoints per type

  ids <- robust_bpg_ids(sc)
  id1 <- ids[3]
  ## snapshot the FINAL (root-level) artifacts
  rootArt <- c(list.files(sc, pattern = "^vilon\\.clusters\\.[0-9]+\\.Rda$"),
               "THCA_rnaseq.meth.cnvsnp-int.ViLoN.Rda")
  md5before <- vapply(rootArt, function(f)
      as.character(tools::md5sum(file.path(sc, f))), character(1))

  ## drop one patient's checkpoints in all 3 types (a patient that never
  ## finished -- the interim pass must analyze the 7 that did)
  for (t in c("rnaseq", "meth", "cnvsnp")) {
    f <- list.files(file.path(sc, "results", paste0("ppClust_", t)),
                    paste0("\\.", id1, "\\.prior01\\.pp\\.rds$"))
    expect_equal(length(f), 1)
    file.remove(file.path(sc, "results", paste0("ppClust_", t), f))
  }

  outi <- run_step4_raw(sc, extra_env = c(VILON_STEP4_INTERIM = "1"))
  expect_true(any(grepl("INTERIM ANALYSIS: 7 of 8", outi)),
              label = "the provisional banner")
  expect_true(any(grepl("\\[INTERIM: provisional\\]", outi)))

  ## cluster CSVs: 7 rows each, under results/interim/, k clamped to 2:6
  ## (n-1 for the 7-patient network); no k=7 file
  for (k in 2:6) {
    f <- file.path(sc, "results", "interim",
                   sprintf("integrated_stratification_ViLoN.%d.clusters.csv", k))
    expect_true(file.exists(f), label = paste0("k=", k, " interim CSV"))
    expect_equal(nrow(read.csv(f, check.names = FALSE,
                               stringsAsFactors = FALSE)), 7)
  }
  expect_false(file.exists(file.path(sc, "results", "interim",
                    "integrated_stratification_ViLoN.7.clusters.csv")))

  ## stats: the INTERIM label column + fullSize = the finished count
  st <- new.env()
  load(file.path(sc, "results", "interim",
                 "THCA_rnaseq.meth.cnvsnp-int.ViLoN.Rda"), envir = st)
  expect_true("runStatus" %in% colnames(st$stats),
              label = "the 'not the final result' indicator")
  if (nrow(st$stats) > 0)
    expect_true(all(grepl("^INTERIM: provisional on 7 of 8",
                          st$stats$runStatus)))
  expect_true(nrow(st$stats) == 0 || all(st$stats$fullSize == 7))

  ## KM rda under the interim dir: the 7 finished patients (the toy is
  ## all-censored -> 0 events -> cox skipped, dat still written)
  ee <- new.env()
  load(file.path(sc, "results", "interim", "vilon.clusters.2.Rda"), envir = ee)
  expect_equal(nrow(ee$dat), 7, label = "interim KM rda = 7 finished")

  ## the final root-level artifacts are byte-identical to before
  md5after <- vapply(rootArt, function(f)
      as.character(tools::md5sum(file.path(sc, f))), character(1))
  expect_identical(md5after, md5before, label = "final artifacts untouched")

  ## read-only: the checkpoint set is unchanged (7 per type), no raw dump
  for (t in c("rnaseq", "meth", "cnvsnp"))
    expect_equal(length(list.files(file.path(sc, "results",
                                           paste0("ppClust_", t)),
                                   pattern = "\\.pp\\.rds$")), 7)
  expect_false(file.exists(file.path(sc, "results",
                                     "step4_ppClust_rnaseq.raw.rds")))
})

test_that("O25: vilon_pp_bm_selopt selects the ICL-best k, or 0 on unusable results", {
  Z <- function(n = 4) matrix(sample(0:1, n * 2, TRUE), nrow = n)
  ok <- list(ICL = c(1, 3, 2),
             memberships = list(list(Z = Z()), list(Z = Z()), list(Z = Z())))
  expect_equal(vilon_pp_bm_selopt(ok), 2L, label = "the ICL-best index")
  expect_equal(vilon_pp_bm_selopt(NULL), 0L, label = "NULL result (BM error)")
  expect_equal(vilon_pp_bm_selopt(list(ICL = NULL)), 0L, label = "NULL ICL")
  expect_equal(vilon_pp_bm_selopt(list(ICL = c(NA, NA, NA))), 0L,
               label = "all-NA ICL (the epu25p389 task-146 shape)")
  expect_equal(vilon_pp_bm_selopt(
                   list(ICL = c(NA, 2, NA),
                        memberships = list(list(Z = Z()), list(Z = Z())))),
               2L, label = "partial NAs: the finite max wins")
  expect_equal(vilon_pp_bm_selopt(list(ICL = c(1, 3), memberships = NULL)),
               0L, label = "NULL memberships")
  expect_equal(vilon_pp_bm_selopt(
                   list(ICL = c(1, 3), memberships = list(list(Z = Z())))),
               0L, label = "memberships shorter than the selection")
  expect_equal(vilon_pp_bm_selopt(
                   list(ICL = c(1, 3),
                        memberships = list(list(Z = Z()), NULL))),
               0L, label = "NULL entry at the selected k")
})

test_that("O25: a degenerate bpg leaves an empty slot; F1 drops the patient, run completes", {
  cd <- ensure_a("step4vilon")
  sc <- vilon_robust_scratch(cd, "o25bad", c("ppmon\t1", "cores\t8"))

  ## scale one patient's bpg (all 3 types) by 1e-4: every plogis-mapped
  ## edge lands within ~1e-7 of 0.5 (absent edges exactly 0.5) -- the
  ## constant-matrix degeneracy of epu25p389 patient TXHQ11A0163,
  ## reproduced on the toy: BM_gaussian throws the internal get1index
  ## error in <1 s at every k
  ids <- robust_bpg_ids(sc)
  badId <- ids[4]
  nbpgs <- list.files(file.path(sc, "bpgs"),
                      paste0("\\.", badId, "\\.prior01\\.bpg$"))
  expect_equal(length(nbpgs), 3, label = "the patient has a bpg per type")
  for (f in nbpgs) {
    fp <- file.path(sc, "bpgs", f)
    m <- as.matrix(read.table(fp, sep = "\t", header = FALSE, fill = TRUE,
                              stringsAsFactors = FALSE))
    write.table(m * 1e-4, fp, sep = "\t", quote = FALSE,
                row.names = FALSE, col.names = FALSE)
  }

  ## -- full run: COMPLETES (no abort), 21 done + 3 BAD-SLOT (the degenerate
  ##    patient fails in all 3 types), an F1 NOTE per type naming the
  ##    patient, raw dumps, a 7-patient network --
  out <- run_step4_pinned(sc)
  expect_equal(length(grep("STEP4 pp .*: done", out)), 21,
               label = "21 of 24 slots done (the bad patient fails in 3 types)")
  expect_equal(length(grep("STEP4 pp .*: BAD-SLOT", out)), 3,
               label = "one BAD-SLOT line per type")
  expect_true(any(grepl("STEP4 pp .*: BAD-SLOT", out)),
              label = "the BAD-SLOT line")
  expect_true(any(grepl("get1index", out)),
              label = "the blockmodels error quoted in the BAD-SLOT line")
  expect_true(any(grepl("NOTE: 1 per-patient slot\\(s\\) of type 'rnaseq' unusable",
                        out)), label = "the F1 NOTE for the bad type")
  expect_true(any(grepl(paste0(badId, " \\(raw slots in"), out)),
              label = "the bad patient named in the NOTE")
  for (t in c("rnaseq", "meth", "cnvsnp")) {
    expect_true(file.exists(file.path(sc, "results",
                          paste0("step4_ppClust_", t, ".raw.rds"))),
                label = paste0(t, ": the raw dump is written"))
    ck <- list.files(file.path(sc, "results", paste0("ppClust_", t)),
                     pattern = "\\.pp\\.rds$")
    expect_equal(length(ck), 7,
                 label = paste0(t, ": no checkpoint for the bad slot"))
  }
  ## 7 patients -> the k range clamps to 2:6 (the interim-test shape)
  for (k in 2:6) {
    f <- file.path(sc, "results",
                   sprintf("integrated_stratification_ViLoN.%d.clusters.csv", k))
    expect_equal(nrow(read.csv(f, check.names = FALSE,
                               stringsAsFactors = FALSE)), 7,
                 label = paste0("k=", k, ": the 7-patient network"))
  }
  expect_false(file.exists(file.path(
      sc, "results", "integrated_stratification_ViLoN.7.clusters.csv")))
  st <- new.env()
  load(file.path(sc, "THCA_rnaseq.meth.cnvsnp-int.ViLoN.Rda"), envir = st)
  expect_true(nrow(st$stats) == 0 || all(st$stats$fullSize == 7),
              label = "stats describe the 7-patient network")

  ## -- resume: the bad patient has no checkpoint, so it recomputes (fast)
  ##    and fails the same way; the 7 good slots resume; outputs identical
  out2 <- run_step4_pinned(sc)
  expect_true(any(grepl("STEP4 pp resume \\(rnaseq\\): 7 of 8", out2)),
              label = "the 7 good slots resume")
  expect_equal(length(grep("STEP4 pp .*: done", out2)), 0,
               label = "no healthy slot recomputed")
  expect_true(any(grepl("STEP4 pp .*: BAD-SLOT", out2)),
              label = "the degenerate patient fails identically on resume")
  a <- new.env()
  load(file.path(sc, "THCA_rnaseq.meth.cnvsnp-int.ViLoN.Rda"), envir = a)
  expect_identical(a$stats, st$stats, label = "stats identical after resume")
})

test_that("O26: a single-data-type cohort (humannrelab-only) runs SNF and LRA to completion", {
  cd <- ensure_a("step4vilon")
  sc <- vilon_robust_scratch(cd, "o26single", c("ppmon\t0", "cores\t8"))

  ## the epu25p389 shape: ONE data type with a name outside the frozen
  ## trio.  Rename the fixture's rnaseqT to humannrelabT in the combined
  ## rda and rebuild the meta with the single type token (vilon_make_meta
  ## validates the token against the fixture's <type>T objects, so the
  ## single-type meta is built by hand here -- same contract: nData,
  ## dataTypes, dataTypesVoom, cfgTable; dataTypesVoom is 0 for the
  ## non-rnaseq name).
  fx <- new.env()
  load(file.path(REPO, "tests", "fixtures", "thca_toy_8x500.rda"),
       envir = fx)
  humannrelabT <- fx$rnaseqT
  clinicalData <- fx$clinicalData
  save(humannrelabT, clinicalData,
       file = file.path(sc, "humannrelab.T.comPatients.THCA.rda"))
  unlink(file.path(sc, "rnaseq.meth.cnvsnp.T.comPatients.THCA.rda"))
  cfgTable <- vilon_read_config(file.path(sc, "config.txt"))
  cfgTable[["clinical"]] <- TRUE
  nData <- 1
  dataTypes <- "humannrelab"
  dataTypesVoom <- c(humannrelab = 0)
  save(nData, dataTypes, dataTypesVoom, cfgTable,
       file = file.path(sc, "meta.T.comPatients.THCA.rda"))

  ## -- SNF: before O26, SNFtool::SNF with one view divides by
  ##    (LW - 1) = 0 and the fused matrix is all-NaN off the diagonal,
  ##    so spectralClustering's eigen() aborted the whole stage.  Now:
  ##    the single-view reduction (the view's own K-NN similarity graph,
  ##    normalized as SNF normalizes each view) with an explicit NOTE.
  vilon_run_step4_snf(sc, REPO)
  out <- readLines(file.path(sc, "step4snf.out"), warn = FALSE)
  expect_true(any(grepl("NOTE: single data type \\('humannrelab'\\): SNF fusion needs >= 2 views",
                        out)),
              label = "the single-view NOTE")
  expect_true(any(grepl("Step 4 - SNF stratification - done", out)),
              label = "the SNF done line")
  ## 8 patients -> the k range clamps to 2:7
  for (k in 2:7) {
    f <- file.path(sc, "results",
                   sprintf("integrated_stratification_SNF.%d.clusters.csv", k))
    d <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
    expect_equal(nrow(d), 8, label = paste0("k=", k, ": all 8 patients"))
    expect_true(all(d$int %in% 1:k),
                label = paste0("k=", k, ": labels in range"))
    expect_true(file.exists(file.path(sc, paste0("snf.clusters.", k, ".Rda"))),
                label = paste0("k=", k, ": the KM rda"))
  }
  expect_false(file.exists(file.path(sc, "results",
      "integrated_stratification_SNF.8.clusters.csv")))
  st <- new.env()
  load(file.path(sc, "THCA_humannrelab-int.SNF.Rda"), envir = st)
  if (nrow(st$stats) > 0)
    expect_true(all(st$stats$met == "SNF"), label = "the stats method tag")

  ## -- LRA: before O26 the types map fell to NA for the non-trio name
  ##    and LRAcluster() stopped with "unknown type NA".  Now: the view
  ##    follows the preprocess contract (non-rnaseq = gaussian) with a
  ##    NOTE naming the type.
  vilon_run_step4_lra(sc, REPO)
  out <- readLines(file.path(sc, "step4lra.out"), warn = FALSE)
  expect_true(any(grepl("NOTE: LRAcluster view for type\\(s\\) 'humannrelab' = gaussian",
                        out)),
              label = "the gaussian-view NOTE")
  expect_true(any(grepl("Step 4 - LRAcluster stratification - done", out)),
              label = "the LRA done line")
  for (k in 2:7) {
    f <- file.path(sc, "results",
                   sprintf("integrated_stratification_LRA.%d.clusters.csv", k))
    d <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
    expect_equal(nrow(d), 8, label = paste0("k=", k, ": all 8 patients"))
    expect_true(all(d$int %in% 1:k),
                label = paste0("k=", k, ": labels in range"))
    expect_true(file.exists(file.path(sc, paste0("lra.clusters.", k, ".Rda"))),
                label = paste0("k=", k, ": the KM rda"))
  }
  st <- new.env()
  load(file.path(sc, "THCA_humannrelab-int.LRAcluster.Rda"), envir = st)
  if (nrow(st$stats) > 0)
    expect_true(all(st$stats$met == "LRAcluster"),
                label = "the stats method tag")
})

test_that("O26c: a time=0 death is excluded from the SNF fit set with a NOTE", {
  ## epu25p389: 2 patients die at time 0 (daystodeath = 0).  An event at
  ## the minimum time makes coxphf's Firth update diverge ("NA/NaN/Inf in
  ## foreign function call"), so EVERY k model aborts and the stage ends
  ## with zero stats rows (the pre-O26c behavior on the 308 fit set).
  ## O13 deliberately keeps time=0 CENSORED patients, and they stay --
  ## only the infeasible t=0 death is dropped from the fit set, with a
  ## NOTE naming it.  The patient stays in the network and the CSVs.
  cd <- ensure_a("step4vilon")
  sc <- vilon_robust_scratch(cd, "o26t0death", c("ppmon\t0", "cores\t8"))

  fx <- new.env()
  load(file.path(REPO, "tests", "fixtures", "thca_toy_8x500.rda"),
       envir = fx)
  humannrelabT <- fx$rnaseqT
  clinicalData <- fx$clinicalData
  ## 3 deaths with time > 0 + 1 death AT time 0 (the infeasible one).
  ## The fixture, like the production rda, carries REAL NAs for the
  ## missing column: an empty string would survive is.na() and the
  ## patient would be dropped by the frozen !is.na(time) filter instead
  ## of the O26c one.
  for (p in c("TCGA-BJ-A0Z2", "TCGA-BJ-A0Z3", "TCGA-BJ-A0Z5", "TCGA-BJ-A0Z9")) {
    clinicalData[p, "vitalstatus"] <- "1"
    clinicalData[p, "daystolastfollowup"] <- NA
  }
  clinicalData["TCGA-BJ-A0Z2", "daystodeath"] <- "300"
  clinicalData["TCGA-BJ-A0Z3", "daystodeath"] <- "500"
  clinicalData["TCGA-BJ-A0Z5", "daystodeath"] <- "400"
  clinicalData["TCGA-BJ-A0Z9", "daystodeath"] <- "0"
  save(humannrelabT, clinicalData,
       file = file.path(sc, "humannrelab.T.comPatients.THCA.rda"))
  unlink(file.path(sc, "rnaseq.meth.cnvsnp.T.comPatients.THCA.rda"))
  cfgTable <- vilon_read_config(file.path(sc, "config.txt"))
  cfgTable[["clinical"]] <- TRUE
  nData <- 1
  dataTypes <- "humannrelab"
  dataTypesVoom <- c(humannrelab = 0)
  save(nData, dataTypes, dataTypesVoom, cfgTable,
       file = file.path(sc, "meta.T.comPatients.THCA.rda"))

  vilon_run_step4_snf(sc, REPO)
  out <- readLines(file.path(sc, "step4snf.out"), warn = FALSE)
  expect_true(any(grepl("NOTE: SNF survival fit set excludes 1 time=0 death",
                        out)),
              label = "the t=0-death NOTE")
  expect_true(any(grepl("TCGA-BJ-A0Z9", out)),
              label = "the NOTE names the patient")
  expect_true(any(grepl("Step 4 - SNF stratification - done", out)),
              label = "the SNF done line")
  ## pre-O26c: every cox fit aborted (t=0 event) -> zero stats rows
  st <- new.env()
  load(file.path(sc, "THCA_humannrelab-int.SNF.Rda"), envir = st)
  expect_true(nrow(st$stats) >= 1,
              label = "cox runs on the remaining events (pre-O26c: 0 rows)")
  expect_true(all(st$stats$met == "SNF"), label = "the stats method tag")
  ## the t=0 death stays in the network/CSVs but out of the fit set
  lab <- read.csv(file.path(sc, "results",
                 "integrated_stratification_SNF.2.clusters.csv"),
                  check.names = FALSE, stringsAsFactors = FALSE)
  expect_true("TCGA-BJ-A0Z9" %in% lab$sample,
              label = "still in the cluster CSV")
  d <- new.env()
  load(file.path(sc, "snf.clusters.2.Rda"), envir = d)
  expect_equal(nrow(d$dat), 7, label = "fit set is 8 minus the t=0 death")
  expect_false("TCGA-BJ-A0Z9" %in% rownames(d$dat),
               label = "the t=0 death is out of the fit set")
})
