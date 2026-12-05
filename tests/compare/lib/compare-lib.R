# ---------------------------------------------------------------------------
# ViLoN compare harness -- core library
# ---------------------------------------------------------------------------
# Runs the same pipeline cases through frozen snapshots of the source
# versions (versions/main = standalone, versions/online = web server) -- and,
# once it exists, the merged code at the repo root (version "merged") -- and
# compares their outputs step by step.
#
# Design:
#  * A "case" is a fixture input (see tests/fixtures/) plus a set of expected
#    outcomes per version (ok / fail / skip).  Cases exercise the paths where
#    the versions differ: 3 data types, 2 data types, no clinical data.
#  * "materialize" builds a scratch dir per (case, version) that mirrors the
#    layout THAT VERSION expects (main: tmp/THCA/intermediate_files/...,
#    online: flat ./ with config.txt + meta rda), so each frozen script runs
#    unmodified apart from determinism pinning.
#  * Pinning (no scientific change):
#      - registerDoMC(...)  -> invisible(NULL)   (sequential %dopar%)
#      - set.seed(SEED) before source()          (one seed, deterministic
#                                                 stream with sequential
#                                                 execution + single-thread
#                                                 BLAS)
#    This needs no text anchors beyond the registerDoMC call, so it survives
#    refactors that the old per-block [PIN] patching could not.
#  * Outputs are collected into normalized objects (ranked lists, BPGs, stats
#    tables, cluster assignments, figures) and compared pairwise.
#  * Every step run is memoized by an input hash (snapshot manifest + fixture
#    + case + seed + R version), so re-runs after edits re-execute only what
#    changed.  Force with force = TRUE.
# ---------------------------------------------------------------------------

CMP_SEED <- 20261124L
## step1 exists only for "merged" (the frozen versions receive their data
## as materialized rdas); for main/online the step1 runner reports "skip"
CMP_STEPS <- c("step1", "step2", "step3", "step4a", "step4b", "step4c",
               "step5")

`%||%` <- function(a, b)
  if (is.null(a) || (length(a) == 1 && (is.na(a) || !nzchar(a)))) b else a

cmp_repo_root <- function() {
  r <- Sys.getenv("VILON_REPO_ROOT", "")
  if (nzchar(r)) return(normalizePath(r))
  d <- getwd()
  repeat {
    if (file.exists(file.path(d, "step2_normData.ViLoN.R"))) return(normalizePath(d))
    p <- dirname(d)
    if (identical(p, d)) stop("cannot locate ViLoN repo root; set VILON_REPO_ROOT")
    d <- p
  }
}

cmp_root <- function() file.path(cmp_repo_root(), "tests", "compare")

# single-threaded BLAS -> bitwise-reproducible numerics (exported as shell
# variables; base system() in R <= 4.3 has no env argument)
CMP_NUM_ENV <- c(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1",
                 MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1",
                 NUMEXPR_NUM_THREADS = "1")

## Pinned R library for the frozen step scripts: coxphf 1.13.1 (the version
## current at the 2023 production runs).  coxphf 1.13.4 (the installed
## 2026 release) indexes linear.predictors with as.numeric(rownames(data)),
## which errors on the scripts' barcode rownames ("NAs are not allowed in
## subscripted assignments", surfaced as a "NAs introduced by coercion"
## warning that options(warn=2) turns into an error) -- so 1.13.4 makes
## every cox fit a try-error in BOTH frozen versions.  1.13.1/1.13.3 have
## no such indexing.
CMP_RLIB <- Sys.getenv("VILON_CMP_RLIB",
                       "/bi/gap/scratch/dkreil/dot.local/share/opencode/vilon-rlib")
CMP_NUM_ENV <- c(CMP_NUM_ENV, R_LIBS_USER = CMP_RLIB)

cmp_run_cmd <- function(wd, cmd, err_file = NULL, extra_env = NULL) {
  envs <- c(CMP_NUM_ENV, if (!is.null(extra_env)) extra_env)
  ## NOTE: bare `VAR=value` assignments are NOT exported to child processes;
  ## they must be `export`ed or the Rscript/perl processes never see them
  ## (this silently voided the coxphf pin / BLAS pin / TEST_NONSIGNIF flag
  ## until fixed on 2026-12-04)
  prefix <- paste0("export ",
                   paste(paste0(names(envs), "=", unname(envs)), collapse = " "))
  full <- paste0(prefix, " && cd ", shQuote(wd), " && ", cmd)
  if (!is.null(err_file)) full <- paste0(full, " 2> ", shQuote(err_file))
  invisible(system(full, wait = TRUE))
}

cmp_md5_files <- function(paths) {
  missing <- paths[!file.exists(paths)]
  if (length(missing))
    stop("cmp_md5_files: missing file(s):\n  ", paste(missing, collapse = "\n  "))
  paste(vapply(paths, function(f) as.character(tools::md5sum(f)),
              character(1)), collapse = "")
}

# ---------------------------------------------------------------------------
# Versions
# ---------------------------------------------------------------------------
# Each version knows its frozen source dir and its layout id.  "merged" is the
# repo root itself -- it appears in the registry only once the merged scripts
# exist with the merged layout (config-driven roots); the compare entry point
# filters it out until then.
cmp_versions <- function(root = cmp_repo_root()) {
  v <- list(
    main = list(src = file.path(cmp_root(), "versions", "main"),
                layout = "main"),
    online = list(src = file.path(cmp_root(), "versions", "online"),
                  layout = "online"),
    merged = list(src = root, layout = "merged")
  )
  # keep only versions whose step2 script is actually present
  Filter(function(x) file.exists(file.path(x$src, "step2_normData.ViLoN.R")),
         v)
}

# ---------------------------------------------------------------------------
# Cases
# ---------------------------------------------------------------------------
cmp_cases <- function() {
  ## step2..step5 all ok; step1 is added per version in each expectation
  ## below (merged runs a real step1, main/online skip it)
  ok6 <- setNames(rep("ok", 6), CMP_STEPS[-1])
  ok7 <- c(step1 = "ok", ok6)        # merged: the full pipeline
  sk7 <- c(step1 = "skip", ok6)      # main/online: no step1 (materialized rda)
  ## The primary cases use thca_toy_24 (24 patients = all 16 deaths +
  ## first 8 alive; 500/480/420 features per type, deliberately unequal so
  ## online's LRAcluster sapply() returns a list): n=24 >= K+1=21 (the
  ## frozen scripts' SNF neighbour count) and >= 9 (their max cluster
  ## count), and 16 survival events keep the cox models non-degenerate.
  ## Both source versions run end-to-end on these cases.
  ##
  ## NOTE (characterized): the tiny case keeps the old 8-patient
  ## zero-event uniform-shape fixture.  There, EVERY step-4 variant of
  ## BOTH source versions crashes (root causes observed):
  ##  - step4a: final patient SBM loop (cns 2:9; main hard-coded, online
  ##            kmin:kmax) -> BM_gaussian(explore_min=max=9) on the 8x8
  ##            patient matrix -> blockmodelskmeans:
  ##            "precomputed$eigen$vectors[, 1:Q] : subscript out of bounds"
  ##  - step4b: affinityMatrix(Dist, K=20) -> "sortedColumns[, 1:K + 1] :
  ##            subscript out of bounds" (K=20 hard-coded in BOTH versions)
  ##  - step4c: main: kmeans(t(rlist$coordinate), 9) on 8 patients ->
  ##            "number of cluster centres must lie between 1 and nrow(x)".
  ##            online: earlier still, sapply over the identically-shaped
  ##            type matrices (8x500 each) returns a 3-D array and
  ##            LRAcluster() stops with "the input data must be a list!"
  ##            (latent online bug; production type dimensions differ).
  ##  - step5:  main: the step-4 rda outputs were never written (crashes
  ##            above) -> load() "cannot open the connection".
  ##            online (with clinical): loads the partial cluster rdas,
  ##            then crashes on the degenerate zero-event stats
  ##            ("strsplit(d$grSize, ...) : non-character argument" /
  ##            "d$id <- seq(NROW(d))" coercion) -- latent bug the merged
  ##            version must fix.
  ## Secondary zero-event symptom in all three step-4 scripts: coxphf warns
  ## "NAs introduced by coercion" which options(warn=2) converts to an
  ## error; the call is wrapped in try(), so it degrades the stats tables
  ## but does not by itself stop the scripts.
  ## The merged version is expected to be robust to n < kmax (clamp the
  ## cluster range), to K > n, and to zero events -- the tiny case is its
  ## acceptance test (expect merged = all ok).
  step45_fail <- c(step4a = "fail", step4b = "fail", step4c = "fail",
                   step5 = "fail")
  list(
    "3type" = list(
      fixture = "thca_toy_24.rda", drop = NULL,
      types = c("rnaseq", "meth", "cnvsnp"),
      has_clinical = TRUE,
      expect = list(main = sk7, online = sk7, merged = ok7)),
    "synsig" = list(
      fixture = "thca_toy_24.rda", drop = NULL,
      types = c("rnaseq", "meth", "cnvsnp"),
      has_clinical = TRUE,
      synsig_stats = TRUE,
      # Like 3type, but before online step5 the harness overwrites the
      # three stats rdas with one synthetic significant row per method
      # (cmp_inject_synsig_stats) so the online step5 result block --
      # table + KM curves (kmfor=best) + comparison.png -- EXECUTES
      # end-to-end.  No real fixture yet yields a significant online
      # model, so this is the only case that exercises that path
      # (cluster rdas, KM dat and figures are all REAL step-4 output).
      # Main is unaffected (real non-significant stats; TEST_NONSIGNIF
      # flag path).  Step4 stats comparisons involving online are
      # tagged expected-diff (synthetic overwrite).
      expect = list(main = sk7, online = sk7, merged = ok7)),
    "2type" = list(
      fixture = "thca_toy_24.rnaseq.cnvsnp.rda", drop = NULL,
      types = c("rnaseq", "cnvsnp"),
      has_clinical = TRUE,
      # main hard-codes 3 types + THCA: step2 rejects the input (documented
      # pre-refactor limitation; the merge fixes it); step3/step4a skip
      # (no upstream artifacts); the rest fail on the hard-coded filename
      expect = list(
        main   = c(step1 = "skip", step2 = "fail", step3 = "skip",
                   step4a = "skip", step4b = "fail", step4c = "fail",
                   step5 = "fail"),
        online = sk7,
        merged = ok7)),
    "noclin" = list(
      fixture = "thca_toy_24.rda", drop = "clinicalData",
      types = c("rnaseq", "meth", "cnvsnp"),
      has_clinical = FALSE,
      # main requires clinical data in every step 4/5 (fails at the
      # clinicalData lookup); online made clinical optional:
      # stratification still runs, step5 is a clean no-op
      expect = list(
        main   = c(step1 = "skip", step2 = "ok", step3 = "ok",
                   step4a = "fail", step4b = "fail", step4c = "fail",
                   step5 = "fail"),
        online = sk7,
        merged = ok7)),
    "tiny" = list(
      fixture = "thca_toy_8x500.rda", drop = NULL,
      types = c("rnaseq", "meth", "cnvsnp"),
      has_clinical = TRUE,
      # 8 patients, zero events, uniform shapes: every step-4 variant of
      # both source versions crashes (see NOTE above); the merged version
      # must run all steps cleanly (clamped cluster range, K <= n-1,
      # zero-event handling).  online step5 is ok: the step-4 crashes mean
      # no stats rda survives, so the (shimmed) "no significant model
      # found" no-op path runs cleanly instead of the frozen $-on-NA crash.
      expect = list(
        main   = c(step1 = "skip", step2 = "ok", step3 = "ok",
                   step45_fail),
        online = c(step1 = "skip", step2 = "ok", step3 = "ok",
                   step4a = "fail", step4b = "fail", step4c = "fail",
                   step5 = "ok"),
        merged = ok7))
  )
}

# ---------------------------------------------------------------------------
# Materialization
# ---------------------------------------------------------------------------
## Write a fixture matrix (a data type) or data.frame (clinical) as a
## merged step1 input CSV: the leading ID column carries an EMPTY header
## cell (step1 promotes it to row names), the data is written at full
## round-trip precision -- format(digits=17) round-trips doubles;
## write.table has no digits arg and its default 7 significant digits
## would perturb the deterministic step2/step3 comparisons -- and NAs
## become empty cells (step1 normalizes "" -> NA in character columns).
## quote=FALSE is safe: feature/sample IDs and the numeric strings carry
## no commas or quotes (probed on the fixtures).
cmp_write_input_csv <- function(m, f) {
  if (is.matrix(m)) {
    body <- format(m, digits = 17, scientific = FALSE)
  } else {
    body <- as.data.frame(m, stringsAsFactors = FALSE)
    body[] <- lapply(body, function(v)
      if (is.numeric(v)) format(v, digits = 17, scientific = FALSE)
      else as.character(v))
  }
  cm <- cbind(id = rownames(m), body)
  colnames(cm) <- c("", colnames(m))
  write.table(cm, file = f, sep = ",", quote = FALSE, row.names = FALSE,
              na = "")
}

# Build (or rebuild) the scratch dir for (case, version):
#   run/<case>/<version>/   -- layout of that version, seeded with the fixture
cmp_materialize <- function(case_id, case_spec, ver, cd) {
  fx <- file.path(cmp_repo_root(), "tests", "fixtures", case_spec$fixture)
  stopifnot(file.exists(fx))
  unlink(cd, recursive = TRUE)
  dir.create(cd, recursive = TRUE)
  can_main <- "THCA"; can_online <- "vilon.online"

  ## shared: annotation extracts + tools + literature (per-version copies)
  fxd <- file.path(cmp_repo_root(), "tests", "fixtures")
  dir.create(file.path(cd, "data"), showWarnings = FALSE)
  file.copy(file.path(fxd, "go_extract.tsv"),
            file.path(cd, "data", "c5.bp.v6.0.symbols.tsv"), overwrite = TRUE)
  file.copy(file.path(fxd, "kegg_extract.tsv"),
            file.path(cd, "data", "c2.cp.kegg.v6.0.symbols.tsv"), overwrite = TRUE)
  file.copy(file.path(fxd, "kegg_extract.ids"),
            file.path(cd, "data", "c2.cp.kegg.v6.0.symbols.ids"), overwrite = TRUE)
  dir.create(file.path(cd, "tools"), showWarnings = FALSE)
  file.symlink(file.path(ver$src, "tools", "genBPGs.pl"),
               file.path(cd, "tools", "genBPGs.pl"))
  file.symlink(file.path(ver$src, "literature"),
               file.path(cd, "literature"))
  dir.create(file.path(cd, "LRAcluster"), showWarnings = FALSE)
  file.symlink(file.path(ver$src, "LRAcluster", "R"),
               file.path(cd, "LRAcluster", "R"))

  ## load the fixture once (drop objects the case does not have)
  e <- new.env()
  load(fx, envir = e)
  if (!is.null(case_spec$drop)) rm(list = case_spec$drop, envir = e)

  if (ver$layout == "main") {
    ## main: tmp/THCA/intermediate_files/<dTypes>.T.comPatients.THCA.rda
    ## main indexes the loaded objects BY POSITION, so save the type
    ## matrices in case_spec$types order (matching its hard-coded
    ## dataTypes <- c("rnaseq","meth","cnvsnp") when all are present)
    dir.create(file.path(cd, "tmp", can_main, "intermediate_files"),
               recursive = TRUE)
    objs <- paste0(case_spec$types, "T")
    objs <- c(objs, if ("clinicalData" %in% ls(e)) "clinicalData" else NULL)
    save(list = objs, envir = e,
         file = file.path(cd, "tmp", can_main, "intermediate_files",
                          paste0(paste(case_spec$types, collapse = "."),
                                 ".T.comPatients.", can_main, ".rda")))
  } else if (ver$layout == "online") {
    ## online: flat ./; combined rda with <type>T objects, clinical as a
    ## data.frame with a leading 'sample' column (as its step1 read.csv
    ## would produce), plus the meta rda with cfgTable & friends.
    ##
    ## Sample-name contract: online's patient-ID parsing (last 3 dot-tokens
    ## of the bpg filename) and its dash->dot clinical re-keying only work
    ## when sample names are DOT-separated (its production CSVs were, e.g.
    ## "TCGA.BJ.A0YZ").  The fixture uses TCGA dash barcodes, so emulate the
    ## production input here: dashes -> dots in matrix colnames AND in the
    ## clinical sample column.  (main keeps the dash barcodes verbatim.)
    combined <- new.env()
    for (nm in ls(e)) {
      obj <- get(nm, envir = e)
      if (is.matrix(obj) && !is.null(colnames(obj)))
        colnames(obj) <- gsub("-", ".", colnames(obj))
      assign(nm, obj, envir = combined)
    }
    if ("clinicalData" %in% ls(combined)) {
      cl <- combined$clinicalData
      cl <- data.frame(sample = gsub("-", ".", rownames(cl)),
                       as.data.frame(cl, stringsAsFactors = FALSE),
                       row.names = gsub("-", ".", rownames(cl)))
      assign("clinicalData", cl, envir = combined)
    }
    save(list = ls(combined), envir = combined,
         file = file.path(cd,
           paste0(paste(case_spec$types, collapse = "."),
                  ".T.comPatients.", can_online, ".rda")))
    cfgTable <- data.frame(
      `online.kmin` = 2, `online.kmax` = 9, `online.pmodel` = 1,
      `online.ppairwise` = 0.05, `online.coxfor` = "all",
      `online.kmfor` = "best", `online.snf` = "snf", `online.lra` = "lra",
      `online.cores` = 8,
      `online.clinical` = case_spec$has_clinical,
      check.names = FALSE, stringsAsFactors = FALSE)
    dataTypes <- case_spec$types
    nData <- seq_along(dataTypes)
    dataTypesVoom <- setNames(
      as.integer(grepl("rna-?seq", dataTypes, ignore.case = TRUE)),
      dataTypes)
    save(cfgTable, dataTypes, nData, dataTypesVoom,
         file = file.path(cd, paste0("meta.T.comPatients.", can_online, ".rda")))
  } else if (ver$layout == "merged") {
    ## merged: working root = cd.  step1 reads the input CSVs
    ## (<can>.<type>.csv, an optional <can>.clinical.csv and config.txt)
    ## from the CWD, auto-derives can + data types from the file names,
    ## and writes the combined rda + meta rda back to the CWD;
    ## step2..step5 then run from the CWD (normalized/, bpgs/, results/).
    ##
    ## Sample-name contract: standalone CSVs carry DASH barcodes (the
    ## fixture's colnames/rownames verbatim); merged step4's
    ## align_clinical() re-keys dash<->dot only when needed (exact match
    ## here, no re-keying).  main also keeps dashes; only the online
    ## materialization is dotted (its last-3-dot-tokens parser).
    can <- "THCA"
    for (ty in case_spec$types)
      cmp_write_input_csv(get(paste0(ty, "T"), envir = e),
                          file.path(cd, paste0(can, ".", ty, ".csv")))
    if ("clinicalData" %in% ls(e)) {
      cl <- as.data.frame(e$clinicalData, stringsAsFactors = FALSE)
      cl <- cbind(sample = rownames(cl), cl)
      cmp_write_input_csv(cl, file.path(cd, paste0(can, ".clinical.csv")))
    }
    ## explicit config mirroring the online materialized cfg (merged key
    ## names, no 'online.' prefix).  pmodel=1 keeps the same lenient
    ## threshold; litbench stays at its default 'none' so the merged
    ## tables remain literature-free.
    writeLines(c(
      "kmin\t2", "kmax\t9",
      "pmodel\t1", "ppairwise\t0.05",
      "coxfor\tall", "kmfor\tbest",
      "litbench\tnone",
      "snf\tsnf", "lra\tlra",
      "cores\t8",
      "snf.K\t5", "snf.alpha\t0.5", "snf.T\t10"),
      file.path(cd, "config.txt"))
  } else {
    stop("cmp_materialize: unknown layout ", ver$layout)
  }

  writeLines(cmp_case_hash(case_id, case_spec, ver), file.path(cd, "CASE_HASH"))
  invisible(cd)
}

## hash of everything that feeds any step of this (case, version): source
## hash + fixture + case id + seed + R version + layout + pinned lib +
## materialize/patch/run-env generation.  Bump MAT_GEN whenever the
## MAIN/ONLINE materialize, the CMP_SHIM step4/step5 shims, or the
## cmp_run_cmd env prefix changes, to invalidate memoized case dirs
## silently holding stale inputs.  "merged" is the LIVE repo root, not a
## frozen snapshot, so its source hash is computed from the repo files
## themselves (MERGED_SRC_FILES) under its own generation tag; a stale
## static manifest would have masked in-repo edits from the memo.
MAT_GEN <- "4"
MERGED_MAT_GEN <- "1"
## the files whose content defines the merged pipeline's behavior
MERGED_SRC_FILES <- c(
  "vilon_common.R", "config.txt",
  "step1_getData.ViLoN.R", "step2_normData.ViLoN.R",
  "step3_genBPGs.ViLoN.py", "step4_ViLoN.R", "step4_SNF.R",
  "step5_genFigs.R",
  "LRAcluster/step4_LRAcluster.R", "LRAcluster/R/LRAcluster.R",
  "LRAcluster/R/LRAcluster.func.R", "LRAcluster/R/binary.R",
  "LRAcluster/R/gaussian.R", "LRAcluster/R/na.R",
  "LRAcluster/R/poisson.R",
  "tools/genBPGs.pl", "literature/tcga_cell14_clinRiskRes.txt")

## report header for the merged "snapshot": built from the live repo
## (same line format as the frozen manifests: name/source/git_head/
## git_dirty_lines/captured, then md5 lines)
cmp_merged_manifest_lines <- function(root = cmp_repo_root()) {
  files <- file.path(root, MERGED_SRC_FILES)
  missing <- files[!file.exists(files)]
  if (length(missing))
    stop("merged manifest: missing source file(s):\n  ",
         paste(missing, collapse = "\n  "))
  head_sha <- suppressWarnings(
    system("git rev-parse HEAD", intern = TRUE, ignore.stderr = TRUE))
  if (length(head_sha) != 1 || !nzchar(head_sha)) head_sha <- "unknown"
  dirty <- system("git status --porcelain", intern = TRUE,
                  ignore.stderr = TRUE)
  c(paste0("name=merged"),
    paste0("source=", root),
    paste0("git_head=", head_sha),
    paste0("git_dirty_lines=", length(dirty)),
    paste0("captured=", format(Sys.time())),
    "", "# md5  file",
    paste0(as.character(tools::md5sum(files)), "  ", MERGED_SRC_FILES))
}

## manifest header for the report (frozen versions: the snapshot's
## manifest file; merged: built from the live repo)
cmp_manifest_lines <- function(ver) {
  if (ver$layout == "merged") return(cmp_merged_manifest_lines())
  readLines(file.path(ver$src, "manifest.txt"), warn = FALSE)
}

cmp_case_hash <- function(case_id, case_spec, ver) {
  fx <- file.path(cmp_repo_root(), "tests", "fixtures", case_spec$fixture)
  if (ver$layout == "merged") {
    src <- paste(as.character(tools::md5sum(file.path(cmp_repo_root(),
                                                      MERGED_SRC_FILES))),
                 collapse = "")
    gen <- MERGED_MAT_GEN
  } else {
    src <- cmp_md5_files(file.path(ver$src, "manifest.txt"))
    gen <- MAT_GEN
  }
  paste(src, cmp_md5_files(fx),
        case_id, CMP_SEED, R.version.string, ver$layout, gen,
        CMP_RLIB, sep = "|")
}

## materialize only when needed (keeps step memoization intact on re-runs).
## `force` re-runs the STEPS but never re-materializes: the materialized
## inputs are a pure function of the case hash, so an existing same-hash
## dir is always safe to reuse (wiping it destroys the other steps'
## outputs -- fatal for --steps subset runs).
cmp_ensure_case_dir <- function(case_id, case_spec, ver, cd, force = FALSE) {
  h <- cmp_case_hash(case_id, case_spec, ver)
  if (dir.exists(cd) && file.exists(file.path(cd, "CASE_HASH")) &&
      identical(trimws(readLines(file.path(cd, "CASE_HASH"), n = 1)), h))
    return(invisible(cd))
  cmp_materialize(case_id, case_spec, ver, cd)
}

# ---------------------------------------------------------------------------
# Determinism pinning
# ---------------------------------------------------------------------------
# The step scripts use `foreach(...) %dopar% { ... }` with doMC.  For a
# reproducible comparison we need (a) sequential execution and (b) the
# PER-ITERATION ISOLATION of parallel workers: several scripts keep an
# iteration-local accumulator (e.g. ppList in step4_ViLoN) that is only
# correct when each task runs in its own environment.  foreach's built-in
# no-backend fallback runs sequentially but SHARES one environment, which
# silently breaks those patterns (accumulators grow 1,2,...,n elements).
#
# So we register a small backend that is a clone of foreach's default
# sequential backend with one change: each iteration is evaluated in a
# fresh child environment -- exactly what doSNOW::registerDoSEQ provides,
# without the dependency.  (The old characterization harness patched
# registerDoMC -> registerDoSEQ; doSNOW is not installed here.)
CMP_SEQ_BACKEND_SRC <- c(
  "## [CMP] sequential backend with per-iteration isolation (was registerDoMC)",
  ".cmpseq_backend <- function(obj, expr, envir, data) {",
  "    if (!inherits(obj, \"foreach\")) stop(\"obj must be a foreach object\")",
  "    it <- iter(obj)",
  "    accumulator <- makeAccum(it)",
  "    for (p in obj$packages) library(p, character.only = TRUE)",
  "    xpr <- comp(expr, env = envir, options = list(suppressUndefined = TRUE))",
  "    i <- 1",
  "    tryCatch({",
  "        repeat {",
  "            args <- nextElem(it)",
  "            iter_env <- new.env(parent = envir)",
  "            for (a in names(args))",
  "                assign(a, args[[a]], pos = iter_env, inherits = FALSE)",
  "            r <- tryCatch(eval(xpr, envir = iter_env), error = function(e) e)",
  "            tryCatch(accumulator(list(r), i), error = function(e) {",
  "                cat(\"error calling combine function:\\n\"); print(e); NULL",
  "            })",
  "            i <- i + 1",
  "        }",
  "    }, error = function(e) {",
  "        if (!identical(conditionMessage(e), \"StopIteration\"))",
  "            stop(simpleError(conditionMessage(e), expr))",
  "    })",
  "    errorValue <- getErrorValue(it)",
  "    errorIndex <- getErrorIndex(it)",
  "    if (identical(obj$errorHandling, \"stop\") && !is.null(errorValue)) {",
  "        msg <- sprintf(\"task %d failed - \\\"%s\\\"\", errorIndex,",
  "                      conditionMessage(errorValue))",
  "        stop(simpleError(msg, call = expr))",
  "    } else {",
  "        getResult(it)",
  "    }",
  "}",
  "environment(.cmpseq_backend) <- asNamespace(\"foreach\")",
  "assign(\"fun\", .cmpseq_backend, pos = foreach:::.foreachGlobals)")

# Copy a script into <cd>/patched/ with the parallel backend replaced by the
# deterministic sequential one.  Anchor: every registerDoMC(...) call must
# occur at most once per script; anything else is left untouched.
## -- robustness shim (frozen sources) ------------------------------------------
## Full bug register with line numbers and the merge check-off: MERGE_NOTES.md.
## The frozen online step5 cannot complete with clinical data as shipped:
##  - online: `if(!is.na(dd))` -- is.na() on a data.frame returns a matrix,
##    so the if() test errors ("condition has length > 1") whenever dd is a
##    data.frame, i.e. in EVERY world where models were found.  The "No
##    significant model found" no-op is only reachable via an accidental
##    rbind error that discards real results.  (Production evidence: the
##    2023 run left no step5 artifacts at all.)
##  - online: d is NA (all stats tables NULL) -> `$` on an atomic scalar at
##    `d$id<-seq(NROW(d))`.
##  - online: the second rbind mixes per-method dd subsets (15 columns)
##    with the untouched full stats tables (19 columns) -> rbind error, or
##    a mixed-column frame whose q.model is NA.
##  - main: `max(dd$id)` on the empty post-filter set -> warning promoted
##    to an error under the scripts' options(warn=2).
##  - both: `100*max(ddd$absHR)+1` and the "best model" points() on the
##    empty frame (same warn=2 / NULL traps).
##  - online: the `met`/`meth` typo -- all three step4 scripts save
##    `stats$meth`, step5 reads `d$met` -> the result block is a no-op
##    REGARDLESS of significance (root cause of the missing production
##    artifacts).  Shims the three step4 copies: `stats$met <- met`.
##  - online: the KM path loads `tolower(met).clusters.<cn>.Rda`, but LRA
##    step4 saves `lra.clusters.<cn>.Rda` ("lracluster" != "lra") -> file
##    not found whenever LRAcluster is a best model.  Shimmed in both KM
##    branches (replace_all).
## The shim makes each degenerate path do what the surrounding code clearly
## intends (no-op marker / literature-only table / empty plot) so the
## scripts run end-to-end.  In addition, when the script's significance
## filter would drop EVERY row (main: no model beats the hard-coded
## q<0.05; online: nothing beats online.pmodel), the harness exports
## CMP_TEST_NONSIGNIF=1 and the filter is bypassed, so the result block
## (table + KM + plot) still EXECUTES on whatever rows exist instead of
## being skipped.
## Frozen snapshot files are never modified: edits apply to the per-run
## `patched/` copy only (next to the registerDoMC determinism patch), and
## every edit asserts its target line(s) occur exactly once -- it fails
## loudly if the frozen source ever changes.
CMP_SHIM <- list(
  main = list(
    list(script = "step5_genFigs.R",
         pat = "dd <- dd[as.numeric(dd$q.model) < 0.05,]",
         rep = "dd <- dd[as.numeric(dd$q.model) < 0.05 | Sys.getenv(\"CMP_TEST_NONSIGNIF\") == \"1\",]",
         why = "TEST_NONSIGNIF: run the result block even when no model beats q<0.05"),
    list(script = "step5_genFigs.R",
         pat = "litProd$id <- c((max(dd$id)+1):((max(dd$id))+length(litProd$model)))",
         rep = "litProd$id <- c((max(c(0, dd$id))+1):((max(c(0, dd$id)))+length(litProd$model)))",
         why = "max() on the empty post-filter set (warn=2 trap)"),
    list(script = "step5_genFigs.R",
         pat = "ymax<-100*max(ddd$absHR)+1;",
         rep = "ymax<-100*max(c(0, ddd$absHR))+1;",
         why = "max() on the empty frame (warn=2 trap)"),
    list(script = "step5_genFigs.R",
         pat = "points(x=(ddd.best$grSize/ddd.best$fullSize*100), y=(100*(ddd.best$absHR-1)),",
         rep = "if (length(ddd)) points(x=(ddd.best$grSize/ddd.best$fullSize*100), y=(100*(ddd.best$absHR-1)),",
         why = "points() on NULL when ddd is empty")),
  online = list(
    ## step4: the met/meth typo (MERGE_NOTES O5) -- without `stats$met` the
    ## step5 result block can never run on real data
    list(script = "step4_ViLoN.R",
         pat = "stats$meth <- met",
         rep = c("stats$meth <- met", "stats$met <- met"),
         why = "met/meth typo: step5 reads d$met"),
    list(script = "step4_SNF.R",
         pat = "stats$meth <- met",
         rep = c("stats$meth <- met", "stats$met <- met"),
         why = "met/meth typo: step5 reads d$met"),
    list(script = "step4_LRAcluster.R",
         pat = "stats$meth <- met",
         rep = c("stats$meth <- met", "stats$met <- met"),
         why = "met/meth typo: step5 reads d$met"),
    list(script = "step5_genFigs.R",
         pat = "d$id<-seq(NROW(d));",
         rep = "if (is.data.frame(d)) { d$id<-seq(NROW(d));",
         why = "d is NA when all stats tables are NULL ($ on atomic)"),
    list(script = "step5_genFigs.R",
         pat = "dd$p<-as.numeric(unlist(strsplit(d$pFacs,\", \")))",
         rep = "dd$p<-as.numeric(unlist(strsplit(d$pFacs,\", \"))) } else dd <- NULL",
         why = "close the d-guard; dd <- NULL when there is no d"),
    list(script = "step5_genFigs.R",
         pat = c("if (length(adjusted.res)>1){",
                 "do.call(rbind,adjusted.res)",
                 "}else{",
                 "adjusted.res[[1]]",
                 "}"),
         rep = c("adj <- adjusted.res[unique(dd$met)];",
                 "if (length(adj) > 1){ do.call(rbind, adj)",
                 "}else if (length(adj) == 1){",
                 "adj[[1]]",
                 "}"),
         why = "rbind only the per-method adjusted subsets (the 15-col vs 19-col rbind errors)"),
    list(script = "step5_genFigs.R",
         pat = "if(!is.na(dd)){",
         rep = "if (is.data.frame(dd) && nrow(dd) > 0){",
         why = "is.na() on a data.frame is a matrix -> if() errors (the fatal latent bug)"),
    list(script = "step5_genFigs.R",
         pat = "dd <- dd[as.numeric(dd$q.model) < as.numeric(cfgTable$online.pmodel),]",
         rep = "dd <- dd[as.numeric(dd$q.model) < as.numeric(cfgTable$online.pmodel) | Sys.getenv(\"CMP_TEST_NONSIGNIF\") == \"1\",]",
         why = "TEST_NONSIGNIF: run the result block even when nothing beats pmodel"),
    list(script = "step5_genFigs.R",
         pat = "ymax<-100*max(ddd$absHR)+1;",
         rep = "ymax<-100*max(c(0, ddd$absHR))+1;",
         why = "max() on the empty frame (warn=2 trap)"),
    list(script = "step5_genFigs.R",
         pat = "points(x=(ddd.best$grSize/ddd.best$fullSize*100), y=(100*(ddd.best$absHR-1)),",
         rep = "if (length(ddd)) points(x=(ddd.best$grSize/ddd.best$fullSize*100), y=(100*(ddd.best$absHR-1)),",
         why = "points() on NULL when ddd is empty"),
    ## MERGE_NOTES O6: LRA step4 saves lra.clusters.<cn>.Rda but step5 loads
    ## tolower("LRAcluster") = "lracluster" -> file not found (both KM
    ## branches; the line occurs twice, hence replace_all)
    list(script = "step5_genFigs.R", replace_all = TRUE,
         pat = "load(file=paste0(\"./\",tolower(met),\".clusters.\", cn, \".Rda\"), kmData <- new.env())",
         rep = "load(file=paste0(\"./\", if (tolower(met) == \"lracluster\") \"lra\" else tolower(met), \".clusters.\", cn, \".Rda\"), kmData <- new.env())",
         why = "KM cluster-filename: LRA step4 saves 'lra.*', not 'lracluster.*'"))
)

cmp_apply_shim <- function(txt, layout, script_rel) {
  base <- basename(script_rel)
  for (e in CMP_SHIM[[layout]]) {
    if (!is.null(e$script) && e$script != base) next
    pats <- trimws(e$pat)
    idxs <- which(vapply(seq_along(txt), function(i) {
      if (i + length(pats) - 1 > length(txt)) return(FALSE)
      all(trimws(txt[i:(i + length(pats) - 1)]) == pats)
    }, logical(1)))
    if (!isTRUE(e$replace_all) && length(idxs) != 1)
      stop("cmp_patch: shim target not found exactly once in ",
           script_rel, " (", layout, "): [", e$why, "] ", e$pat[1])
    if (isTRUE(e$replace_all) && length(idxs) < 1)
      stop("cmp_patch: shim target not found in ",
           script_rel, " (", layout, "): [", e$why, "] ", e$pat[1])
    ## replace (bottom-up so earlier indices stay valid); rep may be
    ## longer than the pattern (line insertion, e.g. the met fix)
    for (i in rev(idxs)) {
      tail_ <- if (i + length(pats) <= length(txt))
        txt[seq(i + length(pats), length(txt))] else character(0)
      txt <- c(txt[seq_len(i - 1)], e$rep, tail_)
    }
  }
  txt
}

cmp_patch <- function(script_rel, ver, cd) {
  src <- file.path(ver$src, script_rel)
  txt <- readLines(src, warn = FALSE)
  idx <- which(grepl("registerDoMC\\(", txt))
  if (length(idx) > 1)
    stop("cmp_patch: multiple registerDoMC calls in ", script_rel)
  if (length(idx) == 1)
    txt <- append(txt[-idx], CMP_SEQ_BACKEND_SRC, after = idx - 1)
  ## robustness shims (MERGE_NOTES): every entry asserts its target(s)
  ## occur in the frozen source; entries not matching this script are
  ## skipped inside cmp_apply_shim
  txt <- cmp_apply_shim(txt, ver$layout, script_rel)
  dir.create(file.path(cd, "patched"), showWarnings = FALSE)
  out <- file.path(cd, "patched", script_rel)
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  writeLines(txt, out)
  out
}

## runs an R script with the determinism pin (seed + sequential backend via
## the patched copy); throws on non-zero exit, returns "ok" invisibly
cmp_run_rscript <- function(cd, script, err_file, xvfb = FALSE,
                            extra_env = NULL) {
  cmd <- paste0("Rscript -e ", shQuote(
    paste0("set.seed(", CMP_SEED, "); source(", shQuote(script), ")")),
    " > ", shQuote(file.path(cd, paste0(basename(err_file), ".out"))))
  if (xvfb && nzchar(Sys.which("xvfb-run"))) cmd <- paste0("xvfb-run -a ", cmd)
  st <- cmp_run_cmd(cd, cmd, err_file, extra_env = extra_env)
  if (st != 0) {
    err <- readLines(err_file, warn = FALSE)
    ## keep the meaningful tail: drop package-load chatter so the actual
    ## error (which is at the END of stderr) is what gets reported
    keep <- err[!grepl("^(Loading |Attaching |The following objects)", err) &
                nzchar(trimws(err))]
    stop("script failed (status ", st, "): ",
         paste(tail(keep, 5), collapse = " | "))
  }
  invisible("ok")
}

# ---------------------------------------------------------------------------
# Step runners
# ---------------------------------------------------------------------------
## environment a version's step runs need: merged resolves its code root
## (tools/, data/, literature/, LRAcluster/) via VILON_ROOT = the repo
## root; the frozen versions assume code+data in one flat dir and have no
## such concept (the variable is inert for them)
cmp_version_env <- function(ver)
  if (ver$layout == "merged") c(VILON_ROOT = cmp_repo_root()) else NULL

cmp_step_dirs <- function(ver, cd) {
  if (ver$layout == "main") {
    base <- file.path("tmp", "THCA", "intermediate_files")
    list(norm = file.path(base, "normalized"),
         bpg  = file.path(base, "bpgs"))
  } else {
    list(norm = "normalized", bpg = "bpgs")
  }
}

## merged only: step1 turns the materialized input CSVs (+config.txt) into
## the combined + meta rdas.  The frozen versions have no step1 (their
## materialization writes the equivalent rdas directly) -> "skip".
cmp_run_step1 <- function(case_id, case_spec, ver, cd) {
  if (ver$layout != "merged") return(invisible("skip"))
  p <- cmp_patch("step1_getData.ViLoN.R", ver, cd)
  cmp_run_rscript(cd, p, file.path(cd, "step1.err"),
                  extra_env = cmp_version_env(ver))
}

cmp_run_step2 <- function(case_id, case_spec, ver, cd) {
  p <- cmp_patch("step2_normData.ViLoN.R", ver, cd)
  cmp_run_rscript(cd, p, file.path(cd, "step2.err"),
                  extra_env = cmp_version_env(ver))
}

cmp_run_step3 <- function(case_id, case_spec, ver, cd) {
  d <- cmp_step_dirs(ver, cd)
  dir.create(file.path(cd, d$bpg), showWarnings = FALSE, recursive = TRUE)
  rnk <- list.files(file.path(cd, d$norm), pattern = "\\.P\\.rnk$",
                    full.names = FALSE)
  if (length(rnk) == 0) return(invisible("skip"))  # no upstream artifacts
  perl <- file.path(ver$src, "tools", "genBPGs.pl")
  for (f in sort(rnk)) {
    out <- paste0(d$bpg, "/", sub("\\.P\\.rnk$", ".bpg", f))
    st <- cmp_run_cmd(cd,
      paste0("perl ", shQuote(perl), " ",
             shQuote(file.path(d$norm, f)),
             " data/c5.bp.v6.0.symbols.tsv data/c2.cp.kegg.v6.0.symbols.tsv ",
             "abs > ", shQuote(out)),
      file.path(cd, "step3.err"))
    if (st != 0) stop("step3: perl failed on ", f, " (status ", st, ")")
  }
  invisible("ok")
}

cmp_run_step4a <- function(case_id, case_spec, ver, cd) {
  d <- cmp_step_dirs(ver, cd)
  if (length(list.files(file.path(cd, d$bpg), pattern = "\\.bpg$")) == 0)
    return(invisible("skip"))  # no upstream artifacts
  p <- cmp_patch("step4_ViLoN.R", ver, cd)
  cmp_run_rscript(cd, p, file.path(cd, "step4a.err"),
                  extra_env = cmp_version_env(ver))
}

cmp_run_step4b <- function(case_id, case_spec, ver, cd) {
  p <- cmp_patch("step4_SNF.R", ver, cd)
  cmp_run_rscript(cd, p, file.path(cd, "step4b.err"),
                  extra_env = cmp_version_env(ver))
}

cmp_run_step4c <- function(case_id, case_spec, ver, cd) {
  p <- cmp_patch(file.path("LRAcluster", "step4_LRAcluster.R"), ver, cd)
  wd <- if (ver$layout == "main") file.path(cd, "LRAcluster") else cd
  ## online runs its step4c from the upload dir and sources 'R/...' from there
  if (ver$layout != "main" && !file.exists(file.path(wd, "R")))
    file.symlink(file.path(ver$src, "LRAcluster", "R"), file.path(wd, "R"))
  cmp_run_rscript(wd, p, file.path(cd, "step4c.err"),
                  extra_env = cmp_version_env(ver))
}

## Whether the frozen significance filter would drop EVERYTHING, i.e. the
## result block would run on an empty set.  Mirrors each script's filter:
##  - main:   dd rows with q.model < 0.05 (hard-coded)
##  - online: dd rows with q.model < cfgTable$online.pmodel
## dd rows exist only for stats rows with a non-empty log2HRs (nSig >= 1)
## and inherit q.model = the stats row's q.  The harness exports
## CMP_TEST_NONSIGNIF=1 in this situation so the block still executes.
cmp_step5_filter_empty <- function(ver, cd) {
  ## the merged layout names its meta per analysis (can is variable) and
  ## its config keys drop the `online.` prefix
  ms <- if (ver$layout == "merged")
    list.files(cd, pattern = "^meta[.]T[.]comPatients[.][^.]+[.]rda$")
    else if (file.exists(file.path(cd, "meta.T.comPatients.vilon.online.rda")))
      "meta.T.comPatients.vilon.online.rda"
    else character(0)
  key <- if (ver$layout == "merged") "pmodel" else "online.pmodel"
  thr <- 0.05
  if (ver$layout != "main" && length(ms) == 1) {
    e <- new.env(); load(file.path(cd, ms[1]), envir = e)
    thr <- as.numeric(e$cfgTable[1, key])
  }
  for (f in list.files(cd, pattern = "-int\\.[A-Za-z]+\\.Rda$")) {
    e <- new.env(); load(file.path(cd, f), envir = e)
    st <- if (exists("stats", envir = e, inherits = FALSE))
      get("stats", envir = e) else NULL
    if (is.data.frame(st) && nrow(st) > 0 &&
        any(nzchar(as.character(st$log2HRs)) &
            suppressWarnings(as.numeric(st$q)) < thr)) return(FALSE)
  }
  TRUE
}

## synsig case: the real (shimmed) step4 on the 24-patient fixture writes
## only non-significant stats rows (log2HRs = ""), so the online step5
## result block (table + KM curves + plot) can never execute on the
## fixture alone.  This overwrites the online stats rdas with one
## SYNTHETIC significant row per method -- real schema, real grSize
## format, cluster sizes summing to the fixture's n=24, cns that exist in
## the real cluster rdas -- so the frozen block code runs end-to-end.
## Fixed values: this is a code-path test, not a data claim.  (Only the
## online layout is injected; the step4 stats comparison for this case is
## tagged expected-diff accordingly.)
cmp_inject_synsig_stats <- function(case_spec, cd) {
  dTypes <- paste(case_spec$types, collapse = ".")
  rows <- list(
    ViLoN      = list(cn = "6", AIC = "56.17", BIC = "66.18", p = "0.0012",
                      q = "0.0041", avgHR = "1.9", meanLog2HR = "0.93",
                      maxHR = "2.5", maxLog2HR = "1.32",
                      log2HRs = "0.85, 1.12", pFacs = "0.012, 0.024",
                      grSize = "[18], 4, 2", nSig = "2", pctSig = "0.5"),
    SNF        = list(cn = "5", AIC = "52.44", BIC = "62.44", p = "0.0021",
                      q = "0.0062", avgHR = "1.8", meanLog2HR = "0.88",
                      maxHR = "2.3", maxLog2HR = "1.2",
                      log2HRs = "0.72, 0.98", pFacs = "0.009, 0.031",
                      grSize = "[15], 5, 4", nSig = "2", pctSig = "0.5"),
    LRAcluster = list(cn = "4", AIC = "49.87", BIC = "59.87", p = "0.0011",
                      q = "0.0035", avgHR = "1.75", meanLog2HR = "0.82",
                      maxHR = "2.4", maxLog2HR = "1.05",
                      log2HRs = "0.61, 0.88, 1.05",
                      pFacs = "0.007, 0.019, 0.042",
                      grSize = "[12], 5, 4, 3", nSig = "3", pctSig = "1")
  )
  for (met in names(rows)) {
    f <- file.path(cd, sprintf("vilon.online_%s-int.%s.Rda", dTypes, met))
    if (!file.exists(f)) stop("synsig injection: missing ", f)
    e <- new.env(); load(f, envir = e)
    st <- get("stats", envir = e)
    r <- st[1, , drop = FALSE]      # schema template (real column classes)
    r[] <- lapply(names(r), function(nm)
      if (nm == "fullSize") r[[nm]][1] else as.character(r[[nm]][1]))
    for (nm in names(rows[[met]])) r[[nm]] <- rows[[met]][[nm]]
    r$model <- "int"; r$facs <- "synthetic"; r$grAve <- "3"
    if ("met" %in% names(r)) r$met <- met
    stats <- data.frame(r, stringsAsFactors = FALSE)
    save(stats, file = f)
  }
  invisible(NULL)
}

cmp_run_step5 <- function(case_id, case_spec, ver, cd) {
  if (isTRUE(case_spec$synsig_stats) && ver$layout == "online")
    cmp_inject_synsig_stats(case_spec, cd)
  p <- cmp_patch("step5_genFigs.R", ver, cd)
  ## TEST_NONSIGNIF backstop: the frozen scripts drop every result unless a
  ## model clears its significance filter, so on a fixture where nothing
  ## clears it the result block (table + KM + plot) would never execute.
  ## When the filter would drop everything, export the flag so the block
  ## still runs on whatever rows exist.
  env <- c(CMP_TEST_NONSIGNIF = if (cmp_step5_filter_empty(ver, cd)) "1" else "0")
  cmp_run_rscript(cd, p, file.path(cd, "step5.err"),
                  xvfb = (ver$layout == "main"),
                  extra_env = c(env, cmp_version_env(ver)))
}

CMP_RUNNERS <- list(
  step1 = cmp_run_step1, step2 = cmp_run_step2, step3 = cmp_run_step3,
  step4a = cmp_run_step4a, step4b = cmp_run_step4b,
  step4c = cmp_run_step4c, step5 = cmp_run_step5)

# memoized wrapper: reuses a successful step run when the input hash is
# unchanged.  Failures and skips are NOT memoized (cheap to redo, and we want
# to re-observe them after a code change).  Returns list(reused, status) with
# status in c("ok", "fail", "skip").
cmp_ensure_step <- function(case_id, case_spec, ver, cd, step_id,
                            force = FALSE) {
  sd <- file.path(cd, step_id)
  dir.create(sd, showWarnings = FALSE)
  hf <- file.path(sd, "input_hash")
  df <- file.path(sd, "done")
  case_hash <- paste(readLines(file.path(cd, "CASE_HASH"), n = 1),
                     step_id, sep = "|")
  if (!force && file.exists(df) && file.exists(hf) &&
      identical(trimws(readLines(hf, n = 1)), case_hash))
    return(invisible(list(reused = TRUE, status = "ok")))
  msg <- character()
  res <- tryCatch(
    {
      r <- CMP_RUNNERS[[step_id]](case_id, case_spec, ver, cd)
      if (identical(r, "skip")) "skip" else "ok"
    },
    error = function(e) {
      msg <<- conditionMessage(e)
      "fail"
    })
  if (res == "ok") {
    writeLines(case_hash, hf)
    writeLines("ok", df)
  }
  invisible(list(reused = FALSE, status = res, error = msg))
}

# ---------------------------------------------------------------------------
# Collection / normalization
# ---------------------------------------------------------------------------
# Canonical artifact keys ignore version-specific prefixes:
#   ranked lists / bpgs:  "<type>|<method>|<patient>"
# The name is <can>.<type>.<method>[.1t_nt].<patient>.prior01.(P.rnk|bpg);
# the method token anchors it (the frozen versions carry the constant
# "1t_nt." token, the merged ones do not -- O7).  Patient ids are
# normalized across versions (dash vs dot barcodes).
cmp_key_of <- function(fname) {
  type   <- sub("^.*[.](rnaseq|meth|cnvsnp)[.].*$", "\\1", fname)
  method <- sub("^.*[.](limmaTMMVoom|scaleLimma)([.]1t_nt)?[.].*$", "\\1", fname)
  patient <- sub("^.*[.](limmaTMMVoom|scaleLimma)([.]1t_nt)?[.]", "",
                 sub("[.]prior01[.]((P)[.]rnk|bpg)$", "", fname))
  patient <- gsub("-", ".", patient)
  paste(type, method, patient, sep = "|")
}

cmp_collect_rnk_bpg <- function(cd, ver, kind) {
  d <- cmp_step_dirs(ver, cd)
  dir <- file.path(cd, if (kind == "rnk") d$norm else d$bpg)
  pat <- if (kind == "rnk") "\\.P\\.rnk$" else "\\.prior01\\.bpg$"
  out <- list()
  for (f in sort(list.files(dir, pattern = pat, full.names = FALSE))) {
    if (kind == "rnk")
      df <- read.table(file.path(dir, f), header = FALSE,
                       stringsAsFactors = FALSE, col.names = c("ID", "P"))
    else
      ## NOTE: omit col.names entirely -- read.table(col.names = NULL)
      ## means "no column names" (0 expected), not "auto-generate"
      df <- read.table(file.path(dir, f), header = FALSE,
                       stringsAsFactors = FALSE)
    if (kind == "bpg") df <- as.matrix(df)
    out[[cmp_key_of(f)]] <- df
  }
  out
}

cmp_collect_stats <- function(cd, met, case_spec) {
  cands <- list.files(cd, pattern = paste0("-int\\.", met, "\\.Rda$"),
                      full.names = FALSE)
  if (length(cands) == 0) return(NULL)
  e <- new.env(); load(file.path(cd, cands[1]), envir = e)
  st <- e$stats
  if (is.null(dim(st))) return(NULL)
  st
}

cmp_collect_clusters <- function(cd, met) {
  out <- list()
  ## every version saves integrated_stratification_<prefix>.*.clusters.csv
  ## with prefix LRA for the LRAcluster method (main's LRA script writes
  ## no cluster csv at all).  The ViLoN script (all versions) writes the
  ## patient ID as an UNNAMED first column -> normalize it to 'sample' so
  ## the cross-version comparison below can index it.
  pref <- if (met == "LRAcluster") "LRA" else met
  for (f in sort(list.files(file.path(cd, "results"),
                            pattern = paste0("integrated_stratification_",
                                              pref,
                                              "[.]"), full.names = FALSE))) {
    k <- as.integer(sub("^integrated_stratification_.*[.]([0-9]+)\\.clusters\\.csv$",
                        "\\1", f))
    df <- read.csv(file.path(cd, "results", f), stringsAsFactors = FALSE)
    ## the ViLoN script (all versions) writes the patient in the ROW-NAME
    ## column (write.table header names only the membership/cluster
    ## columns), which read.csv promotes to row names; SNF/LRA write a
    ## real 'sample' column.  Normalize to a 'sample' column either way.
    if (!"sample" %in% colnames(df)) {
      if (!identical(rownames(df), as.character(seq_len(nrow(df)))))
        df$sample <- rownames(df)
      else if (ncol(df) > 0)
        colnames(df)[1] <- "sample"
    }
    out[[as.character(k)]] <- df
  }
  out
}

cmp_collect_km <- function(cd, met) {
  ## online/merged step4 saves <vilon|snf|lra>.clusters.<cn>.Rda (the LRA
  ## script's prefix is 'lra', not 'lracluster' -- that is the O6 pair);
  ## main's cluster saves are commented out (no km rdas at all)
  pref <- switch(met, ViLoN = "vilon", SNF = "snf", LRAcluster = "lra")
  f <- paste0(pref, ".clusters.")
  ks <- character()
  for (x in list.files(cd, pattern = paste0("^", f, "[0-9]+\\.Rda$")))
    ks <- c(ks, as.integer(sub(paste0("^", f, "([0-9]+)\\.Rda$"), "\\1", x)))
  out <- list()
  for (k in ks) {
    e <- new.env(); load(file.path(cd, paste0(f, k, ".Rda")), envir = e)
    out[[as.character(k)]] <- e$dat
  }
  out
}

cmp_collect_figures <- function(cd, ver) {
  if (ver$layout == "main") {
    fs <- list.files(cd, pattern = "\\.pdf$", full.names = TRUE)
  } else {
    fs <- list.files(file.path(cd, "results"), pattern = "\\.png$",
                     full.names = TRUE)
  }
  setNames(vapply(fs, function(f) as.character(tools::md5sum(f)),
                  character(1)), basename(fs))
}

cmp_collect_table <- function(cd, ver) {
  f <- if (ver$layout == "main") "THCA.all.tab" else
       file.path("results", "significant_model_results.csv")
  if (!file.exists(file.path(cd, f))) return(NULL)
  read.table(file.path(cd, f), header = TRUE,
             sep = if (ver$layout == "main") "\t" else ",",
             stringsAsFactors = FALSE)
}

## step1 (merged only): what a step1 run PRODUCES is the combined + meta
## rdas.  Collect those with sample names normalized (dash -> dot) so a
## future cross-version step1 comparison is name-independent.
cmp_collect_step1 <- function(cd, ver) {
  if (ver$layout != "merged") return(NULL)
  metas <- list.files(cd, pattern = "^meta[.]T[.]comPatients[.][^.]+[.]rda$")
  if (length(metas) == 0) return(NULL)
  e <- new.env(); load(file.path(cd, metas[1]), envir = e)
  can <- sub("^meta[.]T[.]comPatients[.]", "", sub("[.]rda$", "", metas[1]))
  cf <- file.path(cd,
    paste0(paste(e$dataTypes, collapse = "."), ".T.comPatients.", can, ".rda"))
  if (!file.exists(cf)) return(NULL)
  de <- new.env(); load(cf, envir = de)
  mats <- list()
  for (nm in ls(de)) {
    o <- get(nm, envir = de)
    if (is.matrix(o) && !is.null(colnames(o))) {
      colnames(o) <- gsub("-", ".", colnames(o))
      mats[[sub("T$", "", nm)]] <- o
    }
  }
  list(can = can,
       types = e$dataTypes,
       voom = names(e$dataTypesVoom)[e$dataTypesVoom > 0],
       clinical = isTRUE(e$cfgTable$clinical),
       mats = mats)
}

# ---------------------------------------------------------------------------
# Comparison
# ---------------------------------------------------------------------------
CMP_TOL <- 1e-6

## numeric-or-string frame comparison; returns list(ok, detail)
cmp_frames_equal <- function(a, b, tol = CMP_TOL) {
  if (is.null(a) || is.null(b)) return(list(ok = FALSE, detail = "one side missing"))
  if (!identical(sort(colnames(a)), sort(colnames(b))))
    return(list(ok = FALSE,
                detail = paste("columns differ:",
                               paste(setdiff(colnames(a), colnames(b)),
                                     collapse = ", "), "vs",
                               paste(setdiff(colnames(b), colnames(a)),
                                     collapse = ", "))))
  if (!identical(rownames(a), rownames(b)))
    return(list(ok = FALSE,
                detail = paste0("row order/count differs (",
                                 nrow(a), " vs ", nrow(b), " rows)")))
  bad <- character()
  for (cn in colnames(a)) {
    x <- a[[cn]]; y <- b[[cn]]
    if (is.numeric(x)) {
      d <- abs(x - y)
      bad <- c(bad, colnames(x)[is.na(d) | d > tol])
    } else if (!identical(x, y)) bad <- c(bad, colnames(x)[x != y])
  }
  if (length(bad))
    list(ok = FALSE,
         detail = paste0(length(bad), " cell(s) differ: ",
                         paste(head(bad, 8), collapse = ", ")))
  else list(ok = TRUE, detail = "identical")
}

## ranked lists: content equality on (ID -> P), order differences reported
## separately (online sorts ties by logFC, main does not)
cmp_rnk_lists_equal <- function(a, b, tol = CMP_TOL) {
  r <- cmp_frames_equal(
    a[order(a$ID), ], b[order(b$ID), ], tol)
  if (!r$ok) return(r)
  ord_diff <- sum(a$ID != b$ID)
  list(ok = TRUE,
       detail = if (ord_diff == 0) "identical (same order)"
                else paste0("identical content; ", ord_diff,
                            " row(s) in different order (tie-break difference)"))
}

## bpg matrices: exact
cmp_bpg_equal <- function(a, b, tol = CMP_TOL) {
  if (is.null(a) || is.null(b)) return(list(ok = FALSE, detail = "one side missing"))
  if (!identical(dim(a), dim(b)))
    return(list(ok = FALSE, detail = paste("dims differ:",
             paste(dim(a), collapse = "x"), "vs", paste(dim(b), collapse = "x"))))
  d <- max(abs(a - b))
  if (is.na(d) || d > tol) list(ok = FALSE, detail = paste("max |diff| =", d))
  else list(ok = TRUE, detail = "identical")
}

## stats tables (stochastic): structural invariants + row comparison on
## (model, cn) key.  Returns list(ok, comparable, detail)
cmp_stats_tables <- function(a, b, n_pat, tol = CMP_TOL) {
  inv <- function(st) {
    problems <- character()
    ## p and q are stored as character in some tables; coerce before testing
    pp <- suppressWarnings(as.numeric(st$p))
    if (any(!is.na(pp) & (pp < 0 | pp > 1))) problems <- c(problems, "p outside [0,1]")
    qq <- suppressWarnings(as.numeric(st$q))
    if (all(!is.na(qq)) && any(qq < 0 | qq > 1))
      problems <- c(problems, "q outside [0,1]")
    if (!all(suppressWarnings(as.numeric(st$cn)) %% 1 == 0))
      problems <- c(problems, "non-integer cn")
    if (!is.null(st$fullSize) && any(st$fullSize != n_pat))
      problems <- c(problems, "fullSize != n_patients")
    problems
  }
  ia <- inv(a); ib <- inv(b)
  if (length(ia) || length(ib))
    return(list(ok = FALSE, comparable = FALSE,
                detail = paste("structural invariants violated:",
                                paste(c(paste0("a: ", ia), paste0("b: ", ib)),
                                      collapse = "; "))))
  ka <- paste(a$model, a$cn, sep = ".")
  kb <- paste(b$model, b$cn, sep = ".")
  common <- intersect(ka, kb)
  only_a <- setdiff(ka, kb); only_b <- setdiff(kb, ka)
  diff_rows <- character()
  for (k in common) {
    ra <- a[ka == k, ]; rb <- b[kb == k, ]
    r <- cmp_frames_equal(ra, rb, tol)
    if (!r$ok) diff_rows <- c(diff_rows, paste0(k, " (", r$detail, ")"))
  }
  detail <- paste0(length(common), " common row(s); ",
                   if (length(diff_rows)) paste(length(diff_rows), " differing: ",
                                                 paste(head(diff_rows, 5),
                                                       collapse = "; "))
                   else "all common rows equal")
  if (length(only_a) || length(only_b))
    detail <- paste0(detail, "; only-a: ",
                     paste(head(only_a, 5), collapse = ", "),
                     "; only-b: ", paste(head(only_b, 5), collapse = ", "))
  list(ok = length(diff_rows) == 0 && !length(only_a) && !length(only_b),
       comparable = TRUE, detail = detail)
}

# known, documented reasons why two versions may legitimately differ on a
# given (case, step); used to flag -- not fail -- such comparisons
cmp_expected_diffs <- function(case_id, case_spec, step_id, va, vb) {
  rs <- character()
  if (step_id %in% c("step4a", "step4b", "step4c", "step5")) {
    if ("main" %in% c(va, vb)) {
      rs <- c(rs, paste0("dataInt differs: main integrates rnaseq.meth only; ",
                         "online/merged integrate all data types"))
    } else {
      rs <- c(rs, paste0("online vs merged: different code (merged carries ",
                         "the O1-O12 fixes; LRA seeded) -> stochastic ",
                         "outputs differ"))
    }
  }
  if (case_id == "noclin" && step_id == "step5")
    rs <- c(rs, "main requires clinical data, online/merged do not")
  ## accurate per-case causes for the missing step4/step5 artifacts
  ## (the 2type/noclin fixtures have 16 events; only tiny is zero-event)
  if (case_id == "noclin" && step_id %in% c("step4a", "step4b", "step4c"))
    rs <- c(rs, "noclin case: no clinical data -> cox models never run, so no stats tables exist on any side")
  if (case_id == "tiny" && step_id %in% c("step4a", "step4b", "step4c", "step5"))
    rs <- c(rs, paste0("tiny fixture: 8 patients, zero events -> cox models ",
                       "are degenerate (stats tables absent or empty)"))
  if (case_id == "2type" && "main" %in% c(va, vb) &&
      step_id %in% c("step2", "step3", "step4a", "step4b", "step4c", "step5"))
    rs <- c(rs, paste0("2type case: main hard-codes 3 data types (+ THCA) ",
                       "and fails at step2, so no downstream main artifacts"))
  if (isTRUE(case_spec$synsig_stats) &&
      step_id %in% c("step4a", "step4b", "step4c", "step5") &&
      "online" %in% c(va, vb))
    rs <- c(rs, paste0("synsig case: online stats rdas are overwritten with ",
                       "synthetic significant rows before step5 (to execute ",
                       "the result block), so the step4/step5 comparisons ",
                       "involving online are not informative for this case"))
  rs
}
