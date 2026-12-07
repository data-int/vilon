# ---------------------------------------------------------------------------
# ViLoN test harness -- case-runner library
# ---------------------------------------------------------------------------
# The merged step scripts (stepX_*.R) are monolithic and CWD-relative: the
# case dir IS the flat working root (step1's outroot).  A "case" is a scratch
# directory seeded with the step-1 output contract, so the scripts can be run
# VERBATIM, unmodified (the full CSV -> step1 flow is out of test scope here,
# as in the pre-merge design: the fixtures play step1's role, and the meta
# rda is synthesized to match step1's artifact contract exactly -- the
# end-to-end CSV flow is exercised by the compare harness):
#
#   tests/run/<case>/
#     data/            GO/KEGG annotation files (small extracts, or a symlink
#                      to the full repo data/ for smoke tests)
#     tools/           -> repo tools/             (symlink)
#     literature/      -> repo literature/        (symlink)
#     R/               -> repo LRAcluster/R/      (symlink; LRA runs from the
#                      working root post-merge)
#     vilon_common.R   repo copy (the scripts' shared preamble sources it
#                      from the CWD when VILON_ROOT is unset)
#     config.txt       repo copy (the config contract)
#     patched/         [PIN]ed copies of step4 scripts (see below)
#     <types>.T.comPatients.THCA.rda   the fixture (combined rda, seeded)
#     meta.T.comPatients.THCA.rda      synthesized from the fixture (see
#                      vilon_make_meta)
#
# Pinning policy (characterization of the *current* code, no science change):
#   step2            -- run as-is; deterministic (independent per-patient
#                       voom/limma tasks; BLAS threads pinned to 1 below).
#   step3            -- run as the exact shell command of the snakemake rule
#                       (tools/genBPGs.pl); pure Perl, fully deterministic.
#   step4_ViLoN      -- [PIN]: registerDoMC(ncores) -> registerDoSEQ(), plus
#                       set.seed() before ppClust (the per-patient SBM loop
#                       consumes the global RNG before the in-script
#                       set.seed(19340314) of the cluster loop).
#   step4_SNF        -- run as-is; no RNG calls (affinityMatrix/cox are
#                       deterministic).
#   step4_LRAcluster -- run as-is; the script self-seeds (set.seed(19340314)
#                       before LRAcluster() and the kmeans loop, a merge
#                       change).
#   step5            -- run as-is under xvfb-run (headless X).
#
# Memoization:
#   Every step caches its artifacts under tests/run/<case>/<step>/ together
#   with a hash of ALL pipeline inputs (step scripts + LRAcluster R sources +
#   perl + snakemake file + fixtures + annotation extracts + pin spec +
#   R version).  A step re-runs only when that hash changes -- exactly the
#   invalidation behaviour we want during the refactor: edit any script, the
#   dependent steps re-run, and the golden comparison reveals any behaviour
#   change.  Force a re-run with force = TRUE.
# ---------------------------------------------------------------------------

PIN_SEED <- 20261124L

`%||%` <- function(a, b)
  if (is.null(a) || (length(a) == 1 && (is.na(a) || !nzchar(a)))) b else a

vilon_repo_root <- function() {
  r <- Sys.getenv("VILON_REPO_ROOT", "")
  if (nzchar(r)) return(normalizePath(r))
  d <- getwd()
  repeat {
    if (file.exists(file.path(d, "step2_normData.ViLoN.R"))) return(normalizePath(d))
    p <- dirname(d)
    if (identical(p, d))
      stop("cannot locate ViLoN repo root; set VILON_REPO_ROOT")
    d <- p
  }
}

shq <- function(x) shQuote(x, type = "sh")

## the config-contract functions (vilon_read_config, ...) for the
## synthesized step1 meta; sourcing only defines functions, nothing here
## resolves the code root at source time
source(file.path(vilon_repo_root(), "vilon_common.R"))

# single-threaded BLAS & friends -> bitwise-reproducible numerics
vilon_env <- function() {
  e <- Sys.getenv()
  for (v in c("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
              "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")) e[v] <- "1"
  e
}

# Run `cmd` with CWD = wd; stderr is captured to err_file (if given).
# Returns the exit status (invisibly).
# NOTE: base system() has no env argument (any R version) -- the
# single-threaded BLAS variables must be exported in a shell prefix,
# exactly as cmp_run_cmd does in tests/compare/lib/compare-lib.R.
# extra_env: named char vector of ADDITIONAL exports (e.g. VILON_ROOT).
run_cmd <- function(wd, cmd, err_file = NULL, extra_env = NULL) {
  ## only single-threaded vars + the explicit extra_env are exported
  ## (exporting the whole environment would break on values with shell
  ## metacharacters)
  e <- vilon_env()
  numvars <- c("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
               "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")
  envs <- c(e[numvars], extra_env)
  envs <- envs[!vapply(envs, is.null, logical(1))]
  prefix <- paste0("export ",
                   paste0(names(envs), "=", unname(envs), collapse = " "))
  ## the group needs '; }' (POSIX sh reserves '}'; a bare '}' after the
  ## command is a syntax error under dash, which is what /bin/sh is here)
  full <- paste0(prefix, " && cd ", shq(wd), " && { ", cmd, "; }")
  if (!is.null(err_file)) full <- paste0(full, " 2> ", shq(err_file))
  status <- system(full, wait = TRUE)
  invisible(status)
}

hash_of <- function(paths, extra = character()) {
  missing <- paths[!file.exists(paths)]
  if (length(missing)) stop("hash_of: missing file(s):\n  ",
                            paste(missing, collapse = "\n  "))
  r <- raw()
  for (p in paths) r <- c(r, readBin(p, "raw", file.info(p)$size))
  r <- c(r, charToRaw(paste(extra, collapse = "\n")))
  ## this R build's tools::md5sum() only accepts file names (no raw
  ## method), so hash the same bytes via a temp file -- the digest value
  ## is identical to a raw-vector md5sum of the same content.
  tf <- tempfile("vilon_casehash_")
  on.exit(unlink(tf))
  writeBin(r, tf)
  as.character(tools::md5sum(tf))
}

# ---------------------------------------------------------------------------
# [PIN] edits: the only changes applied to the current step4 scripts, purely
# to make the stochastic parts reproducible (single seed, sequential backend).
# Every anchor must match exactly once or we abort (fail loud, not drift).
# ---------------------------------------------------------------------------
## Post-merge pin policy: the merged scripts SELF-SEED their stochastic
## blocks (set.seed(19340314) in the patient-patient cluster loop of
## step4_ViLoN.R and in step4_LRAcluster.R -- part of the merge), and
## step4_SNF.R makes no RNG calls.  Two residual nondeterminism sources
## remain and are pinned in step4_ViLoN.R:
##   1. the per-patient SBM loop (BM_gaussian, explore 2..ppexplore.max)
##      consumes the global RNG BEFORE the in-script seed, so the seed
##      is inserted before ppClust (the pre-merge pin, kept);
##   2. registerDoMC(ncores) forks workers with independent RNG state, so
##      the backend is swapped to registerDoSEQ() (the pre-merge pin,
##      anchor updated to the post-merge 'ncores' form).
## (PIN_SEED is kept in the case hash so a future change to the in-script
## seed or the per-patient loop still invalidates cached step results.)
vilon_pin_edits <- function(script_name) {
  switch(script_name,
    "step4_ViLoN.R" = list(
      list(old = "registerDoMC(ncores)",
           new = "registerDoSEQ() # [PIN] sequential backend for reproducibility"),
      list(old = "ppClust <- rep(list(c()), length(dataTypes))",
           new = paste0("set.seed(", PIN_SEED, ") # [PIN]", "\n",
                        "ppClust <- rep(list(c()), length(dataTypes))"))),
    list()
  )
}

patch_script <- function(script_name, case_dir, root = vilon_repo_root()) {
  src <- file.path(root, script_name)
  ## O19: step4_LRAcluster.R lives in the LRAcluster/ subdirectory
  if (!file.exists(src))
    src <- file.path(root, "LRAcluster", script_name)
  txt <- readLines(src, warn = FALSE)
  for (e in vilon_pin_edits(script_name)) {
    n <- sum(grepl(e$old, txt, fixed = TRUE))
    if (n != 1)
      stop(sprintf("patch anchor for %s found %d time(s), need exactly 1:\n  %s",
                   script_name, n, e$old))
    txt <- sub(e$old, e$new, txt, fixed = TRUE)
  }
  dir.create(file.path(case_dir, "patched"), showWarnings = FALSE)
  out <- file.path(case_dir, "patched", script_name)
  writeLines(txt, out)
  out
}

# ---------------------------------------------------------------------------
# Case construction
# ---------------------------------------------------------------------------
## Synthesize the step1 meta rda (meta.T.comPatients.<can>.rda) to match
## step1's artifact contract exactly (nData, dataTypes, dataTypesVoom,
## cfgTable).  The fixtures play step1's role (README: "step1 is out of
## test scope; the fixtures play its role"); the combined rda is the
## fixture itself, and this builds the other half of step1's output.
vilon_make_meta <- function(cd, fixture, input_name, root) {
  fx <- new.env()
  load(file.path(root, "tests", "fixtures", fixture), envir = fx)
  dataTypes <- unlist(strsplit(input_name, ".", fixed = TRUE))
  ## the input name's type tokens must match the fixture's <type>T objects
  ## (in the same order) -- the combined rda name is derived from them
  objs <- ls(fx)
  stopifnot(all(paste0(dataTypes, "T") %in% objs))
  hasClin <- "clinicalData" %in% objs
  can <- "THCA"
  dataTypesVoom <- ifelse(grepl("rna-?seq", dataTypes, ignore.case = TRUE), 1, 0)
  names(dataTypesVoom) <- dataTypes
  nData <- seq_len(length(dataTypes))
  cfgTable <- vilon_read_config(file.path(cd, "config.txt"))
  cfgTable[["clinical"]] <- hasClin   # step1: isTRUE(sum(isClinical) == 1)
  save(nData, dataTypes, dataTypesVoom, cfgTable,
       file = file.path(cd, paste0("meta.T.comPatients.", can, ".rda")))
  invisible(NULL)
}

vilon_case <- function(case_id, fixture, input_name,
                       annotation = c("extract", "full"),
                       root = vilon_repo_root()) {
  annotation <- match.arg(annotation)
  stopifnot(all(c(fixture) %in% list.files(file.path(root, "tests", "fixtures"))))
  cd <- file.path(root, "tests", "run", case_id)
  unlink(cd, recursive = TRUE)
  dir.create(cd)
  file.symlink(file.path(root, "tools"),      file.path(cd, "tools"))
  file.symlink(file.path(root, "literature"), file.path(cd, "literature"))
  ## post-merge: LRAcluster runs from the working root and sources 'R/...'
  file.symlink(file.path(root, "LRAcluster", "R"), file.path(cd, "R"))
  ## the scripts' shared preamble sources vilon_common.R from the CWD when
  ## VILON_ROOT is unset; the config contract ships with the working root
  file.copy(file.path(root, "vilon_common.R"), cd, overwrite = TRUE)
  file.copy(file.path(root, "config.txt"),     cd, overwrite = TRUE)
  if (annotation == "extract") {
    dir.create(file.path(cd, "data"), showWarnings = FALSE)
    fx <- file.path(root, "tests", "fixtures")
    file.copy(file.path(fx, "go_extract.tsv"),   file.path(cd, "data", "c5.bp.v6.0.symbols.tsv"),   overwrite = TRUE)
    file.copy(file.path(fx, "kegg_extract.tsv"), file.path(cd, "data", "c2.cp.kegg.v6.0.symbols.tsv"), overwrite = TRUE)
    file.copy(file.path(fx, "kegg_extract.ids"), file.path(cd, "data", "c2.cp.kegg.v6.0.symbols.ids"), overwrite = TRUE)
  } else {
    file.symlink(file.path(root, "data"), file.path(cd, "data"))
  }
  # seed the step1 output contract: the combined rda (the fixture, whose
  # name encodes the type token list, as in production) + the synthesized
  # meta rda (vilon_make_meta)
  src <- file.path(root, "tests", "fixtures", fixture)
  file.copy(src, file.path(cd, paste0(input_name, ".T.comPatients.THCA.rda")),
            overwrite = TRUE)
  vilon_make_meta(cd, fixture, input_name, root)
  invisible(cd)
}

# ---------------------------------------------------------------------------
# Step runners (each: build on top of previous steps' artifacts)
# ---------------------------------------------------------------------------
## the merged scripts resolve their code root (LRAcluster/R/, data/
## fallback, vilon_common.R) via VILON_ROOT = the repo, exactly as the
## compare harness does (cmp_version_env); the case's own data/ (the
## annotation extracts) still takes precedence where the scripts check
## the working root first.
vilon_ver_env <- function(root) c(VILON_ROOT = root)

vilon_run_step2 <- function(cd, root) {
  st <- run_cmd(cd,
                paste0("Rscript ", shq(file.path(root, "step2_normData.ViLoN.R")),
                       " > step2.out"),
                file.path(cd, "step2.err"),
                extra_env = vilon_ver_env(root))
  if (st != 0) {
    cat(readLines(file.path(cd, "step2.err"), warn = FALSE), sep = "\n")
    stop("step2 failed (status ", st, ")")
  }
  invisible(NULL)
}

vilon_run_step3 <- function(cd, root) {
  ## merged flat layout: step2 writes <outroot>/normalized/, step3 writes
  ## <outroot>/bpgs/ (outroot = the case dir = CWD)
  norm <- "normalized"
  bpgs <- "bpgs"
  dir.create(file.path(cd, bpgs), showWarnings = FALSE, recursive = TRUE)
  rnk <- list.files(file.path(cd, norm), pattern = "\\.P\\.rnk$", full.names = FALSE)
  if (length(rnk) == 0) stop("step3: no .P.rnk inputs found in ", norm)
  for (f in sort(rnk)) {
    out <- paste0(bpgs, "/", sub("\\.P\\.rnk$", ".bpg", f))
    # exactly the shell command of the snakemake rule in step3_genBPGs.ViLoN.py:
    #   perl {PNL} {input} {GO} {KEGG} {PNL_MODE} > {output}
    st <- run_cmd(cd,
      paste0("perl ", shq(file.path(root, "tools", "genBPGs.pl")), " ",
             shq(paste0(norm, "/", f)),
             " data/c5.bp.v6.0.symbols.tsv data/c2.cp.kegg.v6.0.symbols.tsv abs > ",
             shq(out)),
      file.path(cd, "step3.err"),
      extra_env = vilon_ver_env(root))
    if (st != 0) {
      cat(readLines(file.path(cd, "step3.err"), warn = FALSE), sep = "\n")
      stop("step3 failed on ", f, " (status ", st, ")")
    }
  }
  invisible(NULL)
}

vilon_run_step4_vilon <- function(cd, root) {
  p <- patch_script("step4_ViLoN.R", cd, root)
  st <- run_cmd(cd, paste0("Rscript ", shq(p), " > step4vilon.out"),
                file.path(cd, "step4vilon.err"),
                extra_env = vilon_ver_env(root))
  if (st != 0) {
    cat(readLines(file.path(cd, "step4vilon.err"), warn = FALSE), sep = "\n")
    stop("step4_ViLoN failed (status ", st, ")")
  }
  invisible(NULL)
}

vilon_run_step4_snf <- function(cd, root) {
  p <- patch_script("step4_SNF.R", cd, root)
  st <- run_cmd(cd, paste0("Rscript ", shq(p), " > step4snf.out"),
                file.path(cd, "step4snf.err"),
                extra_env = vilon_ver_env(root))
  if (st != 0) {
    cat(readLines(file.path(cd, "step4snf.err"), warn = FALSE), sep = "\n")
    stop("step4_SNF failed (status ", st, ")")
  }
  invisible(NULL)
}

vilon_run_step4_lra <- function(cd, root) {
  p <- patch_script("step4_LRAcluster.R", cd, root)
  ## post-merge: the LRA script runs from the working root (it sources
  ## vilon_common.R from there and the LRA functions via vilon_lra_dir())
  st <- run_cmd(cd,
                paste0("Rscript ", shq(p), " > step4lra.out"),
                file.path(cd, "step4lra.err"),
                extra_env = vilon_ver_env(root))
  if (st != 0) {
    cat(readLines(file.path(cd, "step4lra.err"), warn = FALSE), sep = "\n")
    stop("step4_LRAcluster failed (status ", st, ")")
  }
  invisible(NULL)
}

vilon_run_step5 <- function(cd, root) {
  ## O19: xvfb-run must precede Rscript (it wraps the R process); the old
  ## order made Rscript try to execute 'xvfb-run' as a script file.
  script <- shq(file.path(root, "step5_genFigs.R"))
  if (nzchar(Sys.which("xvfb-run")))
    cmd <- paste0("xvfb-run -a Rscript ", script, " > step5.out")
  else
    cmd <- paste0("Rscript ", script, " > step5.out")
  st <- run_cmd(cd, cmd, file.path(cd, "step5.err"),
                extra_env = vilon_ver_env(root))
  if (st != 0) {
    cat(readLines(file.path(cd, "step5.err"), warn = FALSE), sep = "\n")
    stop("step5 failed (status ", st, ")")
  }
  invisible(NULL)
}

# ---------------------------------------------------------------------------
# Memoized step execution
# ---------------------------------------------------------------------------
# Hash of everything that feeds the pipeline for a case.  Shared by all steps
# so that any input change invalidates the whole case (conservative, simple).
vilon_case_hash <- function(case_id, fixture, root = vilon_repo_root(),
                            extra = character()) {
  fx <- file.path(root, "tests", "fixtures")
  paths <- c(
    file.path(root, "vilon_common.R"),
    file.path(root, "config.txt"),
    file.path(root, "step2_normData.ViLoN.R"),
    file.path(root, "step3_genBPGs.ViLoN.py"),
    file.path(root, "step4_ViLoN.R"),
    file.path(root, "step4_SNF.R"),
    file.path(root, "LRAcluster", "step4_LRAcluster.R"),
    file.path(root, "step5_genFigs.R"),
    file.path(root, "tools", "genBPGs.pl"),
    file.path(root, "LRAcluster", "R", "LRAcluster.R"),
    file.path(root, "LRAcluster", "R", "poisson.R"),
    file.path(root, "LRAcluster", "R", "gaussian.R"),
    file.path(root, "LRAcluster", "R", "binary.R"),
    file.path(root, "LRAcluster", "R", "na.R"),
    file.path(fx, fixture),
    file.path(fx, "go_extract.tsv"),
    file.path(fx, "kegg_extract.tsv"),
    file.path(fx, "kegg_extract.ids")
  )
  hash_of(paths, extra = c(extra, case_id, fixture, R.version.string,
                           paste0("pin=", PIN_SEED)))
}

vilon_ensure_step <- function(cd, step_id, input_hash, run_fn, force = FALSE) {
  sd <- file.path(cd, step_id)
  dir.create(sd, showWarnings = FALSE)
  hf <- file.path(sd, "input_hash")
  done <- file.path(sd, "done")
  if (!force && file.exists(done) && file.exists(hf) &&
      identical(trimws(readLines(hf, n = 1)), input_hash)) {
    return(invisible(list(reused = TRUE, step_dir = sd)))
  }
  run_fn(cd)
  writeLines(input_hash, hf)
  writeLines("ok", done)
  invisible(list(reused = FALSE, step_dir = sd))
}
