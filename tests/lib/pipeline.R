# ---------------------------------------------------------------------------
# ViLoN test harness -- case-runner library
# ---------------------------------------------------------------------------
# The step scripts (stepX_*.R) are monolithic, CWD-relative and hard-code
# can <- "THCA".  A "case" is a scratch directory that mirrors the layout the
# scripts expect, so they can be run VERBATIM, unmodified:
#
#   tests/run/<case>/
#     data/            GO/KEGG annotation files (small extracts, or a symlink
#                      to the full repo data/ for smoke tests)
#     tools/           -> repo tools/             (symlink)
#     literature/      -> repo literature/        (symlink)
#     LRAcluster/R/    -> repo LRAcluster/R/      (symlink)
#     patched/         [PIN]ed copies of step4 scripts (see below)
#     tmp/THCA/intermediate_files/   seeded with the fixture .rda
#
# Pinning policy (characterization of the *current* code, no science change):
#   step2            -- run as-is; deterministic (independent per-patient
#                       voom/limma tasks; BLAS threads pinned to 1 below).
#   step3            -- run as the exact shell command of the snakemake rule
#                       (tools/genBPGs.pl); pure Perl, fully deterministic.
#   step4_ViLoN      -- [PIN]: registerDoMC(cores) -> registerDoSEQ(), plus
#                       set.seed() before the first BM_gaussian.
#   step4_SNF        -- [PIN]: set.seed() before the spectralClustering loop
#                       (covers the kmeans-based spectral clustering).
#   step4_LRAcluster -- [PIN]: set.seed() before LRAcluster() (its inner
#                       while-loop draws runif) and before the kmeans loop.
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

# single-threaded BLAS & friends -> bitwise-reproducible numerics
vilon_env <- function() {
  e <- Sys.getenv()
  for (v in c("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
              "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")) e[v] <- "1"
  e
}

# Run `cmd` with CWD = wd; stderr is captured to err_file (if given).
# Returns the exit status (invisibly).
run_cmd <- function(wd, cmd, err_file = NULL) {
  full <- paste0("cd ", shq(wd), " && { ", cmd, " }")
  if (!is.null(err_file)) full <- paste0(full, " 2> ", shq(err_file))
  status <- system(full, env = vilon_env(), wait = TRUE)
  invisible(status)
}

hash_of <- function(paths, extra = character()) {
  missing <- paths[!file.exists(paths)]
  if (length(missing)) stop("hash_of: missing file(s):\n  ",
                            paste(missing, collapse = "\n  "))
  r <- raw()
  for (p in paths) r <- c(r, readBin(p, "raw", file.info(p)$size))
  r <- c(r, charToRaw(paste(extra, collapse = "\n")))
  as.character(tools::md5sum(r))
}

# ---------------------------------------------------------------------------
# [PIN] edits: the only changes applied to the current step4 scripts, purely
# to make the stochastic parts reproducible (single seed, sequential backend).
# Every anchor must match exactly once or we abort (fail loud, not drift).
# ---------------------------------------------------------------------------
vilon_pin_edits <- function(script_name) {
  switch(script_name,
    "step4_ViLoN.R" = list(
      list(old = "registerDoMC(cores)",
           new = "registerDoSEQ() # [PIN] sequential backend for reproducibility"),
      list(old = "ppClust <- rep(list(c()), length(dataTypes))",
           new = paste0("set.seed(", PIN_SEED, ") # [PIN]", "\n",
                        "ppClust <- rep(list(c()), length(dataTypes))"))),
    "step4_SNF.R" = list(
      list(old = "fits<-list(int=list());",
           new = paste0("set.seed(", PIN_SEED, ") # [PIN]", "\n",
                        "fits<-list(int=list());"))),
    "step4_LRAcluster.R" = list(
      list(old = "rlist<-LRAcluster(data=data,types=types,names=names,dimension=2)",
           new = paste0("set.seed(", PIN_SEED, ") # [PIN]", "\n",
                        "rlist<-LRAcluster(data=data,types=types,names=names,dimension=2)"))),
    list()
  )
}

patch_script <- function(script_name, case_dir, root = vilon_repo_root()) {
  src <- file.path(root, script_name)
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
vilon_case <- function(case_id, fixture, input_name,
                       annotation = c("extract", "full"),
                       root = vilon_repo_root()) {
  annotation <- match.arg(annotation)
  stopifnot(all(c(fixture) %in% list.files(file.path(root, "tests", "fixtures"))))
  cd <- file.path(root, "tests", "run", case_id)
  unlink(cd, recursive = TRUE)
  dir.create(file.path(cd, "tmp", "THCA", "intermediate_files"), recursive = TRUE)
  dir.create(file.path(cd, "tmp", "THCA", "results"), showWarnings = FALSE)
  dir.create(file.path(cd, "LRAcluster"), showWarnings = FALSE)
  file.symlink(file.path(root, "tools"),      file.path(cd, "tools"))
  file.symlink(file.path(root, "literature"), file.path(cd, "literature"))
  file.symlink(file.path(root, "LRAcluster", "R"), file.path(cd, "LRAcluster", "R"))
  if (annotation == "extract") {
    dir.create(file.path(cd, "data"), showWarnings = FALSE)
    fx <- file.path(root, "tests", "fixtures")
    file.copy(file.path(fx, "go_extract.tsv"),   file.path(cd, "data", "c5.bp.v6.0.symbols.tsv"),   overwrite = TRUE)
    file.copy(file.path(fx, "kegg_extract.tsv"), file.path(cd, "data", "c2.cp.kegg.v6.0.symbols.tsv"), overwrite = TRUE)
    file.copy(file.path(fx, "kegg_extract.ids"), file.path(cd, "data", "c2.cp.kegg.v6.0.symbols.ids"), overwrite = TRUE)
  } else {
    file.symlink(file.path(root, "data"), file.path(cd, "data"))
  }
  # seed the step-1-style input (name encodes the type token list, as in production)
  src <- file.path(root, "tests", "fixtures", fixture)
  file.copy(src, file.path(cd, "tmp", "THCA", "intermediate_files",
                           paste0(input_name, ".T.comPatients.THCA.rda")),
            overwrite = TRUE)
  invisible(cd)
}

# ---------------------------------------------------------------------------
# Step runners (each: build on top of previous steps' artifacts)
# ---------------------------------------------------------------------------
vilon_run_step2 <- function(cd, root) {
  st <- run_cmd(cd,
                paste0("Rscript ", shq(file.path(root, "step2_normData.ViLoN.R")),
                       " > step2.out"),
                file.path(cd, "step2.err"))
  if (st != 0) {
    cat(readLines(file.path(cd, "step2.err"), warn = FALSE), sep = "\n")
    stop("step2 failed (status ", st, ")")
  }
  invisible(NULL)
}

vilon_run_step3 <- function(cd, root) {
  norm <- "tmp/THCA/intermediate_files/normalized"
  bpgs <- "tmp/THCA/intermediate_files/bpgs"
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
      file.path(cd, "step3.err"))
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
                file.path(cd, "step4vilon.err"))
  if (st != 0) {
    cat(readLines(file.path(cd, "step4vilon.err"), warn = FALSE), sep = "\n")
    stop("step4_ViLoN failed (status ", st, ")")
  }
  invisible(NULL)
}

vilon_run_step4_snf <- function(cd, root) {
  p <- patch_script("step4_SNF.R", cd, root)
  st <- run_cmd(cd, paste0("Rscript ", shq(p), " > step4snf.out"),
                file.path(cd, "step4snf.err"))
  if (st != 0) {
    cat(readLines(file.path(cd, "step4snf.err"), warn = FALSE), sep = "\n")
    stop("step4_SNF failed (status ", st, ")")
  }
  invisible(NULL)
}

vilon_run_step4_lra <- function(cd, root) {
  p <- patch_script("step4_LRAcluster.R", cd, root)
  # script must run from <case>/LRAcluster (it uses '../' for the data root)
  st <- run_cmd(file.path(cd, "LRAcluster"),
                paste0("Rscript ", shq(p), " > step4lra.out"),
                file.path(cd, "step4lra.err"))
  if (st != 0) {
    cat(readLines(file.path(cd, "step4lra.err"), warn = FALSE), sep = "\n")
    stop("step4_LRAcluster failed (status ", st, ")")
  }
  invisible(NULL)
}

vilon_run_step5 <- function(cd, root) {
  cmd <- "Rscript "
  if (nzchar(Sys.which("xvfb-run"))) cmd <- paste0(cmd, "xvfb-run -a ")
  cmd <- paste0(cmd, shq(file.path(root, "step5_genFigs.R")), " > step5.out")
  st <- run_cmd(cd, cmd, file.path(cd, "step5.err"))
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
