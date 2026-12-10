## ============================================================================
## vilon_common.R -- shared preamble for the MERGED ViLoN pipeline.
##
## Every merged step begins with:
##
##     source(file.path(Sys.getenv("VILON_ROOT", unset = getwd()),
##                      "vilon_common.R"))
##
## This file establishes the two roots the pipeline runs between, and the
## config.txt contract:
##
##   * CODE ROOT -- the repo directory holding this file plus tools/, data/,
##     literature/ and LRAcluster/.  The frozen sources assumed code and data
##     in ONE flat directory; the merged version separates them, so every
##     reference to shared code goes through the helpers below (resolved
##     against the code root) while data I/O stays CWD-relative (the working
##     root, online's flat model).
##
##   * WORKING ROOT -- the current working directory: input CSVs, config.txt,
##     intermediate files and results all live here.
##
## Code-root resolution order:
##   1. the VILON_ROOT environment variable (set by the runner/user),
##   2. the CWD, if it contains the code-root marker (tools/genBPGs.pl),
##   3. otherwise a hard error with a remedy.
##
## Config contract: see config.txt at the repo root (the documented default
## set) and MERGE_NOTES.md.  Keys are read from ./config.txt in the working
## root when present; missing keys fall back to vilon_config_defaults();
## unknown keys are ignored with a warning.  The result is a 1-row
## data.frame with the keys as column names and character values -- the
## cfgTable contract the steps consume (as.numeric(cfgTable$kmin) ...).
## ============================================================================

vilon_code_root <- function() {
  r <- Sys.getenv("VILON_ROOT", unset = "")
  if (nzchar(r)) {
    if (!dir.exists(r))
      stop("VILON_ROOT is set to '", r, "' but that directory does not exist.")
    return(normalizePath(r))
  }
  cwd <- normalizePath(getwd())
  if (file.exists(file.path(cwd, "tools", "genBPGs.pl")))
    return(cwd)
  stop("Cannot locate the ViLoN code root: the current directory (", getwd(),
       ") is not the repo.  Run from the repo root, or set the VILON_ROOT ",
       "environment variable to the repo directory.")
}

## --- shared-code asset paths (all resolved against the code root) ---------
vilon_asset <- function(...) file.path(vilon_code_root(), ...)
vilon_data_file <- function(name) vilon_asset("data", name)
vilon_tool <- function(name) vilon_asset("tools", name)
vilon_literature_file <- function(name) vilon_asset("literature", name)
vilon_lra_dir <- function() vilon_asset("LRAcluster")
vilon_lra_source <- function() file.path(vilon_lra_dir(), "R", "LRAcluster.R")

## --- config.txt contract ---------------------------------------------------
## The merged key set (character values).  The frozen web-server version
## namespaced these 'online.<key>'; the merged standalone contract uses the
## clean names.  'clinical' is deliberately NOT a key: it is auto-derived
## from the presence of a clinical CSV (see step1).
vilon_config_defaults <- function() {
  list(
    ## clustering range (clamped to min(kmax, n-1) at run time)
    kmin = "2", kmax = "9",
    ## per-patient community-detection range (step4 ViLoN BM_gaussian
    ## explore_min/explore_max) -- independent of kmin/kmax above (the
    ## final patient-patient stratification range).  Default 2/Inf = the
    ## paper's recipe; the Jan-2023 web production deployment behaved as
    ## 2/9 (set ppexplore.max 9 to reproduce it).  See CONFIG_DELTA D1.
    ppexplore.min = "2", ppexplore.max = "Inf",
    ## significance thresholds
    pmodel = "1",        ## model-level BH-adjusted q
    ppairwise = "0.05",  ## facet (pairwise coefficient) prob
    ## result generation
    coxfor = "all",     ## all | best | none
    kmfor = "best",      ## all | best | none
    ## literature benchmark (OPT-IN; frozen main hard-wired it ON)
    litbench = "none",  ## 'none' or a table name in literature/
    ## method toggles
    snf = "snf", lra = "lra",
    ## which patients enter the de-novo (unsupervised) network/clustering
    ## of the step4 methods: clinical = only patients with usable
    ## survival data (the frozen default; the paper/production cohorts
    ## carried complete clinical data, so the two modes coincide there
    ## and clinical mode is bit-identical to the frozen recipe),
    ## full = every data patient (de-novo clustering of the whole
    ## cohort; the survival analysis is then restricted to the subset
    ## of clustered patients with usable survival data).  The SNF
    ## network already covers all data patients (O13 production
    ## semantics); clustfor affects only the ViLoN/LRAcluster network.
    clustfor = "clinical",
    ## per-patient monitoring (O24): 0 = the frozen behavior (no progress
    ## lines, no checkpoint files, no resume); 1 = a start/done progress
    ## line per patient plus a per-patient checkpoint file written as each
    ## patient completes (results/ppClust_<type>/<stem>.pp.rds).  A later
    ## run reuses the valid checkpoints instead of recomputing (resume): a
    ## dead worker or a crash loses only the in-flight patients, and a
    ## clinical-data-only change re-runs only the survival tail.  A
    ## checkpoint is valid while the bpg bytes (md5) and the ppexplore
    ## range are unchanged.
    ppmon = "0",
    ## parallelism
    cores = "8",
    ## SNF (frozen source hard-coded K=20, alpha=0.5, T=10; the merged
    ## default keeps the paper/production value K=20 -- D2, revised
    ## 2026-12-07)
    snf.K = "20", snf.alpha = "0.5", snf.T = "10"
  )
}

## Read the config from the working root (or an explicit path) with the
## defaults above; returns the 1-row cfgTable data.frame.
vilon_read_config <- function(config_file = "config.txt") {
  cfg <- vilon_config_defaults()
  if (file.exists(config_file)) {
    raw <- readLines(config_file, warn = FALSE)
    raw <- raw[!grepl("^\\s*(#|$)", raw)]
    if (length(raw) > 0) {
      ## plain key/value parse (the frozen web-server version did the same
      ## thing with a row.names + t() transpose; this is equivalent and
      ## does not rely on matrix name propagation).
      tab <- read.table(text = raw, sep = "\t", header = FALSE,
                        col.names = c("key", "value"),
                        check.names = FALSE, stringsAsFactors = FALSE)
      for (i in seq_len(nrow(tab))) {
        k <- trimws(as.character(tab$key[i]))
        v <- trimws(as.character(tab$value[i]))
        if (!nzchar(k) || !nzchar(v)) next
        if (!k %in% names(cfg)) {
          warning(sprintf("vilon_read_config: unknown key '%s' in %s (ignored)",
                          k, config_file), call. = FALSE)
          next
        }
        cfg[[k]] <- v
      }
    }
  }
  ## 1-row data.frame, keys as column names, character values (cfgTable)
  as.data.frame(t(as.list(cfg)), check.names = FALSE)
}

## Validate the toggle-style keys; called by the steps that consume them.
vilon_check_choice <- function(key, val, allowed) {
  v <- tolower(trimws(as.character(val)))
  if (!v %in% allowed)
    stop(sprintf("config key '%s' must be one of %s (got '%s')",
                 key, paste(allowed, collapse = "/"), val))
  v
}

## --- per-patient slot validation (O24, F1) ---------------------------------
## A per-patient step4 foreach slot is HEALTHY iff it is a 1-element list
## whose unlist is a numeric vector of length ncolBpg, all finite (the
## patient's community-membership vector).  A worker killed mid-task
## (signal / OS / C-level crash) leaves its slot either a try-error ("fatal
## error in wrapper code" -- the mclapply wrapper marker for an
## abnormally-dead child; it taints the core's whole scheduled share) or
## NULL (SIGKILL before result delivery); both are rejected here.  The
## shapes are captured from the real 200-patient preview run, where 2
## SIGINTed workers left exactly these two slot kinds among 38 healthy
## ones (tests/fixtures/pp40_ppClust.rds).
vilon_pp_slot_bad <- function(slot, ncolBpg) {
  u <- if (is.list(slot) && length(slot) == 1) unlist(slot) else NULL
  is.null(u) || !is.numeric(u) || length(u) != ncolBpg || !all(is.finite(u))
}

## Validate a whole data type's slot list (slot order = patIds order);
## returns the kept slots plus the patient ids of the dropped slots.
vilon_pp_slots_filter <- function(slots, patIds, ncolBpg) {
  bad <- vapply(slots, vilon_pp_slot_bad, logical(1), ncolBpg = ncolBpg)
  list(slots = slots[!bad], badIds = patIds[bad])
}

## --- per-patient BM_gaussian result validation (O25) -----------------------
## A degenerate per-patient bpg (an extreme low-magnitude DE sample: every
## plogis-mapped edge weight within ~1e-5 of 0.5, absent edges exactly 0.5)
## leaves BM_gaussian an adjacency matrix constant to 5 digits and makes
## blockmodels 1.1.5 throw an internal index error inside the call
## (reproduced 2026-12-10 on epu25p389 patient TXHQ11A0163: "attempt to
## select less than one element in get1index", <1 s, every k).  The task
## body must not let that (or a degenerate non-error return) reach the
## memberships selection: which.max over an all-NA ICL is integer(0), and
## x[[0]] is exactly the get1index error that aborted the epu25p389 run
## (task 146) after all 388 other slots had finished.  This helper returns
## the ICL-best selection index, or 0 when the result is unusable; the task
## body then leaves the slot empty and vilon_pp_slots_filter (F1) drops the
## patient with a NOTE and a raw dump, exactly like a dead-worker slot.
vilon_pp_bm_selopt <- function(res1) {
  if (is.null(res1)) return(0L)
  sel <- which.max(res1$ICL)
  if (length(sel) != 1L || is.na(sel) || sel < 1L) return(0L)
  mem <- res1$memberships
  if (is.null(mem) || length(mem) < sel) return(0L)
  if (is.null(mem[[sel]]$Z)) return(0L)
  as.integer(sel)
}

## --- CSV row-name handling ---------------------------------------------------
## base R's read.csv/read.table does NOT promote an unnamed leading column
## to row names (tested in R 4.3.1: quoted/unquoted, with/without header,
## the X column is kept as data).  Input CSVs in the standard layout put
## the feature/sample IDs in the first column with an EMPTY header cell,
## which read.csv reads back as a character column named "" (with
## check.names=FALSE) or "X" (with check.names=TRUE).  This helper
## repairs that: a leading character column with an empty/"X" name, no
## NAs and no duplicates, becomes the row names.
vilon_promote_rownames <- function(d) {
  if (is.data.frame(d) && ncol(d) >= 2 &&
      (identical(colnames(d)[1], "X") || identical(colnames(d)[1], "")) &&
      is.character(d[[1]]) &&
      !any(is.na(d[[1]])) && !anyDuplicated(d[[1]])) {
    rownames(d) <- as.character(d[[1]])
    d[[1]] <- NULL
  }
  d
}
