## ============================================================================
## make_pw_weights.R -- per-patient pathway weights ("pw-weights") group
## files, paper Fig. S15 / Fig. S14 style, from a merged-pipeline run dir.
##
## WHAT IT COMPUTES
##   For each named patient group (a cluster of the integrative
##   stratification) and each data type, the per-patient 186-way (or, on a
##   reduced gene-set extract, nKegg-way) KEGG-pathway weight vector:
##     1. M = bpg' %*% bpg             (KEGG x KEGG marginal of the patient's
##                                      bipartite KEGG-pathway / GO-process
##                                      graph; bpg cols in c2.cp .tsv order)
##     2. M[M <= 0] <- 0; diag(M) <- 0 (THCA/"raw" recipe; the NB/"plogis"
##                                      recipe additionally applies plogis()
##                                      before step 3 -- see --recipe)
##     3. M is labeled with c2.cp.kegg.v6.0.symbols.ids (ALPHABETICAL order)
##        while the matrix itself stays in .tsv order.  This label shuffle is
##        part of the frozen producer's recipe (the stored value under name
##        n is the centrality of the pathway at position match(n, ids) in
##        .tsv order) and is kept here so results stay comparable with the
##        paper's stored files.  Within a group file the labels are
##        self-consistent, so the shuffle cancels in every downstream
##        quantity (avgRank, top-25, rank changes).
##     4. eigenvector centrality of the weighted undirected KEGG-KEGG
##        graph = the Perron eigenvector of the symmetric non-negative M
##        (LAPACK symmetric eigensolver, bit-reproducible; max absolute
##        component == 1, as in the paper's igraph evcent output).
##   Group file layout: one column per (patient x type), block k = type k,
##   patients in the run's canonical order (the combined rda's column
##   order), plus:
##     avgRank[pathway] = rowMeans(apply(W, 2, function(v) rank(-v)))
##   (per-sample descending ranks, ties averaged, row means).  The file's
##   rows are pre-sorted ascending avgRank (ties keep alphabetical order),
##   so the PAPER RANK of a pathway = its row index (1-based).
##
## GROUP MEMBERSHIP
##   Groups are cluster ids of a step4 stratification CSV:
##   results/integrated_stratification_<method>.<k>.clusters.csv (ViLoN,
##   SNF or LRAcluster layout; the script resolves patient ids the same way
##   pathway_rank_change.R does: explicit id column, barcode row names,
##   barcode first column, or positional).
##
## USAGE (run from anywhere)
##   Rscript analysis/make_pw_weights.R --run <run_dir> \
##       --clusters <clusters.csv> --groups "grRef=1,gr2=2" \
##       [--types rnaseq,meth] [--recipe raw] [--outdir <dir>] \
##       [--bpgdir <dir>] [--cores 1]
##     --run       a merged-layout run dir (bpgs/, meta rda, combined rda,
##                 data/ gene-set tables)
##     --clusters  a step4 stratification cluster CSV inside the run dir
##     --groups    comma list of name=cluster-id pairs (>= 1)
##     --types     data-type blocks, in block order (default: all the run's
##                 data types, in meta order)
##     --recipe    raw   = THCA producer (centrality on the raw M; the
##                           paper's main-tree recipe)
##                 plogis = NB producer (plogis(M) before centrality)
##     --outdir    default <run_dir>/analysis
##     --cores     workers for the per-patient loop (default 1; single-
##                 threaded BLAS env as per the runbook for reproducibility)
##
## OUTPUTS (into --outdir)
##   <can>.<group>.pw-weights.recomputed.tsv  (pathway | weight cols | avgRank)
##   make_pw_weights.log
##
## PROVENANCE
##   Ported 2026-12-07 from the vilon_paper_repro project (make_pw_weights_
##   THCA.R / make_pw_weights_NB.R), where the recipe was decoded from the
##   2022 paper-tree producers and verified against aaldoshin's stored
##   2022-06-06 files: THCA recomputed from merged-pipeline bpgs to
##   <= 1.1e-11 (all weight cols); NB to <= 3.9e-15 / 5.1e-13 (avgRank).
##   The production-vintage verification (and the disease-specific bpg
##   naming it needs) stays in that project; this script is the merged-
##   layout generalization for NEW data.  One deliberate difference: the
##   centrality step uses LAPACK's symmetric eigensolver instead of
##   igraph's evcent.  Verified 2026-12-08 against evcent on bpg-derived
##   M: values agree to <= 3.2e-15 (all 24 toy bpgs) and <= 1.1e-14
##   (all 343 x 2 production THCA bpgs), with identical rank orders in
##   both sets; against the paper-era evcent-recomputed group files the
##   label-shuffle file layout matches to <= 4.3e-15, so the stored-file
##   verification above carries over.  The eigensolver is bit-reproducible
##   across runs, which the paper producer's ARPACK-based evcent is not
##   (random start vector, last-ulp jitter between runs).
## ============================================================================

args <- commandArgs(trailingOnly = TRUE)
get_opt <- function(name, def = NULL) {
  i <- grep(paste0("^--", name, "$"), args)
  if (length(i) == 0) {
    if (is.null(def)) stop("missing required option --", name)
    return(def)
  }
  if (i[1] + 1 > length(args)) stop("option --", name, " needs a value")
  args[i[1] + 1]
}

runDir   <- get_opt("run")
clusters <- get_opt("clusters")
groupsArg <- get_opt("groups")
typesArg <- get_opt("types", NULL)
recipe   <- get_opt("recipe", "raw")
outdir   <- get_opt("outdir", file.path(runDir, "analysis"))
bpgdir   <- get_opt("bpgdir", file.path(runDir, "bpgs"))
cores    <- max(1L, as.integer(get_opt("cores", "1")))
stopifnot(recipe %in% c("raw", "plogis"))
stopifnot(dir.exists(runDir), dir.exists(bpgdir))
if (!file.exists(clusters)) clusters <- file.path(runDir, clusters)
stopifnot(file.exists(clusters))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

## ---- code root (for the data/ fallback) ------------------------------------
## VILON_ROOT, else the parent of this script's own dir (analysis/), else CWD.
codeRoot <- Sys.getenv("VILON_ROOT", unset = NA_character_)
if (is.na(codeRoot) || !dir.exists(file.path(codeRoot, "data"))) {
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (length(f)) {
    d <- dirname(normalizePath(sub("^--file=", "", f[1])))
    p <- dirname(d)
    if (dir.exists(file.path(p, "data"))) codeRoot <- p
  }
}
if (is.na(codeRoot) || !dir.exists(file.path(codeRoot, "data"))) {
  if (dir.exists(file.path(getwd(), "data"))) codeRoot <- getwd()
  else stop("cannot locate the code root's data/ (set VILON_ROOT)")
}

## ---- gene-set label orders (BPG cols follow the c2.cp .tsv order) ----------
## Same resolution as step3: the run dir's data/ first (both files), the
## code root's data/ as fallback.  Line-based loader: col1 = term id, the
## remaining fields = member gene symbols (variable count per line, no
## header).  read.table WITHOUT fill=TRUE must NOT be used on these files:
## the line lengths vary, and read.table's default record-merging would
## splice short lines together.
readSets <- function(f) {
  toks <- strsplit(readLines(f), "\t")
  vapply(toks, `[`, character(1), 1)
}
dataDir <- if (dir.exists(file.path(runDir, "data")) &&
              file.exists(file.path(runDir, "data", "c5.bp.v6.0.symbols.tsv")) &&
              file.exists(file.path(runDir, "data", "c2.cp.kegg.v6.0.symbols.tsv")))
  file.path(runDir, "data") else file.path(codeRoot, "data")
kegg_tsv <- readSets(file.path(dataDir, "c2.cp.kegg.v6.0.symbols.tsv"))
kegg_ids <- readSets(file.path(dataDir, "c2.cp.kegg.v6.0.symbols.ids"))
nKegg    <- length(kegg_ids)
stopifnot(length(kegg_tsv) == nKegg, setequal(kegg_tsv, kegg_ids))

## ---- run context ------------------------------------------------------------
metaFiles <- dir(runDir, pattern = "^meta[.]T[.]comPatients[.][^.]+[.]rda$")
## the combined expression rda names ONE component per data type
## (<type>[.type...][.]T[.]comPatients[.]<can>.rda): 1..N components, so
## the pattern must not hard-code a 3-type name (the 3-type test toy
## masked the hard-coding); the meta rda is excluded
combFiles <- grep("^meta[.]",
                  dir(runDir, pattern = "^[^.]+([.][^.]+)*[.]T[.]comPatients[.][^.]+[.]rda$"),
                  invert = TRUE, value = TRUE)
stopifnot(length(metaFiles) == 1, length(combFiles) >= 1)
em <- new.env(); load(file.path(runDir, metaFiles[1]), envir = em)
can          <- sub("^.*T[.]comPatients[.]", "", sub("[.]rda$", "", metaFiles[1]))
dataTypes    <- em$dataTypes
dataTypesVoom <- em$dataTypesVoom
ec <- new.env(); load(file.path(runDir, combFiles[1]), envir = ec)
patients <- colnames(get(paste0(dataTypes[1], "T"), ec))
cat("run:", runDir, "  can:", can, "  patients:", length(patients),
    "  nKegg:", nKegg, "\n")

types <- if (is.null(typesArg)) dataTypes else intersect(strsplit(typesArg, ",")[[1]], dataTypes)
stopifnot(length(types) > 0)
methodOf <- function(t)
  ifelse(dataTypesVoom[[t]] == 1, "limmaTMMVoom", "scaleLimma")

## ---- group membership (same id resolution as pathway_rank_change.R) --------
clRaw <- read.csv(clusters, stringsAsFactors = FALSE, check.names = FALSE)
idCol <- intersect(c("sample", "Sample", "sampleID", "ID", "id"),
                   colnames(clRaw))
ids <- NULL
if (length(idCol) > 0) {
  ids <- gsub("[.]", "-", as.character(clRaw[[idCol[1]]]))
} else {
  rwn <- as.character(rownames(clRaw))
  ## id detection by membership in THIS RUN's patient set, not by
  ## barcode shape: barcode formats vary by project (TCGA-xx-XXXX vs
  ## GDC TXDZ10D0484), while "is a patient of this run" is invariant
  inRun <- function(v)
    length(v) > 0 &&
      all(gsub("[.]", "-", as.character(v)) %in%
          gsub("[.]", "-", patients))
  if (length(rwn) == nrow(clRaw) && inRun(rwn)) {
    ids <- gsub("[.]", "-", rwn)
  } else if (inRun(as.character(clRaw[[1]]))) {
    ids <- gsub("[.]", "-", as.character(clRaw[[1]]))
  }
}
if (!is.null(ids)) {
  ord <- match(patients, ids)
  if (any(is.na(ord)))
    cat(sprintf("NOTE: %d patients absent from the cluster file\n      (clinical-filtered); they are excluded\n",
                sum(is.na(ord))))
  keep <- !is.na(ord)
  patients <- patients[keep]
  clRaw <- clRaw[ord[keep], , drop = FALSE]
} else {
  if (nrow(clRaw) != length(patients))
    stop("cluster CSV has no id column and ", nrow(clRaw),
         " rows != ", length(patients), " patients")
}
clCol <- if ("cluster" %in% colnames(clRaw)) "cluster" else setdiff(colnames(clRaw), idCol)
if (length(clCol) != 1)
  stop("expected exactly one group column, got: ", paste(clCol, collapse = ","))
clusterOf <- as.integer(as.character(clRaw[[clCol[1]]]))

gpairs <- strsplit(groupsArg, ",")[[1]]
if (!all(grepl("^[^=,]+=[^=,]+$", gpairs)))
  stop("--groups must be a comma list of name=cluster-id pairs")
groups <- lapply(gpairs, function(p) {
  nm <- sub("[=].*$", "", p); id <- as.integer(sub("^.*[=]", "", p))
  pts <- patients[clusterOf == id]
  if (length(pts) == 0)
    stop(sprintf("group '%s': no patient has cluster id %d in %s",
                 nm, id, basename(clusters)))
  list(name = nm, id = id, pts = pts)
})

## ---- the producer recipe -----------------------------------------------------
evc <- function(bpgFile) {
  A <- as.matrix(read.table(bpgFile, sep = "\t", header = FALSE,
                            check.names = FALSE))
  stopifnot(ncol(A) == nKegg)
  M <- crossprod(A)                       # KEGG-KEGG (.tsv order)
  if (recipe == "raw") M[M <= 0] <- 0 else M[M < 0] <- 0
  diag(M) <- 0
  if (recipe == "plogis") { M <- plogis(M); diag(M) <- 0 }
  if (!any(M > 0))
    stop("pw-weights: ", basename(bpgFile),
         " yields an empty KEGG x KEGG marginal (all-zero bpg)")
  rownames(M) <- kegg_ids                 # the producer's label shuffle
  colnames(M) <- kegg_ids
  ## eigenvector centrality of the weighted undirected KEGG-KEGG graph =
  ## the Perron (dominant) eigenvector of the symmetric non-negative M.
  ## Computed with LAPACK's symmetric eigensolver (eigen(symmetric=TRUE)):
  ## bit-reproducible across runs.  The paper's frozen producer used
  ## igraph's evcent (ARPACK, random start vector); on bpg-derived M the
  ## two agree to <= 1.1e-14 in value (toy: <= 3.2e-15) and give
  ## identical rank orders (verified 2026-12-08 on all 24 toy bpgs and
  ## all 343 x 2 production THCA bpgs), but evcent's run-to-run last-ulp
  ## jitter would break byte-identical re-runs of this script.  Normalization: max component
  ## == 1, non-negative (as evcent's), so the written weights stay on the
  ## paper's scale.
  ##
  ## Reducibility subtleties (bpg-derived M often has isolated KEGG nodes
  ## / disconnected components; the Perron vector has EXACT zeros outside
  ## the dominant component):
  ##   * the eigenvector's sign is arbitrary, and `max(v) < 0` is a broken
  ##     guard: with exact zeros present, max(v) == 0 even when every
  ##     non-zero component is negative (observed on a toy bpg -- dsyevr
  ##     returned the exact negated Perron vector, residual 6.5e-18).
  ##     The sign is therefore fixed on the largest |component|, and an
  ##     O(1) negative mass would mean a non-simple top eigenvalue.
  ##   * the raw solver output leaks subnormal (~1e-45) noise into the
  ##     zero components, which splits the exact zero tie in the
  ##     downstream rank() and shifts the averaged ranks of last-placed
  ##     pathways (up to ~5 on the 40-way toy; evcent can do the same via
  ##     its ARPACK tolerance).  We restore the mathematical truth: exact
  ##     zeros outside the dominant component (the connected component of
  ##     M's support that carries the Perron mass).
  E <- eigen(M, symmetric = TRUE)         # eigenvalues sorted descending
  ## degenerate top eigenvalue (two disconnected KEGG components with
  ## equal spectral radius): the Perron vector is then not unique and
  ## neither solver reproduces a well-defined centrality.  Catch it on
  ## the eigenvalue gap itself -- the eigenvector-based checks below can
  ## miss it (dsyevr may return a single-component member of the
  ## 2-D eigenspace).  The relative gap on bpg-derived M is >= 0.07
  ## (toy) or better, so 1e-8 is 8+ orders of magnitude above solver
  ## error and far below any real gap.
  if (E$values[2] / E$values[1] > 1 - 1e-8)
    stop("pw-weights: top eigenvalue degenerate (lambda2/lambda1 = ",
         signif(E$values[2] / E$values[1], 4), ") -- the centrality is ",
         "not well-defined; inspect the bpg's KEGG component structure")
  v <- E$vectors[, 1]
  i <- which.max(abs(v))
  if (v[i] < 0) v <- -v
  if (min(v) < -1e-8)
    stop("pw-weights: dominant eigenvector has O(1) negative components; ",
         "the top eigenvalue is not simple -- inspect the bpg's KEGG ",
         "component structure")
  ## connected components of the support of M (base-R worklist; n <= 186)
  adj  <- (M != 0)
  comp <- integer(nKegg)
  for (s in seq_len(nKegg)) {
    if (comp[s] != 0L) next
    cid <- max(comp) + 1L
    wl  <- s
    while (length(wl)) {
      u  <- wl[length(wl)]; wl <- wl[-length(wl)]
      if (comp[u] != 0L) next
      comp[u] <- cid
      wl <- c(wl, which(adj[u, ] & comp == 0L))
    }
  }
  mass <- tapply(abs(v), comp, sum) / sum(abs(v))
  if (sum(mass > 1e-6) > 1L)
    stop("pw-weights: Perron mass spread over ", sum(mass > 1e-6),
         " KEGG components (tied top eigenvalues) -- the centrality is ",
         "not well-defined; inspect the bpg's KEGG component structure")
  v[comp != which.max(mass)] <- 0         # exact zeros off the dominant
  v <- pmax(v, 0)                         # clamp subnormal solver noise
  v <- v / max(v)                         # (leaves the dominant component
  setNames(v, kegg_ids)                   #  == 1)
}

## bpg naming (merged layout): <can>.<type>.<method>.<barcode>.prior01.bpg
bpgOf <- function(tp, bc)
  file.path(bpgdir, sprintf("%s.%s.%s.%s.prior01.bpg",
                            can, tp, methodOf(tp), bc))

## ---- one group file ----------------------------------------------------------
processGroup <- function(gr) {
  n <- length(gr$pts)
  t0 <- Sys.time()
  res <- NULL
  for (tp in types)
    if (!all(file.exists(vapply(gr$pts, bpgOf, character(1), tp = tp))))
      stop(sprintf("group '%s' (%s): missing bpg file(s) for %s:\n  %s",
                   gr$name, basename(clusters), tp,
                   paste(gr$pts[!vapply(gr$pts, function(bc)
                            file.exists(bpgOf(tp, bc)), logical(1))],
                         collapse = "\n  ")))
  ## per patient x type, canonical patient order, parallel over patients
  f1 <- function(i) {
    bc <- gr$pts[i]
    v <- list()
    for (tp in types) v[[tp]] <- evc(bpgOf(tp, bc))
    v
  }
  res <- if (cores > 1L) {
    suppressMessages(library(parallel))
    m <- mclapply(seq_len(n), f1, mc.cores = cores)
  } else lapply(seq_len(n), f1)
  names(res) <- gr$pts
  bad <- Filter(function(x) any(vapply(x, function(v) any(!is.finite(v)), TRUE)),
                res)
  if (length(bad)) stop("group '", gr$name, "': non-finite weight vectors for: ",
                        paste(names(bad), collapse = ", "))
  cat(sprintf("[%s] %d patients x %d types (%s) computed in %s\n",
              gr$name, n, length(types), paste(types, collapse = ","),
              format(Sys.time() - t0)))

  ## assemble: block k = type k, patients in canonical order
  W <- matrix(NA_real_, nrow = nKegg, ncol = length(types) * n,
              dimnames = list(kegg_ids,
                              do.call(c, lapply(types, function(tp) gr$pts))))
  for (b in seq_along(types)) {          # block b = type b, patients in order
    tp <- types[b]
    for (i in seq_len(n))
      W[, (b - 1) * n + i] <- res[[gr$pts[i]]][[tp]][kegg_ids]
  }

  ## avgRank (paper mechanism) + pre-sort ascending avgRank (paper rank =
  ## row index; ties keep the .ids-alphabetical order)
  aR  <- rowMeans(apply(W, 2, function(v) rank(-v)))
  ord <- order(aR)
  list(name = gr$name, id = gr$id, W = W[ord, , drop = FALSE],
       aR = aR[ord], n = n, patients = gr$pts)
}

## ---- run ---------------------------------------------------------------------
outs <- lapply(groups, processGroup)
for (o in outs) {
  f <- file.path(outdir, sprintf("%s.%s.pw-weights.recomputed.tsv",
                                 can, o$name))
  d <- cbind(data.frame(pathway = rownames(o$W), row.names = NULL),
             as.data.frame(o$W))
  d$avgRank <- o$aR
  write.table(d, f, sep = "\t", quote = FALSE, row.names = FALSE)
  cat("wrote:", f, "\n")
}

writeLines(c(
  "make_pw_weights (merged-layout, analysis/)",
  sprintf("run dir:   %s", runDir),
  sprintf("clusters:  %s", basename(clusters)),
  sprintf("groups:    %s",
           paste(vapply(outs, function(o)
                        sprintf("%s (cluster %d, n=%d)", o$name, o$id, o$n),
                        character(1)), collapse = ", ")),
  sprintf("types:     %s (blocks, in this order)", paste(types, collapse = ",")),
  sprintf("recipe:    %s", recipe),
  sprintf("nKegg:     %d (gene sets from %s)", nKegg, dataDir),
  "avgRank = rowMeans(apply(W,2,function(v) rank(-v)));",
  "file rows pre-sorted ascending avgRank; paper rank = row index"
), file.path(outdir, "make_pw_weights.log"))
cat("wrote:", file.path(outdir, "make_pw_weights.log"), "\nDONE\n")
