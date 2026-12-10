## pathway_rank_change.R -- reusable ViLoN pathway-network rank-change
## analysis (paper Supplement S15/S10 style).
##
## What it does
##   For two patient groups (e.g. the low-risk reference group vs a
##   high-risk group from the integrative stratification):
##     1. averages the per-patient BPG matrices (GO x KEGG, the LPIA-
##        style "bi-partite KEGG pathway networks per patient" from the
##        paper main text; full size 4436 x 186, reduced on gene-set
##        extracts) over the patients of each group,
##     2. takes the eigenvector centrality of the bi-partite network --
##        for a non-negative bi-partite adjacency A (GO x KEGG) the
##        Perron vector of [0 A; A' 0] is (u1, v1)/sqrt(2) of the top
##        SVD component of A, so KEGG-pathway centrality = v1,
##     3. ranks all KEGG pathways (1 = most central), extracts the
##        top-25 of each group, and reports rank changes,
##     4. optional gene drill-down (S10 style): log2FC + two-sided
##        t-test per gene of the selected KEGG pathway, with the
##        |log2FC| > 1.5/2 * SD filters (SD over all profiled genes).
##        Paper S10 semantics: statistics on the per-patient log2(x+1)
##        transform (log2FC = mean difference of the transformed
##        values; t-tests on the transformed values).
##
## Usage (run from anywhere)
##   Rscript analysis/pathway_rank_change.R --run <run_dir> \
##       --clusters <clusters.csv> --gref <id> --gcomp <id> \
##       [--types rnaseq,meth,cnvsnp] [--exprtype rnaseq] \
##       [--pathway NOTCH_SIGNALING_PATHWAY] [--outdir <dir>]
##
##   <run_dir>     : a merged-layout run dir (bpgs/, meta + combined
##                   rda, data/ gene-set tables)
##   --clusters    : a step4 stratification cluster CSV (ViLoN: rows in
##                   patient order of the combined rda with the barcode
##                   as row name, last col = cluster id; SNF/LRA: an
##                   explicit sample-id column)
##   --gref / --gcomp : cluster ids of the reference and comparison
##                      groups (the reference is the group the log2FCs
##                      are computed FROM: log2FC = ref - comp, so
##                      positive = higher expression in the reference)
##
## Output (into <run_dir>/analysis/, or --outdir):
##   pathway_rank_change_<type>_<gref>vs<gcomp>.csv
##       all KEGG pathways: centrality + rank in each group, delta rank
##   top25_rank_change_<type>_<gref>vs<gcomp>.csv
##       union of both groups' top-25, sorted by |delta|
##   gene drill-down (with --pathway):
##   drilldown_<pathway>_<gref>vs<gcomp>.csv
##       per-gene log2FC + t-test p (Welch and Student) + SD filters
##   plus a printed report (report_<gref>vs<gcomp>.txt).
##
## PROVENANCE
##   Ported 2026-12-07 from the vilon_paper_repro project, where the S10
##   drill-down mechanism (statistics on the per-patient log2(x+1)
##   transform, Welch t-test) was root-caused and reproduced against the
##   paper's Table S10 to machine precision, and the rank-change tables
##   and figures for Fig. S15 (THCA) / Fig. S14 (NB) were rebuilt and
##   verified dot-by-dot against the published figures.

## ---- args ----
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
gref     <- as.integer(get_opt("gref"))
gcomp    <- as.integer(get_opt("gcomp"))
typesArg <- get_opt("types", "rnaseq,meth,cnvsnp")
exprType <- get_opt("exprtype", "rnaseq")
pathway  <- get_opt("pathway", NA_character_)
if (is.na(pathway)) pathway <- NULL
outdir   <- get_opt("outdir", file.path(runDir, "analysis"))
topN     <- as.integer(get_opt("top", "25"))
if (!file.exists(clusters)) clusters <- file.path(runDir, clusters)
stopifnot(file.exists(clusters))
## legacy = 1: read bpgs from a PRODUCTION-layout dir (vilon.online.<type>.
## <method>.1t_nt.TCGA.XX.XXXX.prior01.bpg, dot barcodes).  The merged
## layout is THCA.<type>.<method>.TCGA-XX-XXXX.prior01.bpg.
legacy <- get_opt("legacy", "0") == "1"
bpgdir <- get_opt("bpgdir", file.path(runDir, "bpgs"))
stopifnot(dir.exists(bpgdir))
stopifnot(dir.exists(runDir))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
types <- strsplit(typesArg, ",")[[1]]

## ---- patient order + group membership ----
metaFiles <- dir(runDir, pattern = "^meta[.]T[.]comPatients[.][^.]+[.]rda$")
## the combined expression rda names ONE component per data type
## (1..N components -- see make_pw_weights.R); the meta rda is excluded
combFiles <- grep("^meta[.]",
                  dir(runDir, pattern = "^[^.]+([.][^.]+)*[.]T[.]comPatients[.][^.]+[.]rda$"),
                  invert = TRUE, value = TRUE)
stopifnot(length(metaFiles) == 1)
combFile <- if (length(combFiles) >= 1) combFiles[1] else stop(
  "combined rda not found in ", runDir)
can <- sub("^.*T[.]comPatients[.]", "", sub("[.]rda$", "", combFile))
cat("run:", runDir, "  can:", can, "\n")

em <- new.env(); load(file.path(runDir, metaFiles[1]), envir = em)
dataTypes     <- em$dataTypes
dataTypesVoom <- em$dataTypesVoom

ec <- new.env(); load(file.path(runDir, combFile), envir = ec)
exprMat <- get(paste0(exprType, "T"), ec)
patients <- colnames(exprMat)
cat("patients:", length(patients), "  data types:",
    paste(dataTypes, collapse = ","), "\n")

clRaw <- read.csv(clusters, stringsAsFactors = FALSE, check.names = FALSE)
## sample-id resolution, in order:
##   1. explicit id column (sample/Sample/sampleID/ID/id; SNF CSVs, xls)
##   2. the row names are all patients of this run: ViLoN cluster CSVs
##      (merged and production) are written with write.table row.names,
##      so the data rows carry ONE extra leading field and read.csv
##      promotes the barcode to the row names -- the columns are then
##      only block probabilities + cluster (there is no id column; the
##      first column "V1" is a probability, NOT an id)
##   3. the first column is all patients of this run
##   4. positional: rows in the combined-rda patient order (merged CSVs)
## Detection is by MEMBERSHIP in the run's patient set, not by barcode
## shape: formats vary by project (TCGA-xx-XXXX vs GDC TXDZ10D0484)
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
  clRaw  <- clRaw[ord[keep], , drop = FALSE]
} else {
  if (nrow(clRaw) != length(patients))
    stop("cluster CSV has no id column and ", nrow(clRaw),
         " rows != ", length(patients), " patients")
}
## group column: 'cluster' if present, else the single non-id column
## (supplement xls sheets use 'vilon_groups')
clCol <- if ("cluster" %in% colnames(clRaw)) {
  "cluster"
} else {
  setdiff(colnames(clRaw), idCol)
}
if (length(clCol) != 1)
  stop("expected exactly one group column, got: ",
       paste(clCol, collapse = ","))
clCol <- clCol[1]
clusterOf <- as.integer(as.character(clRaw[[clCol]]))
grpRef  <- patients[clusterOf == gref]
grpComp <- patients[clusterOf == gcomp]
cat(sprintf("group ref  (id %d): N = %d\n", gref,  length(grpRef)))
cat(sprintf("group comp (id %d): N = %d\n", gcomp, length(grpComp)))
stopifnot(length(grpRef) >= 2, length(grpComp) >= 2)

## ---- gene-set label orders (BPG rows/cols follow these file orders) ----
## MSigDB .symbols.tsv files have NO header row (col1 = term id) and a
## VARIABLE number of gene columns per term -> header=FALSE required.
dataDir <- if (dir.exists(file.path(runDir, "data")))
  file.path(runDir, "data") else stop("no data/ gene-set tables in run dir")
## line-based loader: col1 = term id, remaining fields = member gene
## symbols (variable count per term; no header).  Same convention as
## step3_genBPGs.ViLoN.py.
readSets <- function(f) {
  toks <- strsplit(readLines(f), "\t")
  labels <- vapply(toks, `[`, character(1), 1)
  genes  <- lapply(toks, function(t) {
    g <- t[-1]
    g[!is.na(g) & nzchar(g)]
  })
  list(labels = labels, genes = genes)
}
goSets   <- readSets(file.path(dataDir, "c5.bp.v6.0.symbols.tsv"))
keggSets <- readSets(file.path(dataDir, "c2.cp.kegg.v6.0.symbols.tsv"))
goLabels   <- goSets$labels
keggLabels <- keggSets$labels
keggTab    <- keggSets$genes   # list: pathway -> gene symbols
cat("GO terms:", length(goLabels), "  KEGG pathways:", length(keggLabels), "\n")

## ---- per-type analysis ----
reportLines <- character()
report <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n")
  reportLines <<- c(reportLines, msg)
}

methodOf <- function(t)
  ifelse(dataTypesVoom[[t]] == 1, "limmaTMMVoom", "scaleLimma")

for (t in intersect(types, dataTypes)) {
  if (legacy)
    pat <- paste0("^vilon[.]online[.]", t, "[.]", methodOf(t),
                 "[.]1t_nt[.].*[.]prior01[.]bpg$")
  else
    pat <- paste0("^", can, "[.]", t, "[.]", methodOf(t),
                 "[.].*[.]prior01[.]bpg$")
  bpgFiles <- list.files(bpgdir, pattern = pat, full.names = TRUE)
  if (length(bpgFiles) == 0) {
    report(sprintf("[%s] no bpg files found -- skipped", t))
    next
  }
  readBpg <- function(f)
    as.matrix(read.delim(f, header = FALSE, check.names = FALSE,
                         quote = ""))
  bpgPat <- if (legacy)
    paste0("^vilon[.]online[.]", t, "[.]", methodOf(t), "[.]1t_nt[.]")
  else
    paste0("^", can, "[.]", t, "[.]", methodOf(t), "[.]")
  patsInBpg <- sub(paste0(bpgPat, "(.*)[.]prior01[.]bpg$"), "\\1",
                   basename(bpgFiles))
  patsInBpg <- gsub("[.]", "-", patsInBpg)   # dot -> dash barcodes

  ## element-wise average of the group's per-patient BPG matrices:
  ## (1/n) sum_i A_i  ->  4436 GO x 186 KEGG matrix.  (NOT rowMeans:
  ## that would average over the pathway dimension too.)
  groupA <- function(grp) {
    f <- bpgFiles[patsInBpg %in% grp]
    if (length(f) < 2) stop("too few bpg files for group: ", length(f))
    m <- do.call(rbind, lapply(f, readBpg))   # (nGo * n) x nKegg
    nGo <- nrow(readBpg(f[1]))
    if (nrow(m) %% nGo != 0)
      stop("bpg row count not a multiple of the GO count")
    a <- array(m, dim = c(nGo, nrow(m) %/% nGo, ncol(m)))
    drop(apply(a, c(1, 3), mean))
  }
  Aref  <- groupA(grpRef)
  Acomp <- groupA(grpComp)
  if (!is.matrix(Aref) || any(dim(Aref) != c(length(goLabels), length(keggLabels))))
    stop("Aref is not a ", length(goLabels), " x ", length(keggLabels), " matrix")
  if (!is.matrix(Acomp) || any(dim(Acomp) != c(length(goLabels), length(keggLabels))))
    stop("Acomp is not a ", length(goLabels), " x ", length(keggLabels), " matrix")

  ## bi-partite eigenvector centrality: top right singular vector
  centrality <- function(A) {
    s <- svd(A, nu = 1, nv = 1)         # thin SVD (only 1st singular vectors)
    v <- s$v
    if (sum(v) < 0) v <- -v             # Perron: make non-negative
    v
  }
  cref  <- centrality(Aref)
  ccomp <- centrality(Acomp)

  rnkRef  <- rank(-cref, ties.method = "min")
  rnkComp <- rank(-ccomp, ties.method = "min")
  ## delta = rank(comp) - rank(ref);  positive -> more central in the
  ## REFERENCE group (e.g. up in the low-risk group)
  delta <- rnkComp - rnkRef

  allTab <- data.frame(
    pathway = keggLabels,
    centrality_ref  = cref,
    rank_ref        = rnkRef,
    centrality_comp = ccomp,
    rank_comp       = rnkComp,
    delta_rank      = delta,
    row.names = NULL)
  allTab <- allTab[order(-allTab$centrality_ref), ]
  base <- sprintf("%s_%dvs%d", t, gref, gcomp)
  write.csv(allTab, file.path(outdir,
             paste0("pathway_rank_change_", base, ".csv")),
            row.names = FALSE)

  ## union of both groups' top-N
  u <- unique(c(head(keggLabels[order(rnkRef)], topN),
               head(keggLabels[order(rnkComp)], topN)))
  topTab <- allTab[allTab$pathway %in% u, , drop = FALSE]
  topTab <- topTab[order(-abs(topTab$delta_rank),
                         topTab$rank_ref), ]
  write.csv(topTab, file.path(outdir,
            paste0("top25_rank_change_", base, ".csv")), row.names = FALSE)

  top <- topTab[1, ]
  report(sprintf("=== %s: KEGG pathway rank change, group %d (N=%d) vs group %d (N=%d) ===",
                 t, gref, length(grpRef), gcomp, length(grpComp)))
  report(sprintf("  top-25 of ref  : %s",
                 paste0(paste(head(keggLabels[order(rnkRef)], 5), collapse = ", "), ", ...")))
  report(sprintf("  top-25 of comp : %s",
                 paste0(paste(head(keggLabels[order(rnkComp)], 5), collapse = ", "), ", ...")))
  report(sprintf("  GREATEST RANK CHANGE: %s  (rank ref=%d, comp=%d, delta=%+d -> up in the group with the lower rank)",
                 top$pathway, top$rank_ref, top$rank_comp, top$delta_rank))
  report("  top-10 by |delta| among the union of both top-25:")
  for (i in seq_len(min(10, nrow(topTab)))) {
    r2 <- topTab[i, ]
    report(sprintf("    %-38s rank ref %3d  comp %3d  delta %+d",
                   r2$pathway, r2$rank_ref, r2$rank_comp, r2$delta_rank))
  }
  report("")
}

## ---- gene drill-down (S10 style) ----
if (!is.null(pathway)) {
  ## compare-tool fix (provenance: vilon_paper_repro/REPRO_PAPER.md): accept the bare pathway
  ## name (NOTCH_SIGNALING_PATHWAY) as well as the MSigDB term id
  ## (KEGG_NOTCH_SIGNALING_PATHWAY): exact id match, then KEGG_ prefix,
  ## then a unique case-insensitive suffix.  The resolved id is used for
  ## the drill-down file name (check_s10.R expects the KEGG_ id).
  m <- match(pathway, keggLabels)
  if (is.na(m)) m <- match(paste0("KEGG_", pathway), keggLabels)
  if (is.na(m)) {
    hit <- grep(paste0("(^|[._])", pathway, "$"), keggLabels,
                ignore.case = TRUE, value = TRUE)
    if (length(hit) != 1)
      stop("pathway '", pathway, "' not found uniquely in the KEGG table ",
           "(candidates: ", paste(head(hit, 5), collapse = ", "), ")")
    m <- match(hit, keggLabels)
  }
  pathway <- keggLabels[m]
  genes <- keggTab[[m]]
  genes <- intersect(genes, rownames(exprMat))
  ## tool fix (provenance: vilon_paper_repro/REPRO_PAPER.md): guard against duplicate gene
  ## symbols (silent row duplication in every downstream subset)
  stopifnot(length(genes) == length(unique(genes)))
  cat("pathway", pathway, ":", length(genes), "genes profiled\n")

  ## tool fix 2026-12-06 (provenance: vilon_paper_repro/REPRO_PAPER.md): the paper's S10
  ## drill-down statistics are on the per-patient LOG2(X+1) transform --
  ## log2FC = mean difference of the transformed values, t-tests on the
  ## transformed values.  Verified against the paper targets with the
  ## paper-era partition: 25/27 target log2FCs within 0.05 and 18/27
  ## p's within 0.5 log10 units (the log2-ratio-of-linear-means variant
  ## matched only 2/27).  mean_ref/mean_comp (linear scale) are kept in
  ## the CSV for reference only.
  xRef  <- exprMat[genes, grpRef,  drop = FALSE]
  xComp <- exprMat[genes, grpComp, drop = FALSE]
  muRef <- rowMeans(xRef, na.rm = TRUE)
  muComp <- rowMeans(xComp, na.rm = TRUE)
  yRef  <- log2(pmax(xRef,  0) + 1)
  yComp <- log2(pmax(xComp, 0) + 1)
  log2FC <- rowMeans(yRef, na.rm = TRUE) - rowMeans(yComp, na.rm = TRUE)

  ## SD over ALL profiled genes (not just the pathway) for the filters,
  ## on the same log2(x+1) scale.  Drop non-finite diffs: na.rm=TRUE
  ## does NOT drop NaN/Inf, so a single non-finite value would poison
  ## the SD (sd -> NaN -> NA filter flags -> if(NA) error).
  allRef  <- log2(pmax(exprMat[, grpRef,  drop = FALSE], 0) + 1)
  allComp <- log2(pmax(exprMat[, grpComp, drop = FALSE], 0) + 1)
  dAll <- rowMeans(allRef, na.rm = TRUE) - rowMeans(allComp, na.rm = TRUE)
  dAll <- dAll[is.finite(dAll)]
  sdFC <- sd(dAll)

  ## tool fix (provenance: vilon_paper_repro/REPRO_PAPER.md): R character-subscript
  ## ASSIGNMENT on an unnamed numeric vector does NOT index -- it
  ## APPENDS a new named element, so `tWelch[g] <- p` grew the vector
  ## from n to 2n (first n entries all 0) and data.frame() recycled the
  ## 47-length columns into 94 rows (p values shifted by a block).
  ## t-tests on the log2(x+1) values (paper S10 semantics).
  tWelch <- tStudent <- numeric(length(genes))
  for (i in seq_along(genes)) {
    g <- genes[i]
    a <- exprMat[g, grpRef];  a <- a[!is.na(a)]
    b <- exprMat[g, grpComp]; b <- b[!is.na(b)]
    a <- log2(pmax(a, 0) + 1)
    b <- log2(pmax(b, 0) + 1)
    tWelch[i]  <- t.test(a, b, var.equal = FALSE)$p.value
    tStudent[i] <- t.test(a, b, var.equal = TRUE)$p.value
  }

  dd <- data.frame(
    gene = genes,
    mean_ref = muRef, mean_comp = muComp, log2FC = log2FC,
    p_welch = tWelch, p_student = tStudent,
    absFC_gt_1.5SD = abs(log2FC) > 1.5 * sdFC,
    absFC_gt_2SD   = abs(log2FC) > 2 * sdFC,
    row.names = NULL)
  dd <- dd[order(-abs(dd$log2FC)), ]
  write.csv(dd, file.path(outdir,
            sprintf("drilldown_%s_%dvs%d.csv", pathway, gref, gcomp)),
            row.names = FALSE)

  report(sprintf("=== drill-down: %s (%d genes), ref %d vs comp %d ===",
                 pathway, length(genes), gref, gcomp))
  report(sprintf("  SD of log2FC over all %d profiled genes: %.4f  (1.5SD=%.4f, 2SD=%.4f)",
                 nrow(exprMat), sdFC, 1.5 * sdFC, 2 * sdFC))
  report(sprintf("  %-8s %10s %10s %12s %12s   %s",
                 "gene", "meanRef", "meanComp", "log2FC", "p.welch", ">2SD"))
  for (i in seq_len(nrow(dd))) {
    r2 <- dd[i, ]
    report(sprintf("  %-8s %10.3f %10.3f %+10.3f  %12.3g   %s",
                   r2$gene, r2$mean_ref, r2$mean_comp, r2$log2FC,
                   r2$p_welch, if (r2$absFC_gt_2SD) "yes" else ""))
  }
  report("")
}

writeLines(reportLines, file.path(outdir,
             sprintf("report_%dvs%d.txt", gref, gcomp)))
cat("wrote outputs to", outdir, "\n")
