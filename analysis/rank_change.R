## ============================================================================
## rank_change.R -- pathway-rank-change table and figure between two
## pw-weights group files (paper Fig. S15 / Fig. S14 style).
##
## WHAT IT COMPUTES
##   Given two group files from make_pw_weights.R (rows pre-sorted ascending
##   avgRank, so the PAPER RANK of a pathway = its row index):
##     * top25.G = the first 25 rows of group file G;
##     * union = top25.ref U top25.comp, merged by pathway; a pathway's rank
##       in a group = its position 1..25 if it is in that group's top-25,
##       otherwise the fallback = its FULL-FILE rank (row index) in that
##       group's file;
##     * rk.diff = comp.rk - ref.rk  (positive -> more central in the
##       REFERENCE group);
##     * the table is sorted by |rk.diff| descending;
##     * the DRILLED-DOWN set = pathways with |rk.diff| > thr (paper: 2 for
##       THCA, 5 for NB);
##     * the HIGHLIGHTED pathway = the drilled-down pathway with the best
##       (lowest) rank in the FOCUS group (the group named in the figure
##       title; the operational rule that reproduces BOTH published paper
##       figures).
##   Figure (paper orientation, S15 convention): left = comparison group,
##   right = reference group; each column lists the group's top-25 (rank
##   after/before the name), then the union members outside that top-25 in
##   GRAY with their fallback full-file rank; arrows map each left entry to
##   its position in the right list; the highlighted pathway (red) gets a
##   red arrow.  Rank 1 at the top; three-dot separator below rank 25.
##
## USAGE (run from anywhere)
##   Rscript analysis/rank_change.R --ref <grRef.pw-weights.recomputed.tsv> \
##       --comp <gr2.pw-weights.recomputed.tsv> --tag <NAME> \
##       [--thr 2] [--focus ref|comp] [--top 25] [--outdir <dir>] \
##       [--noplots] [--expect-hl <PATHWAY>]
##
## OUTPUTS (into --outdir)
##   <tag>_rank_change.tsv   union table, sorted |rk.diff| desc
##   <tag>_rank_change.png   paper-style top-25 comparison figure
##   <tag>_rank_change.log   summary incl. the highlighted pathway
##
## PROVENANCE
##   Ported 2026-12-07 from the vilon_paper_repro project
##   (pw_weights/s15_s14_rank_change.R), where the semantics were decoded
##   from the paper-tree consumer (explore.kegg.open.R) and verified dot-
##   by-dot against the published S15/S14 figures (supp. pp. 19 and 22)
##   and the stored 2022 rank tables.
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

refFile  <- get_opt("ref")
compFile <- get_opt("comp")
tag      <- get_opt("tag")
thr      <- as.numeric(get_opt("thr", "2"))
focus    <- get_opt("focus", "ref")
topN     <- as.integer(get_opt("top", "25"))
outdir   <- get_opt("outdir", dirname(normalizePath(refFile)))
noplots  <- get_opt("noplots", "0") == "1"
expectHl <- get_opt("expect-hl", NA_character_)
if (is.na(expectHl)) expectHl <- NULL
stopifnot(focus %in% c("ref", "comp"))
stopifnot(file.exists(refFile), file.exists(compFile))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

## ---- read one group file ------------------------------------------------------
readGroup <- function(f) {
  d <- read.delim(f, header = TRUE, check.names = FALSE,
                  stringsAsFactors = FALSE)
  rn <- d[["pathway"]]
  if (!("avgRank" %in% colnames(d)))
    stop("group file has no avgRank column: ", f)
  if (is.unsorted(d[["avgRank"]], strictly = FALSE))
    stop("group file rows must be pre-sorted ascending avgRank: ", f)
  list(rn = rn, top = rn[seq_len(topN)], rank = setNames(seq_along(rn), rn),
       file = f)
}
ref  <- readGroup(refFile)
comp <- readGroup(compFile)
if (!setequal(ref$rn, comp$rn))
  stop("the two group files cover different pathway sets")

## group label from <can>.<group>.pw-weights.recomputed.tsv
labOf <- function(f) sub("^[^.]+[.]", "", sub("[.]pw-weights[.].*$", "",
                               basename(f)))
labRef  <- labOf(refFile)
labComp <- labOf(compFile)

## ---- the consumer's union table, verbatim semantics --------------------------
rankChangeTable <- function(ref, comp) {
  t2 <- data.frame(pw = comp$top); t2$comp.rk <- seq_len(NROW(t2))
  t0 <- data.frame(pw = ref$top);  t0$ref.rk  <- seq_len(NROW(t0))
  th <- merge(t2, t0, all = TRUE)
  missing <- is.na(th$ref.rk)
  th$ref.rk[missing]  <- ref$rank[th$pw[missing]]
  missing <- is.na(th$comp.rk)
  th$comp.rk[missing] <- comp$rank[th$pw[missing]]
  th$rk.diff <- th$comp.rk - th$ref.rk
  th <- th[order(abs(th$rk.diff), decreasing = TRUE), ]
  th$in.ref.top25  <- th$pw %in% ref$top
  th$in.comp.top25 <- th$pw %in% comp$top
  rownames(th) <- NULL
  th
}
th <- rankChangeTable(ref, comp)
outF <- sprintf("%s_rank_change.tsv", tag)
write.table(th, file.path(outdir, outF), sep = "\t", quote = FALSE,
            row.names = FALSE)

## ---- highlight: best focus-group rank among the drilled-down set ------------
hlIdx <- which(abs(th$rk.diff) > thr)
if (length(hlIdx) == 0) stop("no pathway has |rk.diff| > ", thr,
                             "; raise --thr or check the group files")
## select the drilled-down row with the minimum focus-group rank
rkCol <- if (focus == "ref") "ref.rk" else "comp.rk"
hlRow <- th[hlIdx, ][which.min(th[hlIdx, ][[rkCol]]), ]
if (!is.null(expectHl) && !identical(hlRow$pw, expectHl))
  stop(sprintf("highlight %s != expected %s", hlRow$pw, expectHl),
       call. = FALSE)

## ---- paper-style figure ------------------------------------------------------
figureRanks <- function(L, R, labLeft, labRight, figTitle, highlight = NULL,
                        labels.offset = 0.1, arrow.len = 0.1) {
  old.par <- par(mar = c(1, 1, 3, 1))
  mL <- length(L$main); mR <- length(R$main)
  nL <- mL + length(L$gray$pw)
  nR <- mR + length(R$gray$pw)
  allL <- c(sub("^KEGG_", "", L$main), sub("^KEGG_", "", L$gray$pw))
  allR <- c(sub("^KEGG_", "", R$main), sub("^KEGG_", "", R$gray$pw))
  hl <- sub("^KEGG_", "", highlight)

  ## top-to-bottom index i -> y = n - i + 1 (i = 1 is the topmost row)
  yL <- nL - seq_len(nL) + 1
  yR <- nR - seq_len(nR) + 1

  plot(rep(-.5, nL), yL, pch = 20, cex = 1.0,
       xlim = c(-5.2, 5.2), ylim = c(0, max(nL, nR) + 2),
       axes = FALSE, xlab = "", ylab = "")
  points(rep(.5, nR), yR, pch = 20, cex = 1.0)

  ## separators (three dots) below the top-N, as in the paper
  if (length(L$gray$pw)) points(rep(-.5, 3), (nL - mL) + c(.7, .5, .3),
                                pch = 20, cex = .5, col = "gray40")
  if (length(R$gray$pw)) points(rep(.5, 3), (nR - mR) + c(.7, .5, .3),
                                pch = 20, cex = .5, col = "gray40")

  ## short column headers centred over the dot columns, as in the paper
  ## (left column = L's dots = labLeft, right column = R's dots)
  text(-.5, max(nL, nR) + 1.3, labLeft, pos = 3, cex = 1.2)
  text(.5,  max(nL, nR) + 1.3, labRight, pos = 3, cex = 1.2)
  title(main = figTitle, cex.main = 1.25)

  ## labels: left = "NAME rank", right = "rank NAME"; gray = faded entries
  colL <- ifelse(allL == hl, "red", ifelse(seq_len(nL) > mL, "gray45", "black"))
  colR <- ifelse(allR == hl, "red", ifelse(seq_len(nR) > mR, "gray45", "black"))
  rkL <- c(seq_len(mL), L$gray$rank)
  rkR <- c(seq_len(mR), R$gray$rank)
  text(rep(-.5 - labels.offset, nL), yL, paste(allL, rkL),
       cex = 0.95, pos = 2, col = colL)
  text(rep(.5 + labels.offset, nR), yR, paste(rkR, allR),
       cex = 0.95, pos = 4, col = colR)

  ## arrows: every left entry -> its position in the right list; gray when
  ## either endpoint is a faded (union-outlier) entry, red for the highlight
  a.to.b <- match(allL, allR)
  isHl <- !is.na(a.to.b) & (allL == hl)
  grayEnd <- (seq_len(nL) > mL) | (!is.na(a.to.b) & a.to.b > mR)
  arrows(rep(-.48, nL), yL, rep(.48, nR), yR[a.to.b],
         length = arrow.len, angle = 20,
         col = ifelse(isHl, "red", ifelse(grayEnd, "gray55", "black")))
  par(old.par)
}

logLines <- character(0)
log <- function(...) {
  line <- paste0(...)
  cat(line, "\n")
  logLines <<- c(logLines, line)
}

log(sprintf("== %s ==", tag))
log(sprintf("union rows: %d | drilled down (|rk.diff|>%g): %d",
            nrow(th), thr, length(hlIdx)))
log(sprintf("HIGHLIGHTED (focus=%s): %s  (ref rk %g -> comp rk %g, diff %+g)",
            focus, hlRow$pw,
            hlRow[["ref.rk"]], hlRow[["comp.rk"]], hlRow$rk.diff))
log(sprintf("global max |rk.diff|: %s (%+g) -- %s",
            th[1, "pw"], th[1, "rk.diff"],
            if (identical(th[1, "pw"], hlRow$pw)) "this IS the highlight"
            else "NOT the highlighted one (the highlight is the best focus-"))
if (!identical(th[1, "pw"], hlRow$pw))
  log("     group rank among the drilled-down set)")
for (i in hlIdx)
  log(sprintf("  |diff|>%g: %s: ref %g -> comp %g (%+g)",
              thr, th[i, "pw"], th[i, "ref.rk"], th[i, "comp.rk"],
              th[i, "rk.diff"]))

if (!noplots) {
  ## gray union-outlier entries, ascending fallback rank: per side, the
  ## paper shows that side's own top-25 plus the union members missing
  ## from THAT side, labelled with THAT side's fallback full-file rank
  grayLeft  <- th[!th$in.comp.top25, ]; grayLeft$rank <- grayLeft$comp.rk
  grayRight <- th[!th$in.ref.top25, ];  grayRight$rank <- grayRight$ref.rk
  grayLeft  <- grayLeft[order(grayLeft$rank), ]
  grayRight <- grayRight[order(grayRight$rank), ]
  compSide <- list(main = comp$top, gray = list(pw = grayLeft$pw,
                                                rank = grayLeft$rank))
  refSide  <- list(main = ref$top,  gray = list(pw = grayRight$pw,
                                                rank = grayRight$rank))
  ## paper orientation (S15): left = comparison group, right = reference
  png(file.path(outdir, sprintf("%s_rank_change.png", tag)),
      width = 1650, height = 1500, res = 150)   # 11 x 10 inches at 150 dpi
  figureRanks(compSide, refSide, labLeft = labComp, labRight = labRef,
              figTitle = sprintf("%s: top-%d pathway centrality ranks, %s (comparison) vs %s (reference)",
                                 tag, topN, labComp, labRef),
              highlight = hlRow$pw)
  dev.off()
  log(sprintf("wrote %s_rank_change.png", tag))
}

writeLines(c(
  sprintf("rank change: %s (comparison) vs %s (reference)", labComp, labRef),
  "rank semantics: paper rank = row index of the group file (rows pre-sorted",
  "asc avgRank); top-N rank = position among the file's first N rows;",
  "fallback = full-file rank; rk.diff = comp.rk - ref.rk (>0: more central in ref)",
  "highlight = drilled-down pathway (|rk.diff| > thr) with the best rank in the focus group",
  sprintf("files: %s | %s", basename(refFile), basename(compFile))
), file.path(outdir, sprintf("%s_rank_change.log", tag)))
cat("wrote:", file.path(outdir, sprintf("%s_rank_change.log", tag)), "\nDONE\n")
