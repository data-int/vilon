# ---------------------------------------------------------------------------
# analysis/ -- the paper-style supplementary analyses (S10/S15/S14 routes),
# gated end-to-end on the 3-type toy (case A): 8 patients x 3 data types,
# ViLoN k=2 groups 1 vs 2 (4 patients each).
#
# The scripts are the documented route to the paper's supplementary
# outputs on new data (MERGE_NOTES O21).  Verification of the PAPER
# targets themselves (the stored 2022 files, the published figures)
# lives in the companion vilon_paper_repro project; this file gates the
# MERGED-LAYOUT mechanics: group-file structure (twin type blocks,
# canonical patient order, ascending avgRank, paper rank = row index),
# the rank-change union-table identities, the drill-down semantics, and
# determinism.
# ---------------------------------------------------------------------------

run_analysis <- function(cd, out, script, argstr, errname = "analysis.err") {
  st <- run_cmd(cd, paste0("Rscript ", shq(file.path(REPO, "analysis", script)),
                           " ", argstr, " --outdir ", shq(out)),
                file.path(out, errname),
                extra_env = vilon_ver_env(REPO))
  if (st != 0) {
    cat(readLines(file.path(out, errname), warn = FALSE), sep = "\n")
    stop(sprintf("analysis/%s failed (status %d): %s", script, st, argstr))
  }
  invisible(NULL)
}

read_tsv <- function(f)
  read.delim(f, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)

test_that("analysis/make_pw_weights builds S15-style group files on case A", {
  cd  <- ensure_a("step4lra")
  out <- file.path(cd, "analysis_test_pw")
  unlink(out, recursive = TRUE); dir.create(out)
  argstr <- paste0("--run ", shq(cd),
                   " --clusters results/integrated_stratification_ViLoN.2.clusters.csv",
                   " --groups \"grRef=1,gr2=2\" --types rnaseq,meth")
  run_analysis(cd, out, "make_pw_weights.R", argstr)

  nKegg <- length(scan(file.path(cd, "data", "c2.cp.kegg.v6.0.symbols.ids"),
                       what = "", quiet = TRUE))
  cl <- read.csv(file.path(cd, "results",
                 "integrated_stratification_ViLoN.2.clusters.csv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
  g1 <- as.character(rownames(cl)[cl[["cluster"]] == 1])
  g2 <- as.character(rownames(cl)[cl[["cluster"]] == 2])

  npt <- c(grRef = length(g1), gr2 = length(g2))   # patients per group
  for (g in c("grRef", "gr2")) {
    f <- file.path(out, sprintf("THCA.%s.pw-weights.recomputed.tsv", g))
    expect_true(file.exists(f), label = paste0("group file ", g))
    d <- read_tsv(f)
    expect_equal(nrow(d), nKegg, label = paste0(g, ": nKegg rows"))
    expect_equal(ncol(d), 1 + 2 * npt[[g]] + 1,
                 label = paste0(g, ": pathway + 2 twin blocks + avgRank"))
    cn <- colnames(d)[-1]
    expect_true(identical(cn[seq_len(npt[[g]])],
                          cn[(npt[[g]] + 1):(2 * npt[[g]])]),
                label = paste0(g, ": twin type blocks, same patient order"))
    expect_false(is.unsorted(d[["avgRank"]], strictly = FALSE),
                 label = paste0(g, ": rows pre-sorted ascending avgRank"))
    w <- as.matrix(d[, seq(2, ncol(d) - 1)])
    expect_true(all(is.finite(w)), label = paste0(g, ": finite weights"))
    ## Perron (dominant) eigenvector of a non-negative matrix is
    ## non-negative, and the producer normalizes each column to
    ## max-abs-1 (a sign flip would show up as max <= 0 here)
    expect_true(all(w >= 0), label = paste0(g, ": non-negative Perron weights"))
    expect_equal(as.numeric(apply(w, 2, max)), rep(1, ncol(w)),
                 label = paste0(g, ": per-column max-abs-1 normalization"))
  }
  ## canonical (combined-rda) patient order == the cluster CSV row order
  d1 <- read_tsv(file.path(out, "THCA.grRef.pw-weights.recomputed.tsv"))
  expect_equal(colnames(d1)[seq(2, 1 + length(g1))], g1,
               label = "grRef block 1 = cluster-1 patients in run order")
  d2 <- read_tsv(file.path(out, "THCA.gr2.pw-weights.recomputed.tsv"))
  expect_equal(colnames(d2)[seq(2, 1 + length(g2))], g2,
               label = "gr2 block 1 = cluster-2 patients in run order")

  ## determinism: a second run into a fresh dir is byte-identical
  out2 <- file.path(cd, "analysis_test_pw2")
  unlink(out2, recursive = TRUE); dir.create(out2)
  run_analysis(cd, out2, "make_pw_weights.R", argstr)
  for (g in c("grRef", "gr2")) {
    f1 <- file.path(out,  sprintf("THCA.%s.pw-weights.recomputed.tsv", g))
    f2 <- file.path(out2, sprintf("THCA.%s.pw-weights.recomputed.tsv", g))
    expect_identical(readLines(f1, warn = FALSE), readLines(f2, warn = FALSE),
                     label = paste0(g, ": deterministic re-run"))
  }
})

test_that("analysis/make_pw_weights accepts SNF-format cluster CSVs", {
  cd  <- ensure_a("step4lra")
  out <- file.path(cd, "analysis_test_snf")
  unlink(out, recursive = TRUE); dir.create(out)
  s <- read.csv(file.path(cd, "results",
               "integrated_stratification_SNF.2.clusters.csv"),
                check.names = FALSE, stringsAsFactors = FALSE)
  n1 <- sum(s[["int"]] == 1)
  expect_gte(n1, 1, label = "SNF k=2 has a non-empty cluster 1")
  argstr <- paste0("--run ", shq(cd),
                   " --clusters results/integrated_stratification_SNF.2.clusters.csv",
                   " --groups \"snfg1=1\" --types cnvsnp")
  run_analysis(cd, out, "make_pw_weights.R", argstr)
  d <- read_tsv(file.path(out, "THCA.snfg1.pw-weights.recomputed.tsv"))
  expect_equal(nrow(d), 40, label = "nKegg rows")
  expect_equal(ncol(d), 1 + n1 + 1, label = "pathway + 1 type block + avgRank")
  expect_false(is.unsorted(d[["avgRank"]], strictly = FALSE),
               label = "ascending avgRank")
})

test_that("analysis/rank_change rebuilds the S15-style union table", {
  cd  <- ensure_a("step4lra")
  out <- file.path(cd, "analysis_test_rc")
  unlink(out, recursive = TRUE); dir.create(out)
  argstr <- paste0("--run ", shq(cd),
                   " --clusters results/integrated_stratification_ViLoN.2.clusters.csv",
                   " --groups \"grRef=1,gr2=2\" --types rnaseq,meth")
  run_analysis(cd, out, "make_pw_weights.R", argstr)   # group files into OUT
  rc <- paste0("--ref ",
               shq(file.path(out, "THCA.grRef.pw-weights.recomputed.tsv")),
               " --comp ",
               shq(file.path(out, "THCA.gr2.pw-weights.recomputed.tsv")),
               " --tag t9 --thr 2 --focus ref --noplots 1")
  run_analysis(cd, out, "rank_change.R", rc, errname = "rank_change.err")

  th <- read_tsv(file.path(out, "t9_rank_change.tsv"))
  expect_true(all(c("pw", "comp.rk", "ref.rk", "rk.diff",
                    "in.ref.top25", "in.comp.top25") %in% colnames(th)),
              label = "union table columns")
  expect_equal(nrow(th), length(unique(th[["pw"]])), label = "one row per pathway")
  expect_lte(nrow(th), 50, label = "union of two top-25s")
  expect_gte(nrow(th), 25, label = "at least one top-25")
  expect_equal(th[["rk.diff"]], th[["comp.rk"]] - th[["ref.rk"]],
               label = "rk.diff = comp.rk - ref.rk")
  expect_equal(abs(th[["rk.diff"]]), sort(abs(th[["rk.diff"]]), decreasing = TRUE),
               label = "sorted by |rk.diff| descending")
  expect_true(all(th[["ref.rk"]][th[["in.ref.top25"]]] <= 25),
              label = "top-25 membership => rank <= 25")
  expect_true(all(th[["ref.rk"]][!th[["in.ref.top25"]]] > 25),
              label = "non-top-25 ref ranks use the fallback (> 25)")
  expect_true(all(th[["comp.rk"]][!th[["in.comp.top25"]]] > 25),
              label = "non-top-25 comp ranks use the fallback (> 25)")
  expect_true(file.exists(file.path(out, "t9_rank_change.log")),
              label = "summary log written")

  ## figure path (png device): run once WITHOUT --noplots
  rc2 <- paste0("--ref ",
                shq(file.path(out, "THCA.grRef.pw-weights.recomputed.tsv")),
                " --comp ",
                shq(file.path(out, "THCA.gr2.pw-weights.recomputed.tsv")),
                " --tag t9f --thr 2 --focus ref")
  run_analysis(cd, out, "rank_change.R", rc2, errname = "rank_change_fig.err")
  png <- file.path(out, "t9f_rank_change.png")
  expect_true(file.exists(png), label = "figure written")
  expect_gt(file.size(png), 1e4, label = "figure non-trivial")

  ## --names: a <pathway>\t<name> map annotates the figure; the
  ## highlighted pathway is always named.  The no-names figure must
  ## stay byte-identical on re-run (the paper route is untouched).
  nam <- file.path(out, "toy_names.tsv")
  thf <- read_tsv(file.path(out, "t9f_rank_change.tsv"))
  writeLines(paste0(thf[["pw"]], "\ttoy name for ", thf[["pw"]]), nam)
  rc3 <- paste0("--ref ",
                shq(file.path(out, "THCA.grRef.pw-weights.recomputed.tsv")),
                " --comp ",
                shq(file.path(out, "THCA.gr2.pw-weights.recomputed.tsv")),
                " --tag t9fn --thr 2 --focus ref",
                " --names ", shq(nam), " --names-thr 2")
  run_analysis(cd, out, "rank_change.R", rc3, errname = "rank_change_names.err")
  expect_true(file.exists(file.path(out, "t9fn_rank_change.png")),
              label = "named figure written")
  lg <- readLines(file.path(out, "t9fn_rank_change.log"), warn = FALSE)
  expect_true(any(grepl("^named figure: [1-9]", lg)),
              label = "log reports annotated entries")
  out3 <- file.path(cd, "analysis_test_rc3")
  unlink(out3, recursive = TRUE); dir.create(out3)
  run_analysis(cd, out3, "rank_change.R", rc2, errname = "rank_change_fig.err")
  png3 <- file.path(out3, "t9f_rank_change.png")
  expect_identical(readBin(png, "raw", file.size(png)),
                   readBin(png3, "raw", file.size(png3)),
                   label = "no-names figure byte-identical across re-runs")
})

test_that("analysis/pathway_rank_change does the S10-style drill-down", {
  cd  <- ensure_a("step4lra")
  out <- file.path(cd, "analysis_test_prc")
  unlink(out, recursive = TRUE); dir.create(out)
  combFile <- dir(cd, pattern = "^[^.]+[.][^.]+[.][^.]+[.]T[.]comPatients[.][^.]+[.]rda$")
  ec <- new.env(); load(file.path(cd, combFile[1]), envir = ec)
  toks <- strsplit(readLines(file.path(cd, "data", "c2.cp.kegg.v6.0.symbols.tsv")),
                   "\t")
  labels <- vapply(toks, `[`, character(1), 1)
  genes  <- lapply(toks, function(t) { g <- t[-1]; g[!is.na(g) & nzchar(g)] })
  hits <- vapply(genes, function(g)
             length(intersect(g, rownames(get("rnaseqT", ec)))) >= 3,
             logical(1))
  expect_true(any(hits), label = "toy has a pathway with >= 3 profiled genes")
  pw <- labels[hits][1]   # deterministic: file order of the c2 extract

  argstr <- paste0("--run ", shq(cd),
                   " --clusters results/integrated_stratification_ViLoN.2.clusters.csv",
                   " --gref 1 --gcomp 2 --types rnaseq,meth,cnvsnp --exprtype rnaseq",
                   " --pathway ", shq(pw))
  run_analysis(cd, out, "pathway_rank_change.R", argstr)

  nKegg <- length(scan(file.path(cd, "data", "c2.cp.kegg.v6.0.symbols.ids"),
                       what = "", quiet = TRUE))
  for (t in c("rnaseq", "meth", "cnvsnp")) {
    d <- read.csv(file.path(out, sprintf("pathway_rank_change_%s_1vs2.csv", t)),
                  stringsAsFactors = FALSE)
    expect_equal(nrow(d), nKegg, label = paste0(t, ": all KEGG pathways"))
    ## rank semantics (ties.method="min"): the file rows are pre-sorted
    ## descending centrality_ref, so rank_ref is non-decreasing along the
    ## file, and the top row is rank 1.  (Not asserted as a strict
    ## permutation: exact centrality ties -- common on the sparse cnvsnp
    ## toy -- take tied ranks; and write.csv rounds centralities to 7
    ## significant digits, so the ranks are not re-derivable from the
    ## read-back values.)
    expect_true(all(diff(d[["rank_ref"]]) >= 0),
                label = paste0(t, ": rank_ref non-decreasing along desc centrality_ref"))
    expect_equal(d[["rank_ref"]][1], 1, label = paste0(t, ": top pathway is rank 1 (ref)"))
    expect_equal(min(d[["rank_comp"]]), 1, label = paste0(t, ": rank_comp attains 1"))
    expect_true(all(d[["rank_ref"]] >= 1 & d[["rank_ref"]] <= nKegg),
                label = paste0(t, ": rank_ref in 1..nKegg"))
    expect_true(all(d[["rank_comp"]] >= 1 & d[["rank_comp"]] <= nKegg),
                label = paste0(t, ": rank_comp in 1..nKegg"))
    expect_equal(d[["delta_rank"]], d[["rank_comp"]] - d[["rank_ref"]],
                 label = paste0(t, ": delta_rank = rank_comp - rank_ref"))
    expect_true(file.exists(file.path(out,
                    sprintf("top25_rank_change_%s_1vs2.csv", t))),
                label = paste0(t, ": top-25 union written"))
  }
  dd <- read.csv(file.path(out, sprintf("drilldown_%s_1vs2.csv", pw)),
                 stringsAsFactors = FALSE)
  expect_true(all(c("gene", "mean_ref", "mean_comp", "log2FC", "p_welch",
                    "p_student", "absFC_gt_1.5SD", "absFC_gt_2SD") %in% colnames(dd)),
              label = "drill-down columns")
  expect_gte(nrow(dd), 3, label = "profiled pathway genes")
  expect_true(all(is.finite(dd[["log2FC"]])), label = "finite log2FC")
  expect_true(file.exists(file.path(out, "report_1vs2.txt")),
              label = "report written")
})

test_that("analysis/make_pw_weights stops on a degenerate top eigenvalue", {
  cd  <- ensure_a("step4lra")
  out <- file.path(cd, "analysis_test_deg")
  unlink(out, recursive = TRUE); dir.create(out)
  bpgdir <- file.path(out, "bpgs")
  dir.create(bpgdir)
  ## synthetic 8 x 40 bpg: two isomorphic 2-KEGG blocks (rows 1-2 ->
  ## KEGG 1-2, rows 3-4 -> KEGG 3-4, same edge pattern) + isolated
  ## nodes.  M = A'A then has two identical 2x2 blocks, so lambda1 is
  ## 2-fold degenerate and the Perron vector is not unique: the
  ## producer must refuse rather than write an arbitrary member of the
  ## 2-D eigenspace.
  A <- matrix(0, nrow = 8, ncol = 40)
  A[1, 1] <- A[1, 2] <- A[2, 1] <- 1
  A[3, 3] <- A[3, 4] <- A[4, 3] <- 1
  cl <- read.csv(file.path(cd, "results",
                "integrated_stratification_ViLoN.2.clusters.csv"),
                check.names = FALSE, stringsAsFactors = FALSE)
  g1 <- rownames(cl)[cl[["cluster"]] == 1]
  for (bc in g1)
    write.table(A, file.path(bpgdir,
                 sprintf("THCA.rnaseq.limmaTMMVoom.%s.prior01.bpg", bc)),
                sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  st <- run_cmd(cd, paste0("Rscript ",
                   shq(file.path(REPO, "analysis", "make_pw_weights.R")),
                   " --run ", shq(cd),
                   " --clusters results/integrated_stratification_ViLoN.2.clusters.csv",
                   " --groups \"deg=1\" --types rnaseq",
                   " --bpgdir ", shq(bpgdir),
                   " --outdir ", shq(out)),
                file.path(out, "deg.err"), extra_env = vilon_ver_env(REPO))
  expect_true(st != 0, label = "degenerate bpg rejected")
  expect_match(paste(readLines(file.path(out, "deg.err"), warn = FALSE),
                     collapse = "\n"),
               "degenerate", label = "diagnostic names the degenerate eigenvalue")
})
