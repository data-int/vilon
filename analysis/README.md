# Paper-style supplementary analyses (`analysis/`)

The three scripts in this folder reproduce the paper's supplementary
pathway analyses (Fig. S15 / Fig. S14 rank-change tables and figures,
Table S10 gene drill-down) on **any** merged-pipeline run — they take a
run directory produced by the standard steps and a pair of groups from a
step4 stratification, and rebuild the analyses from the per-patient bpg
files.  They are the documented route to S10/S15-style results on new
data.

## Inputs (a run directory from the standard pipeline)

| input | produced by | used for |
|---|---|---|
| `bpgs/*.bpg` | step3 | per-patient bipartite KEGG-pathway/GO-process graphs (one per patient × data type; `<can>.<type>.<method>.<patient>.prior01.bpg`) |
| `results/integrated_stratification_<method>.<k>.clusters.csv` | step4 (ViLoN, SNF, LRA) | the two patient groups to compare |
| `meta.T.comPatients.<can>.rda` | step1 | cancer type, data types, voom flags |
| `<types>.T.comPatients.<can>.rda` | step1 | combined expression matrices (canonical patient order; drill-down statistics) |
| `data/c2.cp.kegg.v6.0.symbols.{tsv,ids}`, `data/c5.bp.v6.0.symbols.tsv` | run-dir `data/` if present, else the code root's `data/` | KEGG/GO term label orders (the bpg rows/cols follow the `.tsv` order; the KEGG `.ids` file is the producer's alphabetical label order) |

The term counts are **not hard-coded**: on the full gene sets the bpg is
4436 GO × 186 KEGG; on a reduced extract (e.g. the 300 × 40 test toy)
everything scales accordingly.

## The scripts

### 1. `make_pw_weights.R` — per-patient pathway weights (S15/S14 style)

For each named patient group (a cluster of a step4 stratification) and
each data type, computes the per-patient KEGG-pathway weight vector:

1. `M = bpg' %*% bpg` (the KEGG × KEGG marginal of the patient's bipartite
   graph; bpg columns in c2.cp `.tsv` order);
2. `M[M <= 0] <- 0; diag(M) <- 0` (`--recipe raw`, the THCA producer's
   recipe) — or additionally `M <- plogis(M)` before step 3
   (`--recipe plogis`, the NB producer's recipe);
3. `M` is labeled with the `.ids` names (alphabetical) while the matrix
   stays in `.tsv` order — the frozen producer's **label shuffle**, kept
   for comparability with the paper's stored files.  It cancels in every
   downstream quantity (all consumers read the same labels).
4. eigenvector centrality of the weighted undirected KEGG-KEGG graph =
   the Perron eigenvector of the symmetric non-negative matrix (LAPACK
   symmetric eigensolver, bit-reproducible; normalized max = 1,
   non-negative, as in the paper's igraph `evcent` output).  `M` is
   usually reducible (isolated KEGG nodes / disconnected components)
   and the Perron vector has EXACT zeros outside the dominant
   component; the script restores those exact zeros after the solve
   (the raw solver leaks ~1e-45 subnormal noise into them, which would
   split the exact zero tie in the `rank()` below), and refuses
   (`stop()`) when the top eigenvalue is degenerate, where the Perron
   vector is not unique.  Result: the 186-way (or nKegg-way) weight
   vector.

The group file then has one column per (patient × data type) — block k =
data type k, patients in the run's canonical order — plus

```
avgRank[pathway] = rowMeans(apply(W, 2, function(v) rank(-v)))
```

(per-sample descending ranks, ties averaged, row means).  The file's rows
are pre-sorted ascending `avgRank` (ties keep alphabetical order), so
**the paper rank of a pathway = its row index (1-based)**.

```sh
Rscript analysis/make_pw_weights.R --run <run_dir> \
    --clusters results/integrated_stratification_ViLoN.2.clusters.csv \
    --groups "grRef=1,gr2=2" \
    [--types rnaseq,meth] [--recipe raw|plogis] \
    [--outdir <run_dir>/analysis] [--cores 1]
```

Outputs: `<can>.<group>.pw-weights.recomputed.tsv` per group, plus
`make_pw_weights.log`.  `--clusters` may be a ViLoN, SNF or LRAcluster
stratification CSV (id resolution: explicit id column, barcode row
names, barcode first column, or positional).  Every group member needs a
bpg for every `--types` entry (missing ones are a hard error with the
list).

### 2. `rank_change.R` — top-25 rank-change table and figure (S15/S14 style)

From two `make_pw_weights.R` group files:

* `top25.G` = the first 25 rows of group file G (its paper top-25);
* union = both top-25s merged by pathway; a pathway's rank in a group =
  its position 1..25 if it is in that group's top-25, otherwise the
  **fallback** = its full-file rank (row index) in that group's file;
* `rk.diff = comp.rk − ref.rk` — positive → more central in the
  *reference* group; the table is sorted by `|rk.diff|` descending;
* **drilled-down** set = pathways with `|rk.diff| > thr` (paper: 2 for
  THCA, 5 for NB);
* **highlighted** pathway = the drilled-down pathway with the best
  (lowest) rank in the focus group — the operational rule that
  reproduces BOTH published paper figures (it is NOT in general the
  global max `|rk.diff|`).

The figure (paper orientation, S15 convention): left = comparison group,
right = reference group; each column lists the group's top-25, then the
union members outside that top-25 in gray with their fallback rank;
arrows map each left entry to its position in the right list; the
highlighted pathway (red) gets a red arrow.

```sh
Rscript analysis/rank_change.R \
    --ref  <run_dir>/analysis/<can>.grRef.pw-weights.recomputed.tsv \
    --comp <run_dir>/analysis/<can>.gr2.pw-weights.recomputed.tsv \
    --tag <name> [--thr 2] [--focus ref|comp] [--top 25] \
    [--outdir <dir>] [--noplots 1] \
    [--names <pathway-name-file>] [--names-thr 10]
```

Outputs: `<tag>_rank_change.tsv`, `<tag>_rank_change.png` (skipped with
`--noplots`; the figure is drawn on the offscreen `png()` device, so no
display is needed), `<tag>_rank_change.log`.

`--names FILE` adds a short name line under each comparison-side entry:
the highlighted pathway (always) and every other union member with
`|rk.diff| >= --names-thr`.  FILE is a `<pathway>\t<name>` map — the
KEGG `map_ko_name.txt.gz` works as-is (plain text or gzip); `[EC:...]`
suffixes are dropped and names are word-truncated to ~52 characters.
The figure box is widened to the left only if a name would overflow
it.  Without `--names` the figure is the paper's KO-id-only version
and stays byte-identical.

### 3. `pathway_rank_change.R` — rank change + S10-style gene drill-down

A different (bipartite) route, also paper-style: for each data type,
averages the group's per-patient **bpg matrices** (GO × KEGG) over the
group's patients, takes the eigenvector centrality of the bipartite
network (the top right singular vector of the group-averaged matrix),
ranks all KEGG pathways (1 = most central) per group, and reports rank
changes (`delta_rank = rank_comp − rank_ref`, positive → more central in
the reference group).  With `--pathway`, it adds the **S10-style gene
drill-down** for one KEGG pathway: per-gene log2FC + two-sided t-test
(Welch and Student) + the `|log2FC| > 1.5/2 × SD` filters (SD over *all*
profiled genes).  The statistics are on the **per-patient log2(x+1)
transform** (log2FC = mean difference of the transformed values) — the
paper's S10 semantics, verified against the published Table S10.

```sh
Rscript analysis/pathway_rank_change.R --run <run_dir> \
    --clusters results/integrated_stratification_ViLoN.2.clusters.csv \
    --gref 1 --gcomp 2 \
    [--types rnaseq,meth,cnvsnp] [--exprtype rnaseq] \
    [--pathway NOTCH_SIGNALING_PATHWAY] [--outdir <run_dir>/analysis]
```

`--gref`/`--gcomp` are cluster ids of the same stratification CSV (the
reference group is the one the log2FCs are computed FROM: log2FC =
ref − comp).  The `--pathway` value may be the bare name
(`NOTCH_SIGNALING_PATHWAY`) or the MSigDB id
(`KEGG_NOTCH_SIGNALING_PATHWAY`).  Outputs:
`pathway_rank_change_<type>_<gref>vs<gcomp>.csv` (all pathways),
`top25_rank_change_<type>_<gref>vs<gcomp>.csv` (union of both top-25),
`drilldown_<pathway>_<gref>vs<gcomp>.csv` (per-gene table), and
`report_<gref>vs<gcomp>.txt`.

## Notes

* **Any number of data types (1..N) and any patient-id format.**  The
  combined-expression-rda discovery and the cluster-CSV id detection
  are shape-agnostic: the type name may have 1..N components (O28),
  and ids are recognized by membership in the run's patient set, not
  by barcode shape (row-names or first-column layout).  The 3-type
  TCGA toy (test-09) plus the 1-type GDC-id production use
  (epu25p389) cover both axes.
* **Single-threaded by default.** The per-patient loop is sequential
  (`--cores` for parallelism); use the single-threaded BLAS exports from
  the runbook, as for the main pipeline.  With those exports the
  outputs are **byte-identical across re-runs** (the eigensolvers are
  deterministic LAPACK calls).
* **No special package dependencies.** The pw-weights centrality is the
  Perron eigenvector of the symmetric KEGG×KEGG marginal, computed with
  base R's `eigen(symmetric = TRUE)` (LAPACK dsyevr).  Checked
  2026-12-08 against igraph's `evcent` (the paper's frozen producer):
  values agree to <= 3.2e-15 on all 24 toy bpgs and <= 1.1e-14 on all
  343 × 2 production THCA bpgs, with identical rank orders in both
  sets.  The point of the switch is reproducibility: dsyevr is
  bit-reproducible, whereas `evcent`'s ARPACK start vector jitters at
  the last ulp between runs.
* **Clusters vs k.** The scripts take two groups from ONE k (one
  stratification CSV).  For the paper's figures, the groups are the two
  survival-relevant clusters at the chosen k (paper: k = 4 THCA /
  k = 5 NB); on new data, pick the k and cluster pair from the step5
  stats tables as usual.
* **Degenerate drill-down genes.** A pathway gene with zero variance in
  both groups yields `NaN` t-test p-values (honest, not an error).

## Provenance and verification

Ported into the merged repo on 2026-12-07 from the companion
`vilon_paper_repro` project, where the paper's machinery was root-caused
and verified:

* **pw-weights (S15/S14):** recomputed from merged-pipeline bpgs match
  aaldoshin's stored 2022-06-06 files to ≤ 1.1e-11 (THCA, all weight
  columns) and ≤ 3.9e-15 / 5.1e-13 avgRank (NB);
* **rank-change figures (S15/S14):** rebuilt tables and figures verified
  dot-by-dot against the published figures (supp. pp. 19 and 22);
* **S10 drill-down:** reproduced against the paper's Table S10 to
  machine precision (per-patient log2(x+1) transform; Welch t-test).

The production-vintage verification (which needs the 2019/2022
production bpg trees and the stored files on the authors'
`/bi/ala` home) remains in `vilon_paper_repro`; this folder is the
self-contained merged-layout route for new runs.  The `tests/testthat/`
suite exercises all three scripts on the 3-type toy case (case A).
