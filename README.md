# ViLoN (merged standalone) — running on new data

Multi-omic patient stratification pipeline: differential expression →
bi-partite graphs (bpgs) of KEGG pathways and GO processes → per-patient
network clustering (ViLoN SBM), Similarity Network Fusion (SNF) and
Low-rank approximation clustering (LRAcluster) → survival validation
and figures.

This is the **merged web→standalone version**: it works on locally
downloaded, manually prepared CSVs only — the TCGA2STAT download flow of
the original standalone (described in the historical `./README`) has been
replaced by the local-CSV `step1`. Nothing cancer- or type-specific is
hard-coded; the cancer type and data types are derived from the input
file names. Development/validation history: `MERGE_NOTES.md`; config
contract and deltas vs the frozen versions: `CONFIG_DELTA.md`.

## Prerequisites

* **R** (validated on R 4.3.1; the paper's environment was R 4.1.2) with:
  `limma`, `edgeR`, `foreach`, `doMC`, `igraph`, `blockmodels`,
  `coxphf`, `survival`, `SNFtool`. The LRAcluster package is bundled in
  `LRAcluster/` and is sourced locally — nothing to install for it.
* **Python 3** with `snakemake` (step3) and **Perl** (step3 calls
  `tools/genBPGs.pl`).
* **X11 or a virtual framebuffer** for step5 figures: on headless
  machines run step5 as `xvfb-run -a Rscript step5_genFigs.R` (the
  figures are written to files; only the device needs an X connection).

**Version notes.** The merge was developed and gate-validated on the
modern toolchain (R 4.3.1, limma 3.56.2, igraph 2.2.1, blockmodels
1.1.5, foreach 1.5.2) and cross-checked against the frozen paper-era
environment (R 4.1.2, limma 3.50.1): the cross-version difference is
numeric noise of ~1e-12–1e-14 (limma version drift), not a logic
difference. **No `coxphf` version pin is needed for new-data runs** —
the merged step4 clears rownames before the cox fits, so modern
coxphf ≥ 1.13.4 (which mis-indexes on barcode rownames) is safe.
(Only the test harness pins coxphf 1.13.1, because it also exercises
the frozen `main`/`online` snapshots.)

## Input contract — what you prepare

Create a **working root** (any directory) containing:

1. **One CSV per data type**, named `<can>.<type>.csv`:
   * `<can>` = cancer type token, e.g. `THCA`; every CSV in the root
     must share the same prefix (it is auto-derived).
   * `<type>` = any token; types whose name matches `rna-?seq`
     (e.g. `rnaseq`, `RNA-Seq`) are treated as **count data** and go
     through voom/TMM; every other type is z-score scaled and fit with
     limma. (THCA used `rnaseq`, `meth`, `cnvsnp`.)
   * Layout: the **first column holds the feature IDs** (gene symbols /
     probe IDs) and its **header cell must be empty**; every remaining
     column is one patient and must be numeric.
2. **One clinical CSV**, named `<can>.clinical.csv` (any type token
   containing `clinical` works):
   * First column = **sample IDs** (header cell empty) — they must
     match the patient columns of the data CSVs exactly. (SNF/LRA have
     a dash↔dot re-keying fallback that prints a `NOTE:` if it is
     needed.)
   * Required columns: **`vitalstatus`** (0 = alive/censored,
     1 = dead), **`daystolastfollowup`** (days, for patients alive at
     last check) and **`daystodeath`** (days, for dead patients).
     The pipeline derives `time` from the two day columns, selecting
     by `vitalstatus`; leave the not-applicable cell empty. (Empty
     cells become NA; a row with no usable time/censor is dropped by
     the method's pre-filter — see below and `clustfor`.)
   * Optional columns: `gender` (male/female or 1/2), `yearstobirth`
     (numeric), `pathologicstage` (character) — absent columns become
     NA.
   * A `sample` column is optional; it is synthesized from the leading
     ID column when absent.
3. **`config.txt`** (optional — defaults below; tab-separated
   `key<TAB>value`, `#` comments allowed).

**Clinical filters applied by the pipeline** (production parity, keep
them in mind when preparing your data):

* ViLoN step: rows with NA `time`, NA `vitalstatus`, or `time <= 0`
  are dropped.
* SNF step: only NA `time` rows are dropped (the production filter).
* All survival fits additionally require **`time > 1`** (frozen paper
  recipe): patients with 0 < time ≤ 1 are in the networks/clustering
  but not in the cox/KM fit sets.

**Clinical data for only some patients.**  This is supported via the
`clustfor` config key (`clinical`, default, or `full`):

* `clustfor=full` — the de-novo clustering (ViLoN, LRAcluster; the SNF
  network already covers all patients) runs on **every** data patient,
  and the survival analysis (cox stats, KM curves, stats tables) is
  restricted to the clustered patients that carry usable survival data.
  An explicit `NOTE:` is printed with the counts, and the cluster CSVs
  give group assignments for the patients without survival data.  (A
  clinical file with *no* usable row at all is still a hard error — the
  frozen `align_clinical` data-integrity stop.)
* `clustfor=clinical` (default) — the frozen behavior: clustering runs
  on the patients with usable survival data.  On cohorts with complete
  clinical data the two modes are bit-identical (the paper/production
  cohorts were complete).

See `CONFIG_REFERENCE.md` for the full contract.

**Cohort size.** The k range is clamped to `min(kmax, n-1)` at run
time and SNF's K to `n-1` (O10); zero-event fit sets are skipped with
an explicit message. The pipeline will *run* on very small cohorts,
but results are only meaningful with a reasonably sized one (the paper
analyses: 497 tumors).

## Running the pipeline

```sh
export VILON_ROOT=/path/to/this/repo        # or run from inside the repo
mkdir run-THCA && cd run-THCA
# ... place the *.csv files and config.txt here ...

Rscript $VILON_ROOT/step1_getData.ViLoN.R . .     # read data; freezes config.txt into the meta
Rscript $VILON_ROOT/step2_normData.ViLoN.R .      # DE per patient
snakemake -s $VILON_ROOT/step3_genBPGs.ViLoN.py -j $(nproc)   # bpgs/
Rscript $VILON_ROOT/step4_ViLoN.R                 # run FROM the working root
Rscript $VILON_ROOT/step4_SNF.R
Rscript $VILON_ROOT/LRAcluster/step4_LRAcluster.R
xvfb-run -a Rscript $VILON_ROOT/step5_genFigs.R   # (drop xvfb-run on desktops)
```

Steps 2–5 all read their inputs from the **current directory** (the
working root); step3 resolves the perl panel and gene-set files against
the code root, so it can be run from anywhere via `-s`.  All three
step4 commands can be run unconditionally: a method set to `snf=none` /
`lra=none` is a graceful no-op (prints "… disabled … nothing to do.") —
the toggle *allows* the method, it does not *trigger* it.  And
`config.txt` is read **once, by step1**, and frozen into the meta rda —
steps 2–5 never see the file, so a config change requires re-running
step1 (full contract: `CONFIG_REFERENCE.md`).  Clinical is optional —
without it the stratification still runs (cluster CSVs) but no stats
tables or KM figures are produced.

## Config keys (defaults)

| key | default | meaning |
|---|---|---|
| `kmin`, `kmax` | 2, 9 | k = number of patient clusters; the stratification is evaluated for every k in the range (clamped to n−1) |
| `ppexplore.min`, `ppexplore.max` | 2, Inf | **per-patient** SBM explore range in step4_ViLoN — independent of kmin/kmax. 2/Inf = the paper's recipe; the Jan-2023 web deployment behaved as 2/9 (`ppexplore.max 9` reproduces it; CONFIG_DELTA D1) |
| `pmodel` | 1 | BH-adjusted q threshold for model selection **into the step4 stats tables** |
| `ppairwise` | 0.05 | pairwise-coefficient p threshold in the stats tables |
| `coxfor`, `kmfor` | all, best | `all` / `best` / `none`: which models get cox stats / KM curves |
| `litbench` | none | literature benchmark, **opt-in** (`none` or a table name in `literature/`) |
| `snf`, `lra` | snf, lra | method toggles (`snf`/`none`, `lra`/`none`); `none` = that step4 is a no-op (the scripts are always run) |
| `cores` | 8 | doMC threads for step2 and the step4 per-patient loops (not auto-detected; set to your machine) |
| `snf.K`, `snf.alpha`, `snf.T` | 20, 0.5, 10 | SNF parameters (K = paper/production value; clamped to n−1) |

The **step5 summary-table significance filter is hard-coded to
q.model < 0.05** (frozen-main behavior, O14); `pmodel` governs only
step4's model selection.

## Outputs (all in the working root)

* step1: `<types>.T.comPatients.<can>.rda` (combined data + clinical),
  `meta.T.comPatients.<can>.rda`
* step2: `normalized/<can>.<type>.<method>.<patient>.prior01.P.rnk`
* step3: `bpgs/<…>.bpg` (one per ranked list)
* step4 (per method `met` ∈ ViLoN/SNF/LRA, per k):
  `results/integrated_stratification_<met>.<k>.clusters.csv`,
  `<met-lower>.clusters.<k>.Rda` (ViLoN: `vilon.clusters.<k>.Rda` —
  the clustered clinical data; use it to extract per-group patient
  lists, e.g. `rownames(dat)[dat$intF %in% c(1,2)]`), and with
  clinical: `<can>_<types>-int.<met>.Rda` (stats table).
* step5: `results/significant_model_results.csv` (the survival cohort;
  the original 12 column names + the facet/stratum name in column 1)
  **or** `results/nonesig.txt` (see below), plus
  `results/significant_model_results_full.csv` (the same schema on the
  full de-novo network) and `results/comparison_full.png` when the
  survival fit set is a proper subset of the network — otherwise one
  table + `results/comparison.png` only.  KM curves: `km_*.png`.
## Paper-style supplementary analyses (analysis/)

The paper's supplementary pathway analyses — the Fig. S15 / Fig. S14
pathway-rank-change tables and figures and the Table S10 gene
drill-down — are reproduced on any run by the three scripts in
`analysis/` (see `analysis/README.md` for the full contract):

```sh
# 1. per-patient pathway weights per group (S15/S14 style)
Rscript $VILON_ROOT/analysis/make_pw_weights.R --run . \
    --clusters results/integrated_stratification_ViLoN.2.clusters.csv \
    --groups "grRef=1,gr2=2"
# 2. top-25 rank-change table + figure between the two groups
Rscript $VILON_ROOT/analysis/rank_change.R \
    --ref analysis/THCA.grRef.pw-weights.recomputed.tsv \
    --comp analysis/THCA.gr2.pw-weights.recomputed.tsv --tag myrun
# 3. S10-style drill-down (bipartite rank change + per-gene t-tests)
Rscript $VILON_ROOT/analysis/pathway_rank_change.R --run . \
    --clusters results/integrated_stratification_ViLoN.2.clusters.csv \
    --gref 1 --gcomp 2 --pathway NOTCH_SIGNALING_PATHWAY
```

The routes were root-caused and verified against the paper in the
companion `vilon_paper_repro` project (S10 to machine precision;
S15/S14 dot-by-dot); `analysis/` is the self-contained merged-layout
generalization for new data.

## What is NOT an error (expected messages and outcomes)

1. **coxphf convergence failure.** If a k-partition yields a model that
   does not converge (separated clusters, near-degenerate levels —
   small cohorts are most exposed), `try(coxphf(...))` records a
   try-error for that k: its stats row is simply **absent** (p = NA →
   not selected; under `coxfor=best` its AIC is +Inf), the run
   continues, exit status 0. In the paper's own THCA run the SNF k=8
   model fails to converge in **both** the production and the merged
   runs — the missing k=8 stats row is the production-matching,
   expected result, not a failure.
2. **Zero-event (or single-patient) fit sets** are skipped with an
   explicit "cox fit skipped: no survival events" message (O10) — by
   design, not a crash.
3. **`results/nonesig.txt` instead of figures** (step5): no model
   cleared the hard-coded q.model < 0.05 filter. This is the normal
   outcome for small or uninformative cohorts — the no-op marker is
   written on purpose (O14), and step5 still exits 0.
4. **Warnings promoted to errors inside the step4 loops**: the loops
   run under `options(warn = 2)`; any warning in there becomes a
   captured error (by design, so silent failures surface).
5. **Empty log file mid-run**: R's stdout is block-buffered; output
   appears at the end of the step (and is lost if the process dies).
6. **`NOTE:` lines**: clinical dash↔dot re-keying; skipping a KM curve
   for a missing clusters rda. Informational.
7. **SNF partitions drifting between runs at some k**: the per-k SNF
   networks have near-degenerate eigenvalues (a spectral tie set,
   typically k=4..9; k=2/3/5 are stable). A 1–20-patient partition
   drift between fresh runs is legitimate non-determinism, bounded and
   documented — not a bug. ViLoN's SBM is RNG-free (deterministic given
   the inputs) and LRAcluster is seeded (byte-identical re-runs).
8. **BH q values shifting a little between runs** even with identical
   raw p's: q is a property of the *set* of p-values; if a tie-set draw
   changes which k rows enter the stats table, the adjusted q's shift
   by ≤ ~1e-3.
9. **Cluster labels differ between runs/methods**: SBM/k-means labels
   are arbitrary permutations. Compare partitions under the optimal
   label permutation, never by raw label equality.
10. **Re-running a step over existing outputs** is safe: files are
    overwritten and `dir.create` warnings are suppressed (O11).

## Determinism and the test gate

Within one environment: ViLoN is deterministic; LRAcluster is
seeded (19340314) and byte-identical across runs; SNF is deterministic
modulo the spectral tie sets above. Across limma versions, expect the
~1e-12–1e-14 numeric noise noted in Prerequisites.

The repo carries its own gate: `Rscript tests/run_tests.R` runs the
full 5-step pipeline on fixtures and compares against live goldens
(`tests/capture_golden.R`; stability protocol = two runs must agree).
Result at the current HEAD: 526 passed / 0 failed / 0 errors /
0 skipped. The harness pins coxphf 1.13.1 and the sequential backend
because it also exercises the frozen `main`/`online` snapshots — those
pins are for the harness, not for new-data runs.

## Related documents

* `MERGE_NOTES.md` — what the merge changed vs the frozen versions,
  with evidence (O1–O21).
* `CONFIG_DELTA.md` — config contract + the paper-recipe deltas (D1).
* `CONFIG_REFERENCE.md` — every config key: defaults, validation,
  consuming step, consequences; per-version default comparison.
* `analysis/README.md` — the paper-style supplementary analyses
  (S10/S15/S14 routes) and their contract.
* `./README` — the **original standalone** runbook (historical; its
  TCGA2STAT flow is replaced by step1's local-CSV reader).
* Companion analysis docs (paper reproduction):
  `BUGS_AND_IDIOSYNCRASIES.md`, `REPRO_PAPER.md`,
  `CONTEXT_CHECKPOINT.md` in the `vilon_paper_repro` directory.
