# ViLoN merge: online → main

Working record for merging the web-server ViLoN (`vilon.online/`) back into the
standalone ViLoN (this repo, branch `main` / worktree `merge-online`).

* **Frozen source A (main)**: `/bi/gap/work/dkreil/EPU25/vilon` @ `85d28b8` (+ dirty)
* **Frozen source B (online)**: `/bi/gap/work/dkreil/EPU25/vilon/vilon.online` @ `2cdf0ea` (+ dirty)
* **Merged**: repo root of the `merge-online` branch (scripts rewritten in main's
  layout, online's parameterization/robustness).
* **Gate**: `tests/compare/` harness green for `--versions main,online,merged`
  (no unexpected outcomes; step2/3 equal).  Line numbers below refer to the
  frozen snapshots under `tests/compare/versions/{main,online}/`.

The harness *shims* some of the fatal bugs below so the frozen sources can run
at all — shims live in the per-run `patched/` copies only.  **Shimmed ≠ fixed:
every bug on this list must be fixed in the merged code itself.**

## Confirmed bugs in the online version (must be fixed in the merged code)

### Fatal step5 bugs — the result block has never run on real data

* **O1 — `if(!is.na(dd))` matrix test.**  `step5_genFigs.R:91`.  `is.na()` on a
  data.frame returns a logical *matrix*; `if()` errors for length 0 and > 1.
  So the block errors on every real result set (multi-row `dd`) and on the
  empty set; only exactly one row passes.  Evidence: the 2023 production tmp
  dir has no step5 artifacts at all (no table, no no-op marker, no figure).
  Fix: `if (is.data.frame(dd) && nrow(dd) > 0)`.
* **O2 — `$` on an NA `d`.**  `step5_genFigs.R:47` (`d$id<-seq(NROW(d))`).
  When every method's stats table is NULL (no model stored), `d` is the scalar
  NA from the rbind tryCatch and `$` on an atomic errors.  Fix:
  `if (is.data.frame(d)) { ... } else dd <- NULL`.
* **O3 — mixed 15/19-column rbind silently discards real results.**
  `step5_genFigs.R:74-79`.  `adjusted.res` starts as the original 19-col stats
  frames; the per-method BH loop only replaces the methods that appear in
  `dd$met`.  `do.call(rbind, adjusted.res)` then mixes 15-col (adjusted) and
  19-col frames → error → caught → `dd <- NA` → "No significant model found."
  — i.e. the no-op marker is only reachable through an error that throws away
  the significant models.  Fix: rbind only
  `adjusted.res[unique(dd$met)]` (all 15-col).
* **O4 — `max()`-on-empty under `options(warn=2)`.**  `step5_genFigs.R:210`
  (`ymax<-100*max(ddd$absHR)+1`) and the `points()` on `ddd.best` at :244.
  `max(numeric(0))` warns → error; `points()` on NULL errors.  Fix:
  `max(c(0, ...))` and `if (length(ddd))` guards.
* **O5 — `met`/`meth` typo: the result block is dead code (the big one).**
  All three step4 scripts save `stats$meth <- met`
  (`step4_ViLoN.R:438`, `step4_SNF.R:205`, `LRAcluster/step4_LRAcluster.R:176`)
  but step5 reads `d$met` everywhere: `dd$met` (:51), the per-method BH loop
  (:67-71), `metTypes <- unique(dd$met)` (:113), the KM `cn` selection
  (:134, :150) and the whole final plot (:178-254).  `d$met` is NULL →
  `dd$met` is NULL → the BH loop never runs and (with O3 fixed) the subset
  rbind is empty → `dd` is NULL → **the block is a no-op regardless of
  significance.**  This is why online production never produced a summary
  table, KM curves or figure even when models existed.  Evidence: synthetic
  significant-stats probe — the block only completes once a `met` column is
  present.  Fix: write `stats$met <- met` in all three step4 scripts (drop the
  misspelled `meth`).
* **O6 — KM cluster-filename mismatch `lracluster` vs `lra`.**
  `step5_genFigs.R:125` and :151 load
  `paste0("./", tolower(met), ".clusters.", cn, ".Rda")`, but LRA step4 saves
  `lra.clusters.<cn>.Rda` (`LRAcluster/step4_LRAcluster.R:110`).
  `tolower("LRAcluster")` = `"lracluster"` → file not found → crash whenever
  LRAcluster is among the models (kmfor best or all).  Evidence: probe crash
  at `./lracluster.clusters.4.Rda`; after the name mapping all three
  `km_best_*.png` files are produced.  Fix: map met → cluster-file prefix
  (ViLoN→`vilon`, SNF→`snf`, LRAcluster→`lra`), or make step4c's naming match
  step5's.

### Step4 bugs

* **O7 — patient-ID parsing assumes 3 dot-tokens.**
  `step4_ViLoN.R:147`: `paste(tail(unlist(strsplit(file, "[.]")), n=3),
  collapse=".")`.  Breaks for prefixed IDs (e.g. the `1t_nt.` bpg prefix):
  takes the wrong tokens.  Fix: strip the known `1t_nt.` prefix / parse the
  patient ID explicitly instead of positional tails.
* **O8 — step4b `fullSize` assumes a rnaseqT object.**
  `step4_SNF.R:203`: `stats$fullSize <- dim(t(Data$rnaseqT))[1]`.  Any type
  set without rnaseq (e.g. meth+cnvsnp) → object not found → crash.  Fix: use
  the patient count (nrow of the clinical/intersection frame).
* **O9 — LRA `sapply` collapses to a 3-D array when type shapes are equal.**
  `LRAcluster/step4_LRAcluster.R:58`: `data <- sapply(dataTypes, ...)` returns
  a 3-D array when all type matrices have identical dimensions; `LRAcluster()`
  then stops with `the input data must be a list!`
  (`LRAcluster/R/LRAcluster.func.R:49`).  Production only survived because the
  type dimensions happened to differ.  Fix: `lapply` (or `sapply(...,
  simplify=FALSE)`).
* **O10 — small-n / zero-event robustness (every step4 variant crashes).**
  * `step4_ViLoN.R:129-130,303-304`: explore range `minC:maxC` (2:9) is not
    clamped by `n` → `BM_gaussian(explore_min=max=9)` on 8 patients →
    blockmodelskmeans `vectors[,1:Q] subscript out of bounds`.
  * **Correction (2026-12, THCA paper-repro):** in both frozen sources the
    PER-PATIENT explore range is hard-coded 2/Inf (main :92-93 — the paper
    recipe; frozen web snapshot :129-130 — the config-driven line commented
    out in the post-run dirty state).  It is NOT a constant in the
    production code: the Jan-25 run behaved as 2/9 (O15 probe matrix:
    2/9 + production bpgs + production patient order → ARI 1.000000 at
    every k; the run-dir `config.txt` carries `online.kmin 2` /
    `online.kmax 9`).  Merge step 4 wired the `kmin`/`kmax` config values
    into the per-patient explore; the per-patient drift vs production seen
    at merge time was NOT caused by that cap — O15 settled the drift as
    mislabelled meth intermediates (σ) + patient order.  (The earlier
    "production explores to k = 35" figure characterized the *clean-data*
    2/Inf per-patient run, not production.)  Merge step 8 restored
    `minC <- 2; maxC <- Inf` as the merged default (paper recipe; decision
    D1, CONFIG_DELTA.md).  `explore_max = Inf` is safe for small n: the
    ascend loop is bounded by split exhaustion (`inits` empty →
    `Q > length(ICL)` break), not by `explore_max` (blockmodels 1.1.5
    `model.R:219-262`); the O10 crash needs `explore_min = 9` forcing
    9-block fits on 8 patients, which `explore_min = 2` cannot trigger.
    Gate `tiny` case (n = 8) passes.  What O10 does clamp: the FINAL
    patient-patient `cns` range, `min(kmax, n-1)` (step4_ViLoN.R:404-409,
    same in SNF/LRA).
  * `step4_SNF.R:20-22`: `K = 20` (alpha 0.5, T 10) hard-coded →
    `affinityMatrix` `sortedColumns[,1:K+1] subscript out of bounds` for
    K > n.  The merge parameterizes K/alpha/T from config (defaults
    5 / 0.5 / 10) **and must clamp `K <= n-1`** (likewise the ViLoN/LRA
    cluster range to `min(kmax, n-1)`).
  * Zero events: coxphf warns `NAs introduced by coercion` / `Convergence ...
    not attained in 50 iterations` → error under `warn=2` → caught by
    `try()` → stats degrade to empty.  The merged version must handle
    zero-event cohorts explicitly (no cox fit, explicit empty stats) instead
    of relying on `try()`.
 * **O12 — LRA stratification is non-deterministic between runs (unseeded).**
   `LRAcluster/step4_LRAcluster.R:92,97`: the `LRAcluster()` iterations consume
   RNG (the `runif` epsilon jitter in
   `LRAcluster/R/LRAcluster.func.R:152-158`) and
   `kmeans(t(rlist$coordinate), cn)` draws its random initialization from the
   global RNG stream — the script sets no seed.  Every fresh R process (i.e.
   every web-server run) therefore produces different LRA clusters, cox fits
   and stats for the same input.  Evidence: two fresh runs of the merged
   step4c gave different LRA stats (one draw had a significant cn4 facet,
   another had nSig = 0 on all 8 cns).  Fix (merged): `set.seed(19340314)`
   before `LRAcluster()` and again at the top of each cn iteration before
   `kmeans()` (the same lineage seed frozen/merged `step4_ViLoN.R` uses per
   cn).  Verified: two fresh runs → byte-identical `lra.clusters.*.Rda` and
   stats rda (md5).  Fixed in merged step4c (post-step-4, found during step 5).
 * **O13 — SNF clinical filter + patient subsetting diverge from
   production (merge-introduced regression).**  The merged step4_SNF.R
   filtered the clinical frame on `!is.na(time) & !is.na(censor) &
   !time<=0` and ran the SNF network on `d[, complete]` with
   `complete = intersect(clinical, omics columns)`.  The production code
   (commit `55bbec5`, the state that generated the Jan-2023 artifacts)
   filters on `!is.na(time)` ONLY (keeping the time=0 censored patients,
   e.g. TCGA-FY-A3NN), runs the network on the FULL data matrices, and
   selects the per-k fit set as `clinTemplate[<network patients>,]`.
   Evidence (THCA): merged ran 496 patients (A3NN dropped), production
   ran 497; reconstructing the production W from the bit-identical input
   rda (full matrices, time-only filter) reproduces the production
   partitions — k=2/3/5 497/497 best-perm label overlap, k=4 496/497,
   k=6 490/497, k=7 494/497, k=8 483/497 (k=9: overlap not measured —
   the earlier gtools-permutations call was broken; the known k=9 fact
   is AIC 142.603 recon vs 148.132 prod, i.e. a partition drift) — and
   the Cox AIC/p/pFacs for k=2/3/5 to 10 digits (k=4/6/7/9 differ by
   the 1-20-patient spectral ties; k=8 is a coxphf convergence
   try-error in BOTH, matching the production stats table's missing
   k=8 row).  Fix (merged): time-only filter, full-matrix network, all
   clinical rows kept, fit-set selection by network patients,
   `fullSize`/K-clamp on the omics patient count, `nevent` (BIC
   penalty) on the full clinical template, explicit guard when a
   network patient lacks a clinical row.
   VERIFIED (snffix2 rerun, 2026-12-06): 497 network patients / 503
   clinical rows kept; stats rda k=2 AIC 163.743688787346
   p 0.0759016228622145 nSig 0 (== prod), k=3 AIC 152.304757536998
   pFacs 0.00106508968673202 / 0.0129379407485064 (== prod), k=5
   AIC 142.988036242095 pFacs 1.03727817817312e-05 /
   0.00680507143863296 (== prod), k=8 coxphf try-error (row absent,
   == prod), k=9 AIC 142.602988478296 (expected drift); k=2 cluster
   CSV 497 rows 355/142 with TCGA-FY-A3NN present;
   significant_model_results.csv = 13 rows (== production all.tab row
   count) with the expected composition: SNF k=3 x2 and k=5 x2 exact,
   k=4 x2 (34/73 vs prod 34/74), k=6 x3 (232/67/34/28 vs prod
   234/60/28/39) + the extra k=9 row (24/96, q.model 0.014 < 0.05 —
   prod k=9 was excluded by its 0.068 q.model).
 * **O14 — summary-table significance filter changed from the frozen
   0.05 to the configured pmodel (merge-introduced regression).**
   Frozen web main filtered `significant_model_results` (the
   production `all.tab`) on `q.model < 0.05` hard-coded; the merge made
   it config-driven (`pmodel`, = 1 in the THCA config), which re-admits
   models like k=7/k=9 (q.model 0.108/0.089) that the production table
   excludes.  Evidence: production all.tab = 13 rows = exactly the
   0.05-filtered view of the production stats rdas (the k=7/k=9 rows
   exist in the SNF stats rda with nSig=1 but not in all.tab).  Fix
   (merged): hard-code 0.05 again (pmodel governs only step4's model
   selection into the stats tables, as in production).

### Cosmetic

* **O11 — `dir.create(results, recursive=T)` warns on existing dir.**
  `step4_ViLoN.R:25`, `step4_SNF.R:26`, `LRAcluster/step4_LRAcluster.R:15`
  → `'.//results' already exists`.  Warns today only because
  `options(warn=2)` is set later in the scripts; with warn-first ordering it
  is fatal.  Fix: `showWarnings=FALSE`.

## Confirmed bugs in main (for completeness)

* **M1 — `max(dd$id)` on the empty post-filter set.**
  `main/step5_genFigs.R:68`: no model beats the hard-coded q < 0.05 →
  `max(numeric(0))` warns → error under `warn=2`.  Fix: `max(c(0, dd$id))`.
* **M2 — `points()` on NULL `ddd.best`.**  `main/step5_genFigs.R:116` (same
  trap as O4).  Fix: `if (length(ddd))` guard.
* **M3 — hard-coding that the merge must remove**: `can <- "THCA"` and
  `dataTypes <- c("rnaseq","meth","cnvsnp")` in step5; positional indexing of
  the loaded rda objects in step2 (breaks for any save order / type set);
  clinical data required in every step4/5 (online made it optional — keep
  optional); step5 hard-coded `q.model < 0.05` filter (online: configurable
  `online.pmodel`).

## Cross-version semantic differences (intentional; decide in the merge)

* **dataInt**: main integrates rnaseq.meth only; online integrates all types.
  (Merged: all types, like online — tag `expected-diff` in the harness.)
* **Significance filter**: main hard-codes 0.05 on `q.model`; online
  STEP4 model selection uses `cfgTable$online.pmodel` (1 in the
  materialized cfg), but the online summary table (all.tab) applies the
  frozen 0.05 `q.model` filter.  Merged: step4 model selection
  config-driven (pmodel); summary-table filter hard-coded 0.05 (O14).
* **Clinical optional** (online) vs required (main).  Merged: optional.
* **Ranked-list tie-break**: online sorts ties by (P, logFC), main by P only —
  content identical, order may differ.  Harness reports, does not fail.

## Environment trap (both versions, not a code bug)

* **E1 — coxphf ≥ 1.13.4 rowname indexing.**  The step scripts set barcode
  rownames on the survival frame; coxphf 1.13.4 indexes
  `linear.predictors` with `as.numeric(rownames(data))` → every cox fit is a
  try-error in both versions.  Harness pins coxphf 1.13.1 via `CMP_RLIB`.
  Merged code should not depend on the rownames being numeric (and the
  production environment should pin a safe coxphf).

## Harness coverage of the bugs above

| bug | frozen-source shim (test-only) | fixed in merged code? |
|---|---|---|
| O1 `is.na` matrix test   | yes (step5)   | ✔ (no-op ladder; test sections B-D) |
| O2 `$` on NA `d`         | yes (step5)   | ✔ (`is.data.frame` + 0-row guards) |
| O3 mixed-col rbind       | yes (step5)   | ✔ (15-col subsets only) |
| O4 `max()`-on-empty      | yes (step5)   | ✔ (`max(c(0, ...))` + row guard) |
| O5 `met`/`meth` typo     | yes (step4 ×3, via `stats$met <- met`) | ✔ |
| O6 `lracluster`/`lra` KM filename | yes (step5, both KM branches) | ✔ (prefix map; test section G) |
| O7 3-token ID parsing    | no (materializer emulates production dot-names) | ✔ at the source (merged step2 emits no `1t_nt.` token; step4 constructs bpg names exactly / parses no positional tokens) |
| O8 `fullSize` rnaseqT    | no            | ✔ (fullSize = nPatients) |
| O9 LRA sapply→array      | no (fixtures use unequal shapes) | ✔ (`lapply`) |
| O10 small-n/zero-event   | no (tiny case = acceptance test for merged) | ✔ (clamps + explicit no-event slot; test section B) |
| O11 dir.create warn      | no (cosmetic) | ✔ (`showWarnings=FALSE`) |
| O12 LRA unseeded RNG     | no (merged is seeded; two-run md5 check) | ✔ (`set.seed(19340314)` before LRAcluster() and per cn) |
| O13 SNF filter/subsetting | no (merge-introduced regression; THCA artifact comparison) | ✔ (time-only filter, full-matrix network, fit set = `clinTemplate[<network patients>,]`, `nevent` on full template) |
| O14 0.05 summary filter  | no (merge-introduced regression; THCA all.tab comparison) | ✔ (frozen 0.05; pmodel governs step4 model selection only) |
| M1 `max(dd$id)`          | yes (main step5) | ✔ (dd non-empty by construction; `max(c(0, ...))` guard) |
| M2 `points()` on NULL    | yes (main step5) | ✔ (`if (nrow(ddd.best) > 0)`) |
| M3 hard-coding           | no (cases 2type/noclin = acceptance tests) | ✔ (name-based step2, optional clinical, config-driven filter, no lit rows) |
| E1 coxphf 1.13.4         | yes (env pin `CMP_RLIB`) | ✔ step4 (`rownames(dat) <- NULL` before coxphf; merged step5 fits no cox) |

## O15 — ViLoN partition drift vs the Jan-2023 production run (root cause)

*Question.* The merged pipeline on the author's root rda (Jan-17-2023,
md5 `650f9c0b`) reproduces the production **SNF** results to 10 digits
(O13) but **not** the production ViLoN partitions. Why, and is the
residual gap reducible?

### Timeline (ALL production artifacts are Jan 2023, not 2026)

| date (2023) | event |
|---|---|
| Jan 17 19:35 | root rda `rnaseq.meth.cnvsnp.T.comPatients.THCA.rda` written; `sample.vilon.zip.bak` (4 files incl. cnvsnp, 497 patients) — the author's demo input. Its meth CSV pairing **is** the root rda's pairing (P0). |
| Jan 20 15:10–18:16 | `orig.step2_normData.ViLoN.R` (untracked step1+2 combo, 8 cores) reads `tmp/vilon.online/intermediate_files/*.csv` (NOT the root rda), writes its own combined rda (`can="vilon.online"`; the Jan-20 rda is now deleted) + 1491 P.rnk (497 patients × 3 types). |
| Jan 21 15:49–51 | snakemake `p2bpg` (8 cores) → 1491 bpgs from the P.rnk files. |
| Jan 24 | commits `c71e38f`/`55bbec5` (web step1/step2 read config). |
| Jan 25 16:02–16:21 | step4 run → ViLoN/SNF/LRA results, 496 patients (clinical filter drops A3NN, `daystolastfollowup=0`), `vilon.online_cnvsnp.meth.rnaseq-int.*.Rda` + cluster CSVs. |
| Jan 29 | re-upload: 3-file zip (no cnvsnp, 40-patient subset), failed snakemake 21:16; `all.tab` + PDF 16:41–45. Run-dir `config.txt` (mtime Jan 17): `online.kmin 2`, `online.kmax 9`, `pmodel 1`, `ppairwise 0.05`, `coxfor all`, `kmfor best`. |
| Jan 31 20:01 | commit `2cdf0ea` — **after** the production run. |
| Feb 3 / Feb 10 | post-run dirty edits: step4 per-patient range hard-coded 2/Inf + `set.seed(19340314)`; step2 logFC tie-break. |

Two bookkeeping facts: (1) the harness's frozen "online" snapshot was taken
from the **post-run dirty tree**, so it carries the 2/Inf hard-code, not the
committed production code; (2) the run host's worktree on Jan 25 was at
`55bbec5` + dirty files — the exact per-patient range state of the Jan-25
step4 is not recoverable from mtimes alone (the inf-probe below settles it
empirically).

### Root cause: production ViLoN ran on mislabelled meth data

1. **The production ViLoN consumed the intermediate-CSV lineage, not the
   root rda.**  `orig.step2` builds its rda from
   `intermediate_files/sample.*.csv`; step3 turns the P.rnk into bpgs;
   step4 (ViLoN) consumes the bpgs.  The Jan-20 rda and Jan-20 CSVs are
   gone (deleted / overwritten Jan 29), but the **Jan-29 re-upload zip
   preserves the same export**: its `sample.meth.csv` (40 patients, all in
   the 497) is mislabelled relative to the root, while its
   `sample.rnaseq.csv` matches the root **exactly** (max|Δ| = 0 over all
   genes/patients).  Same export process, only the meth path is broken.
2. **The meth mislabelling is a fixed row permutation σ.**  Label order of
   the Jan-29 CSV = the root gene list (23400, same set, same order); row
   *i* holds the values of root row σ(i) **simultaneously for all 40
   patients** (5-patient, 8-dp value-hash row match; every row resolved
   uniquely).  Not a column (per-patient) shuffle, not a value change:
   e.g. the row labelled `DAPK1` in the Jan-29 CSV holds the values of
   root row 12541's true owner shifted by one position; `RBL2` holds the
   values of root row 20368 (`LOC728392;NLRP1`).
3. **The Jan-20 P.rnk carries the same σ.**  A patient's P.rnk P-values
   are exactly the root's fresh-fit P-values rearranged (multiset identical
   to 7 dp); matching them position-by-position (TCGA-FE-A233: 20636/23400
   resolved, the rest P-ties) recovers a permutation agreeing with σ on
   the resolved positions (12206 fixed points vs σ's 13768 — the
   difference is the 2764 P-tie-ambiguous rows).  Both intermediate-CSV
   generations (Jan-20 and Jan-29) come from one mislabelled-export
   lineage.
4. **Structure of σ** (from the Jan-29 CSV, 23400 rows):
   * 13768 fixed / 9632 moved; 99 non-trivial cycles (longest 6795).
   * The moved positions form **93 contiguous runs** (length 2–1580,
     median 3), and **every run is a pure cyclic rotation** of its
     values: most runs are a 1-step shift (e.g.
     `FBXO47→DOK5→CD7→…→FBXO47`), the tail region 16437–23400 is
     predominantly a 2-step shift, and a few runs carry a large constant
     shift (139 on 2411–2572, 58 on 2801–2859, 40 on 3117–3157).
   * 82.9 % of all genes are displaced ≤ 1 position, 99.0 % ≤ 5,
     99.9 % ≤ 50 (max 6977).
   * **Same source, both CSV generations:** the Jan-20 P.rnk-implied
     permutation agrees with σ at **100 %** of resolved positions for two
     independently tested patients (TCGA-FE-A233 20636/20636;
     TCGA-4C-A93U 20439/20439; unresolved = P-tie rows).  (The earlier
     "0/19182 cross-patient agreement" was an indexing bug in the first
     analysis script — each P.rnk file is sorted by that patient's own P
     values, so the files' ID orders differ; fixed in `perm4.R`.)
   → a *local-alignment* signature: a cumulative row offset that steps up
   and is compensated at run boundaries (the classic shape of duplicated
   value rows in a probe→gene aggregation — e.g. one value row per
   constituent gene for a multi-gene probe group such as `ZEB1;LOC220930`
   — followed by positional write-out against the unique label list).
   Not random, not sorted (sort / rev-sort match 0.0 %), not
   first-appearance-in-probe order (the 450K manifest is unobtainable
   from this network — UCSC/GDC/cBioPortal endpoints all 404/error — so
   the exact export script cannot be reconstructed).  No writer of these
   CSVs exists in the web repo or the run host (file search negative);
   the zips were authored out-of-repo.
5. **Why SNF/LRA reproduce but ViLoN does not.**  All three methods ran on
   the same mislabelled Jan-20 rda.  SNF's `affinityMatrix` builds
   sample×sample kNN graphs **per feature vector**; a gene row
   permutation only re-assigns feature *names* — the multiset of feature
   vectors is unchanged, so W (and every SNF/LRA result) is
   **invariant** to the mislabelling.  ViLoN is not invariant: a bpg row
   carries the pathway membership of its **label** but the statistic
   values of the gene its **row** holds, so the `t(bpg) %*% bpg`
   pathway-adjacency is scrambled → different per-patient communities →
   different integrated partitions.  This is the whole ViLoN drift.

### Probe matrix (production bpgs; prod R 4.1.2 ≡ my R 4.3.1, identical ARI)

| recipe (per-patient explore) | ARI vs production, k = 2…9 |
|---|---|
| 2/9 + production bpgs, sorted patient order (first probe) | 1.0 / 1.0 / 1.0 / 0.4238 / 1.0 / 1.0 / 0.9943 / 0.5791 — the k=5/8/9 gap was the patient-order artifact (next line) |
| 2/9 + production bpgs, **production patient order** | **1.0 / 1.0 / 1.0 / 1.0 / 1.0 / 1.0 / 1.0 / 1.0** (exact sizes at every k; `/tmp/opencode/ordertest.log`) |
| 2/Inf + production bpgs, **production patient order** | 0.7059 / 0.5331 / 0.4925 / 0.3554 / 0.3290 / 0.2935 / 0.4016 / 0.3940 — 2/Inf with production's own bpgs still drifts substantially; the 2/Inf fused A itself differs from the 2/9 A (max element |diff| 0.135) (per-patient stage `/tmp/opencode/inf_prodbpg.log`, production-order final stage `/tmp/opencode/infprodorder.log`, prod R 4.1.2, 64 cores; note: that log's "sorted" column is positional-misalignment garbage — only the prod-order column is valid) |
| 2/Inf + clean (my) bpgs | raw label agreement 8.5–81.2 % across k |
| 2/9 + clean (my) bpgs | 93.5 / 25.4 / 5.4 / 0 / 0 / 0 / 0.2 / 9.3 % (raw) |

Reading: with the **same bpgs** and the **production patient order**, 2/9
reproduces all 8 partitions exactly (table below) — the mislabelled data
(not the recipe, not any environment) is the sole drift source vs the
clean-data pipeline; with **clean bpgs** even the matching recipe drifts,
because the clean data gives different pathway-adjacencies.  The 2/Inf
row (completed 2026-12-06) shows the recipe itself matters on production
inputs: even with production's own bpgs and order, 2/9 lands at ARI
1.0 × 8 while 2/Inf lands at ARI 0.29–0.71 — **production behaved as
2/9**, and the verdict is now probe-verified on every matrix cell.  The
production partition is therefore an artifact of mislabelled input, **not**
a benchmark the merged pipeline should chase — the reproduction target
remains the frozen standalone recipe on the root rda.

### Determinism and the k=5/8/9 residual — SETTLED (patient order)

In the prod env (R 4.1.2, limma 3.50.1, edgeR 3.36.0, **blockmodels
1.1.5 — the only CRAN version since 2021-12-01**, so no 2023 version
drift is possible):

* `BM_gaussian` uses **no RNG anywhere** (deparse scan of the entire
  blockmodels namespace: zero `runif/rnorm/sample/set.seed` in any
  function).  Both the per-patient and the final stage are fully
  deterministic given their input matrices; `ncores` (8 prod vs 64 probe)
  cannot matter.
* Re-runs confirm: final stage on the saved A — ARI 1.000000 at cn =
  5/8/9; per-patient re-runs (3 patients × 3 types) — selOpt identical,
  communities 186/186.
* R/limma/edgeR version: ARI identical in R 4.3.1 and R 4.1.2 (fresh-fit
  P-values agree to ~1e-13).

The k=5/8/9 mismatch of the first probe was a **probe artifact**: the
probe built the integrated A in *sorted* patient order, while step4 (and
the production run) order patients by the **clinical CSV**.  `BM_gaussian`
(V-EM) updates nodes sequentially, so the node order of A selects between
competitive solutions.  Re-running the final stage on the *same* A,
reordered to the production patient order (row order of the production
cluster CSVs), reproduces **every** production partition exactly:

| cn | sizes | ARI vs production (prod order) | ARI vs production (sorted order, first probe) |
|---|---|---|---|
| 2 | 323/173 | **1.000000** | 1.0 |
| 3 | 201/190/105 | **1.000000** | 1.0 |
| 4 | 185/133/118/60 | **1.000000** | 1.0 |
| 5 | 151/118/109/59/59 | **1.000000** | 0.4238 |
| 6 | 122/115/78/75/57/49 | **1.000000** | 1.0 |
| 7 | 105/95/76/74/57/49/40 | **1.000000** | 1.0 |
| 8 | 82/74/62/62/58/54/54/50 | **1.000000** | 0.9943 |
| 9 | 72/68/60/56/54/51/49/49/37 | **1.000000** | 0.5791 |

(control: sorted-order re-run reproduces the probe's saved partitions at
ARI 1.000000 in all 8 cns; a third ordering — combined-rda column order —
gives ARI ≈ 0 in every cn, i.e. the order is decisive, not cosmetic).
The production order itself is the author's Jan-17 clinical CSV (503 rows,
`sample.vilon.zip.bak`) with the 7 filter-dropped patients (incl.
TCGA-FY-A3NN) removed — verified: subset + fully preserved row order
(adjacent-preservation 1.0).  The merged step4 derives its patient order
from the clinical CSV exactly this way, so it carries the production
convention by construction.

**Complete explanation of the ViLoN drift, no irreducible component:**
production ViLoN = production (mislabelled) bpgs → per-patient 2/9
communities → VI → A **in clinical-CSV patient order** → deterministic
SBM per cn.  The merged step4 uses the same clinical-order convention, so
it reproduces the production partitions exactly when given the same
inputs; my clean-data (root rda) run differs only because the clean data
gives different pathway-adjacencies (the σ effect).  The production
partition is an artifact of mislabelled input, not a benchmark to chase.

*Open (archival completeness only) — RESOLVED 2026-12-06:* the 2/Inf +
production-bpgs probe (per-patient `/tmp/opencode/inf_prodbpg.log`,
production-order final stage `/tmp/opencode/infprodorder.log`, prod R
4.1.2) gives ARI 0.29–0.71 vs production (k=2 0.706, k=3 0.533,
k=4 0.493, k=5 0.355, k=6 0.329, k=7 0.294, k=8 0.402, k=9 0.394), with
the 2/Inf fused A itself differing from the 2/9 A (max element |diff|
0.135) — so production's Jan-25 behavior is the config-driven **2/9**, not
a 2/Inf state (every matrix cell is now probe-verified; 2/9 + production
bpgs + production order is exact, ARI 1.0 × 8).  It does not change the
deliverable: merged default 2/Inf = paper recipe (D1), and the merged
pipeline reproduces production either way on identical inputs.

### P0 anchor (is the root rda's pairing biologically correct?)

External verification was blocked (GDC file API decommissioned → 404 on
all path variants; cBioPortal discovery API 404; UCSC hgdownload 196-byte
error page; Bioconductor 450k annotation fetch failed).  Internal evidence
favors P0:

* the jan29 **rnaseq** from the same export process matches the root
  exactly — the export machinery is sound, only meth aggregation broke;
* biological panel (root values, 497 patients): `RUNX3` m≈+3.36, `FANCF`
  +3.22, `NHLH1` +3.30, `MT1G` +2.10 — hypermethylated in ~100 % of
  patients, the established prostate-adenocarcinoma signature; `DAPK1`
  root m≈+2.29 (98 % hypermethylated) matches the literature, while the
  jan29 row labelled `DAPK1` holds a different gene's values (m≈+0.42);
* the earlier LOC144438 outlier check favored P0;
* provenance: root rda ≡ `sample.vilon.zip.bak` (the author's own
  Jan-17 demo input) and is what the paper-reproduction and merged
  pipeline consume.

### Deliverable-code consequences

* **O10 correction text (the "Step4 bugs" entry) was rewritten
  2026-12-06** to match the probe verdict: the "production explores to
  k = 35" sentence (which described the clean-data 2/Inf run) is gone;
  production's per-patient behavior is 2/9 per the probe matrix.  The O10
  *crash* fix and the merged default 2/Inf (paper recipe) stand —
  decision D1.
* Merged `step4_ViLoN.R:219-230` comment now states the recipe facts
  (standalone 2/Inf = paper recipe; frozen web snapshot = post-run dirty
  state; production behaved as 2/9 per the probe matrix above).
* **cbind bug class (frozen standalone; checked, documented):** frozen
  standalone `step1_getData.ViLoN.R:65` (+ `not.needed.alt.step1`:90–102)
  does `cbind(m.unique[,"gene"], M)` where `M = aggregate(..., list(Gene_Symbol),
  median)` returns **alphabetically sorted** rows (character `Gene_Symbol`
  coerced to factor; verified in R 4.1.2) while `unique(Gene_Symbol)` is
  first-appearance order — i.e. the same label-order/value-order mismatch
  class as the production mislabelling (though the production σ is NOT the
  sort permutation — 0 % match — so it is a sibling instance, not the same
  bug).  The merged `step1_getData.ViLoN.R` was checked (2026-12-06):
  **not affected** — it reads local CSVs and promotes row names, with no
  probe→gene aggregation; a `cbind`/`aggregate(` scan of the whole merged
  tree finds only legitimate column joins.  The bug class exists only in
  the frozen standalone's TCGA2STAT download flow, which the merged
  pipeline replaced (merge step 2) and which the paper-repro run never
  executes.  Disposition: **document only** — the frozen sources stay
  frozen (patching them would break the freeze contract), no deliverable
  code change; user confirmation of this disposition is requested.

## Merge step 1 (done): config contract + code root

Deliverables: `vilon_common.R` (shared preamble), `config.txt` (runnable
default set at the repo root), `tests/test_vilon_common.R` (green: code-root
resolution, defaults, parse, overrides, repo-file validation, choice check).

### Code root vs working root

The frozen sources assume code and data in ONE flat directory (all shared
refs CWD-relative: `tools/genBPGs.pl`, `data/*.tsv`, `literature/*.txt`,
`LRAcluster/R/*.R`).  The merged standalone separates the two:

* **Code root** = the repo dir (`vilon_common.R`, `tools/`, `data/`,
  `literature/`, `LRAcluster/`).  Resolution order: `VILON_ROOT` env var →
  CWD, if it contains the marker `tools/genBPGs.pl` → hard error with
  remedy.
* **Working root** = the CWD: input CSVs, `config.txt`, intermediates and
  `results/` (online's flat model).

Every shared-code reference goes through `vilon_asset()` /
`vilon_data_file()` / `vilon_tool()` / `vilon_literature_file()` /
`vilon_lra_source()`; all data I/O stays CWD-relative.  Each merged step
begins with:

    source(file.path(Sys.getenv("VILON_ROOT", unset = getwd()),
                     "vilon_common.R"))

Harness note (merge step 7): `merged` runs from the run dir, so the harness
must export `VILON_ROOT=<repo root>` for those runs.

### config.txt contract

Flat `key<TAB>value`; `#`/blank lines ignored; the file is OPTIONAL (the
defaults apply); unknown keys warn and are ignored.  Read by
`vilon_common.R::vilon_read_config()` into the 1-row **character**
`cfgTable` (steps consume via `as.numeric(cfgTable$kmin)` etc.).  The
repo-root `config.txt` is the documented default set; a working-dir copy
overrides key by key.  Key names are the frozen online names with the
`online.` prefix dropped (the online code reads them as
`cfgTable$online.<key>`).

| key | default | read by (frozen online refs) | notes |
|---|---|---|---|
| `kmin` | 2 | step4 ViLoN :303 / SNF :109 / LRA :85; step5 :120 (kmfor=all) | cluster-range lower bound |
| `kmax` | 9 | step4 ViLoN :304 / SNF :110 / LRA :86; step5 :121 | merged clamps to `min(kmax, n-1)` (O10) |
| `pmodel` | 1 | step4 ViLoN :383 / SNF :151 / LRA :122; step5 :93 | model-level q threshold |
| `ppairwise` | 0.05 | step4 ViLoN :384 / SNF :152 / LRA :123 | facet (pairwise) prob threshold |
| `coxfor` | all | **dead key in the frozen online** (config.txt only, never read) | merged step4 implements it: `all` = fit cox for every k in range (online behavior) / `best` = best-AIC k only / `none` = clustering only, no stats rows |
| `kmfor` | best | step5 :114, :118 | `all` / `best` / `none` |
| `snf` | snf | step4_SNF :10 (`=="snf"` gate) | `none` disables SNF |
| `lra` | lra | LRA step4 :11 (`=="lra"` gate) | `none` disables LRA |
| `cores` | 8 | step1 :18, step2 :27, step4 ViLoN :106 | read by the frozen code but **absent from the frozen config.txt** |
| `snf.K` | 5 | new — frozen hard-codes `K = 20` (step4_SNF :20) | merged clamps to `n-1` (O10) |
| `snf.alpha` | 0.5 | new — frozen hard-codes `alpha = 0.5` (:21) | |
| `snf.T` | 10 | new — frozen hard-codes `T = 10` (:22) | |
| `litbench` | none | new — frozen main hard-wired the TCGA ccRCC reference table ON (step5 :67) | opt-in (merge step 6): `none` or a table name in the code root's `literature/`; its q < 0.05 rows join the summary table + comparison.png as `clinical` reference points; absent-in-meta = `none` |

`clinical` is **not** a config key: step1 auto-sets it (frozen step1 :47,
when a clinical CSV is present in the working dir) and step5 :10 reads it;
the merged version keeps that (merged key name `clinical`).

Parse notes: values are stored as character; `read.table` normalizes
numeric-looking values ("9.0" → "9") and the steps coerce with
`as.numeric()` anyway.  The frozen `row.names=1` + `t()` transpose read was
replaced by a plain two-column `key/value` parse (the transpose path lost
its names after `[[1]]` extraction, silently yielding zero overrides).

## Merge step 2 (done): step1 CSV reader, auto-derived can, inroot/outroot

Deliverables: `step1_getData.ViLoN.R` (rewritten: the TCGA2STAT download
flow is replaced by a local-CSV reader; the file NAME is kept so the
`step1 -> step2 -> ...` invocation is unchanged),
`vilon_common.R::vilon_promote_rownames()`, `tests/test_step1_readData.R`
(green: 29 checks — round-trips, both CSV quoting styles, config
defaults/overrides, flat model, all failure modes).

### CLI / roots

    Rscript step1_getData.ViLoN.R [inroot] [outroot]      (both default ".")

inroot holds the input CSVs (+ optional config.txt); outroot receives the
artifacts.  `inroot == outroot == "."` is the flat working-dir model
(online's).  Downstream steps (merge steps 3-5) take `[outroot]` and find
their inputs there via the meta rda (see below).

### Input contract

* EVERY `*.csv` in inroot is named `<can>.<type>.csv`; `can` = first
  dot-token (auto-derived, must be identical across all files — this
  replaces the frozen hard-codes: main `can <- "THCA"`, online
  `can <- "vilon.online"`); `type` = last dot-token (online's rule).
  Strict errors: no CSVs, bare type name, mismatched can, duplicate
  types, multiple clinical files.
* CSV layout: first column = feature IDs (data types) / sample IDs
  (clinical) with an EMPTY header cell; remaining columns = one per
  patient, numeric (validated).  Clinical keeps/synthesizes a `sample`
  column; empty cells in clinical character columns are normalized to
  NA (CSVs have no missing marker).
* `read.csv(..., check.names = FALSE)`: input names are never mangled
  (e.g. "Composite Element REF", dashed TCGA barcodes).

### Output contract (artifacts, in outroot)

* `<dataTypes>.T.comPatients.<can>.rda` — objects `<type>T` as MATRICES
  (gene rows x patient cols) + `clinicalData` (data.frame, leading
  `sample` column).  `dataTypes` is in `dir()` (alphabetical) order, as
  in the online step1.
* `meta.T.comPatients.<can>.rda` — `nData`, `dataTypes`,
  `dataTypesVoom`, `cfgTable` (12 keys + auto `clinical`).  Downstream
  steps glob exactly ONE `meta.T.comPatients.*.rda` in outroot (one
  analysis per working dir), take `can` from its name, and rebuild the
  combined-rda name from `dataTypes` (a `*.T.comPatients.<can>.rda` glob
  would also match the `meta.` file).

### Findings (R 4.3.1 on this box)

* base `read.csv`/`read.table` does NOT promote an unnamed leading
  column to row names (the new backported read.table's `rlabp` heuristic
  only fires when the header has one more field than the data rows).
  Hence the explicit `vilon_promote_rownames()` (leading character
  column named `""`/`X`, no NAs/dups -> row names).
* `data.frame(...)` applies `check.names` at construction (test-design
  trap: names were mangled before they ever hit a CSV).
* The fixture's clinical is a character matrix; the CSV round-trip
  legitimately parses `"74"` -> 74, so downstream clinical columns are
  numeric (better for Surv()).

Harness note (merge step 7): `merged` runs must materialize the INPUT
CSVs (`<can>.<type>.csv` from the fixture) and actually RUN step1
(`CMP_STEPS` gains `step1` for layout `merged` only), so the CSV
contract is exercised end-to-end; `VILON_ROOT` must point at the repo
root.

## Merge step 3 (done): step2/step3 re-parameterized

Deliverables: `step2_normData.ViLoN.R` (rewritten),
`step3_genBPGs.ViLoN.py` (rewritten), `tests/test_step2_normData.R`
(green: 16 checks — synthetic end-to-end, frozen-main equivalence,
failure modes) and the `cmp_key_of` update in
`tests/compare/lib/compare-lib.R`.

### step2 (merged)

    Rscript step2_normData.ViLoN.R [outroot]        (default ".")

* Nothing hard-coded: `can`, `dataTypes`, `dataTypesVoom`, `nData` and
  `cores` all come from the single `meta.T.comPatients.*.rda` in
  outroot (glob `^meta[.]T[.]comPatients[.][^.]+[.]rda$`, exactly one
  required — one analysis per working dir; `can` parsed from the
  file name; the combined-rda name is rebuilt from `dataTypes` because
  a `*.T.comPatients.<can>.rda` glob would also match the meta file).
* NAME-based indexing: the combined rda is indexed by `<type>T`
  (main's positional `Data[[1]][[n]]` removed — M3).
* `voomAvsB`/`limmaAvsB` bodies are byte-identical to the frozen
  versions (same limma/edgeR calls -> comparable numerics).
* Ranking: online's tie-break (P desc, then logFC desc; logFC dropped
  before writing) — main sorted by P only (row ORDER may differ; the
  harness compares content and reports order separately).
* Output: `<outroot>/normalized/<can>.<type>.<method>.<patient>.prior01.P.rnk`
  — **no `1t_nt.` token** (O7 fixed at the source: the constant token
  had no semantic value and broke patient-ID parsing by positional
  dot-tokens downstream; the frozen versions keep it, so the harness
  canonical keyer must accept both styles — see below).
* `registerDoMC(ncores)` kept at top level with the variable argument
  (the harness determinism patch anchors on this single call).

### step3 (merged)

    cd <outroot>
    snakemake -s <code-root>/step3_genBPGs.ViLoN.py -j N

* Flat CWD model (as online): converts everything in
  `normalized/*.P.rnk` to `bpgs/*.bpg` (name = rnk name with
  `.P.rnk` -> `.bpg`); no cancer-type token needed (discovery is
  pattern-based; the frozen `CAN` variable was unused in both).
* Code-root assets (`tools/genBPGs.pl`, `data/c5.bp...`,
  `data/c2.cp...`) resolve via marker-validated `VILON_ROOT` >
  script's own dir (through `workflow.snakefile`) > CWD — mirrors
  `vilon_common.R` on the R side.
* The rule shell now does `mkdir -p {OUTDIR}` (snakemake does not
  create parent dirs for shell outputs; the frozen `> {output}`
  redirect fails when `bpgs/` is absent — observed on snakemake
  9.27.2).
* `perl tools/genBPGs.pl` is identical in both frozen versions (no
  merge delta there).

### Harness change (frozen-compatible)

* `cmp_key_of()` re-anchored on the method token:
  `<can>.<type>.<method>[.1t_nt].<patient>.prior01.(P.rnk|bpg)` —
  `1t_nt` optional, patient = everything after the method token (dot
  barcodes survive).  Verified: all 1056 pre-existing frozen
  rnk/bpg file names yield byte-identical canonical keys under the
  old and the new function.

### Findings

* `vapply(X, f, character(1))` NAMES its result with X (the file
  names): `identical()` on two such vectors from different inputs is
  FALSE even when all values match (test-design trap; `unname()`).
* Under snakemake >= 8 (checked 9.27.2) the job SUBPROCESS re-execs
  the workflow file, so `__file__` points into the snakemake package.
  `workflow.snakefile` is the reliable global (present at module top
  level AND in rule bodies, correct in the job subprocess too).
* `save(NULL, file=...)` errors on current R ("object 'NULL' not
  found") — test dummies must save a real object.

### Equivalence evidence (pre-harness)

* `tests/test_step2_normData.R` section B: merged step1+step2 on the
  real 8-patient fixture reproduce the frozen **main** step2 ranked
  lists (24/24 lists; max |P diff| = 6.8e-14 through the CSV
  round-trip).
* The snakemake rule's bpg output is byte-identical to a direct
  `perl genBPGs.pl` invocation with the same inputs (checked with the
  full data/ gene-set tables).

Harness note (merge step 7): the merged runs materialize the INPUT
CSVs and run the real step1 (`CMP_STEPS` gains `step1` for layout
`merged` only); the merged step2 then runs with CWD = the run dir and
NO CLI argument (outroot defaults to "."), with `VILON_ROOT` exported
at the repo root so the patched step scripts can source
`vilon_common.R` (the run dir only carries a symlinked
`tools/genBPGs.pl` marker, not the preamble).

## Merge step 4 (done): step4 stratification — parameterized + robust

Deliverables: `step4_ViLoN.R`, `step4_SNF.R`,
`LRAcluster/step4_LRAcluster.R` (all three rewritten),
`tests/test_step4_stratification.R` (green — 3 sections, ~70 checks:
24-patient full pipeline step1→4c, 8-patient zero-event acceptance,
24-patient noclin), plus the `_gene_sets()` CWD-first fix in
`step3_genBPGs.ViLoN.py` (working-root `data/` wins when BOTH the GO
and KEGG tables are present there, otherwise code root — so a run
extracts consistently from one place).

### Invocation

    Rscript step4_ViLoN.R
    Rscript step4_SNF.R
    Rscript LRAcluster/step4_LRAcluster.R

All three run FROM the working root (the flat CWD model, as online);
no CLI arguments.  The preamble is the merged step2 pattern: glob
exactly ONE `meta.T.comPatients.*.rda` in CWD, take `can` from its
name, take `dataTypes`/`dataTypesVoom`/`cfgTable` from it and rebuild
the combined-rda name from `dataTypes`; `Data <- mget(load(cachefile))`
— name-based access everywhere (M3).

### Toggles

`snf` / `lra` are config choices checked via `vilon_check_choice()`
right after the meta load: `none` → cat + no-op (frozen gate was
`cfgTable$online.snf == "snf"`).  ViLoN has no toggle.

### bpg discovery (O7)

No grepl/tail parsing: the file names are constructed exactly as
`<can>.<type>.<method>.<patient>.prior01` + netSuffix `.bpg`
(`paste0` — `file.path()` treats `.bpg` as a directory, see Findings),
the method from `dataTypesVoom` (rnaseq → `limmaTMMVoom`, else
`scaleLimma`).  The patient set is carried explicitly: `samClinical`
(all data-matrix columns in the noclin case), cumulatively filtered to
the patients with a bpg in EVERY type; a hard error names the type
that has no bpgs at all.  `nPatients` = the final count (feeds the O8
`fullSize` and the O10 clamps).

### Clinical handling

* Core columns `daystolastfollowup`/`daystodeath`/`vitalstatus` are
  REQUIRED (hard error); `gender`/`yearstobirth`/`pathologicstage`
  are soft-NA via `grab()` (SNF/LRA's KM frames need age/stage, ViLoN's
  KM needs sex; NA is legal).
* `align_clinical()`: direct `intersect` first; else dash→dot or
  dot→dash re-keying of the barcodes (whichever matches more wins, a
  NOTE is printed); else hard error.  The frozen code assumed the
  names match.
* noclin: cluster CSVs only — no KM rdas, no stats rda, no cox fits.

### Robustness (O10) + coxfor

* Clamps: `topC <- min(kmax, max(kmin, nPatients - 1))`;
  `cns <- if (kmin <= topC) kmin:topC else integer(0)`; SNF uses
  `SNF(distData, min(K, nPatients - 1), T)`; LRA keeps the frozen
  per-patient SBM explore range (config kmin:kmax).
* Zero-event: `nevent <- sum(dat$censor)` on the FIT frame;
  `coxfor != "none" && nevent > 0 && nrow(dat) > 1` → fit
  (`rownames(dat) <- NULL` first, E1) under `options(warn=2)` +
  `try(coxphf(...))` (the frozen pattern, kept); else an explicit slot
  `fits[['int']][[cn]] <- list(try(stop("cox fit skipped: no survival
  events in the fit set")))` — a try()-compatible error object, so the
  downstream try()-based stats path works WITHOUT relying on
  warn=2 → error escalation.
* `coxfor` (a DEAD key in the frozen online: present in config.txt,
  never read by any script): `all` = fit cox for every cn (the frozen
  behavior); `best` = fit all, keep the min-AIC row only (try-errors
  score Inf; survivors still face pvalThr); `none` = no fits →
  0-row stats.
* SNF K/alpha/T from config (`snf.K`/`snf.alpha`/`snf.T`, defaults
  5/0.5/10 — frozen hard-coded 20/0.5/10).
* LRA: `lapply` over the types (O9) with `names(data) <- dataTypes`;
  distribution map rnaseq → poisson, meth/cnvsnp → gaussian; the five
  `LRAcluster/R/*.R` sources come from `vilon_lra_dir()`.

### Stats table (O5, O8)

* Schema = the frozen 17-col `my.stats` (all character, built via
  `c()`) + `fullSize` (numeric = nPatients; O8: the frozen read
  `dim(t(Data$rnaseqT))[1]`, which breaks for any type set without
  rnaseq) + `meth` (the frozen spelling, kept for compatibility) +
  `met` (O5: the name step5 actually reads) = 20 cols.
* ALWAYS saved, even with 0 rows (a 0-row × 20-col data.frame —
  `save(NULL, ...)` errors); rda name
  `<can>_<dataTypes>-int.<met>.Rda` (e.g.
  `THCA_cnvsnp.meth.rnaseq-int.ViLoN.Rda`; `dataTypes` in alphabetical
  order, as in step1's `dir()`).
* Every scalar assignment into the frame is `rep(x, nrow(stats))`
  (a bare scalar into a 0-row data frame errors — see Findings).

### Kept frozen

`set.seed(19340314)` per cn; `x[samData, samData]`; the
`thrs[[d]][i]` NA no-op threshold pattern (verified safe on R 4.3.1:
`m[m <= NA] <- 0` is a silent no-op); KM rda names
`vilon./snf./lra.clusters.<cn>.Rda` and their frame shapes (ViLoN:
sample,time,censor,status,sex,int,intF; SNF/LRA add age,stage); the
ViLoN cluster CSV = `write.table(clustering, ...)` with default
row.names=TRUE (patient rows, V1..Vk + cluster); `pvalThr = pmodel`,
`probThr = ppairwise`; the `cat(paste(my.stats, ...))` progress lines.
step4a keeps exactly ONE `registerDoMC(` (the harness determinism
anchor); SNF/LRA have none.

### Test design (`tests/test_step4_stratification.R`)

Three sections, stages memoized under
`/tmp/opencode/vilon_step4_test` (done markers; a `VERSION` bump wipes
them; per-stage logs in `base/logs/`):

* **A — 24-patient full pipeline**: the REAL step1→step2→step3
  (snakemake)→step4a/b/c on the 24-patient fixture (16 survival
  events).  Asserts the exact artifact sets (cluster CSVs + KM rdas
  for k = 2..9 × 3 methods), the CSV content shapes (hard labels in
  1..k, soft Z in [0,1], sample/int columns), the KM frames (16
  events; age/stage present) and the stats rdas (20-col schema,
  fullSize = 24, met = meth, 0 ≤ nSig ≤ cn-1; observed model rows:
  ViLoN 1, SNF 6, LRA 6).
* **B — 8-patient zero-event acceptance (O10)**: the all-alive
  fixture.  cns clamp to 2..7 (no k > n-1); all three steps exit 0;
  cluster CSVs + KM rdas exactly k = 2..7; stats rdas are 0-row with
  the full schema (fullSize = 8, met/meth set).
* **C — 24-patient noclin**: A's workspace minus clinicalData (the
  combined rda is stripped, the meta's `cfgTable$clinical` set to
  FALSE, and A's run artifacts + stale C done-markers wiped so C's
  expected outputs are exactly what C's own runs write).  Cluster
  CSVs only; no stats rdas, no KM rdas.

The test seeds the gene-set extracts (300 GO × 40 KEGG, md5-verified
against the harness run data files) into each working root's `data/`
under the canonical `c5.bp...`/`c2.cp...` names, so the bpg dims and
the step4a nodeNames agree (40 KEGG names = 40 bpg columns).

### Findings (R 4.3.1 on this box)

* **`file.path()` and leading-dot components**:
  `file.path("./bpgs/", "stem", ".bpg")` → `"./bpgs/stem/.bpg"` —
  a last component starting with `.` is treated as a DIRECTORY name,
  not an extension.  All bpg path construction in step4a uses
  `paste0`.  (Caught at run time: the bpg existence check returned
  FALSE for all 72 files.)
* **`save()` is NSE over `...`**: `save(x = env$x, file = f)` looks up
  the EXPRESSION as an object name → `objects 'env$x' not found`.
  Only plain symbols resolve (in the target environment).  For
  save-the-whole-env use `save(list = ls(env), file = f, envir = env)`.
* **Scalar assignment into a 0-row data frame errors**:
  `stats$meth <- "ViLoN"` → `replacement has 1 row, data has 0`.
  Use `rep("ViLoN", nrow(stats))` (this is what the 0-row stats path
  hit).
* **Non-function in call position**: passing an evaluated
  non-function where a function promise is expected reports
  `Error in runner() : could not find function "runner"` (NOT
  "attempt to apply non-function") — pass closures, not call results.
* **blockmodels 1.1.5 positional semantics**: `res$memberships` and
  `res$ICL` are unnamed POSITIONAL lists.  With
  `explore_min = explore_max = cn` the list is filled for k = 1..cn,
  so frozen main's `[[cn]]` selection is valid; with min ≠ max its
  length is max−min+1 and the per-patient `which.max(ICL)` positions
  apply.  Both frozen selection patterns verified against a direct
  probe.
* **dataTypes are alphabetical** (step1's `dir()`), so the combined
  rda's object order (`save(list = ls(env))`) is alphabetical too:
  for the 3-type set `Data[[1]]` is `cnvsnpT`, never the clinical
  frame — name-based indexing everywhere (M3, again).
* **nodeNames resolution** (step4a): the bpg columns are KEGG
  pathways, so the labels come from
  `c2.cp.kegg.v6.0.symbols.{ids,tsv}` — CWD `data/` first, code-root
  fallback; the `.ids` list is preferred, the `.tsv` first column the
  fallback (a NOTE is printed); hard error with remedy when neither
  matches the bpg column count.  The repo's full files are consistent
  (186 = 186 lines).
* **Post-commit fix — O12 (LRA determinism)**, found during merge
  step 5 while pinning the step-5 test's expected facet keys:
  `step4_LRAcluster.R` seeded neither the `LRAcluster()` call (whose
  iterations consume RNG) nor the per-cn `kmeans()` (random start), so
  fresh runs gave different LRA clusters/stats.  Now `set.seed(19340314)`
  before `LRAcluster()` and at the top of each cn iteration; md5-verified
  identical across fresh runs; the step-4 test was re-run on the seeded
  code (ALL PASS).  See register entry O12.

Harness note (merge step 7): the merged step4 runs from the run dir
(CWD = outroot, no CLI args) with `VILON_ROOT` exported at the repo
root; `CMP_SHIM[["merged"]]` stays NULL — no shims in the merged
copies.  The `tiny` case (8-patient, zero-event) exercises the O10
path end-to-end on the merged version and `noclin` the CSV-only path —
both are merged-version acceptance tests.

## Merge step 5 (done): step5 summary + figures — robust result block

Deliverables: `step5_genFigs.R` (rewritten),
`tests/test_step5_genFigs.R` (new — 7 sections A-G: 24-pat significant
run, 8-pat zero-event no-op, 24-pat noclin no-op, filter-empty no-op,
kmfor=all, kmfor=none, synthetic LRA facet proving the O6 prefix map),
`LRAcluster/step4_LRAcluster.R` (O12 seed fix — discovered while
establishing the step-5 test's expected values; see register), and the
merged branch of `cmp_step5_filter_empty` in
`tests/compare/lib/compare-lib.R` (pulled forward from step 7: the merged
meta name is per-analysis, so the filter-empty backstop reads
`cfgTable$pmodel` from the single `meta.T.comPatients.*.rda` in the run dir).

### Invocation

    Rscript step5_genFigs.R

Run FROM the working root, no arguments; the merged preamble (single
meta rda, `can` from its name, `cfgTable` from it).  Config keys read:
`pmodel` (the significance filter — frozen main hard-coded 0.05,
frozen online read `online.pmodel`), `kmfor` (all/best/none, checked
with `vilon_check_choice`), `kmin`/`kmax` (the kmfor=all range).

### The explicit no-op ladder

The frozen result block is only reachable through accidents (O1-O4);
the merged script makes "nothing to summarize" a first-class outcome.
Each no-op writes `results/nonesig.txt` — line 1 keeps the frozen
marker text `No significant model found.`, line 2 records the reason
— and exits 0:

1. no stats tables present (noclin: step4 writes them only with
   clinical data);
2. the bound stats frame is not a data frame (rbind error, message
   printed) or has 0 rows (zero-event cohort) — O2, plus the
   `seq(NROW())` trap below;
3. no model has a significant facet (every `log2HRs` empty — the
   facet expansion yields 0 rows);
4. no model clears the significance filter (post-filter dd empty).

Everything below the ladder is the significant-model path, where
`dd` is provably non-empty (O1 by construction — the frozen
`if (!is.na(dd))` tested `is.na()` on a data frame, a logical matrix).

### The result block

* Facet expansion (frozen math): one row per significant facet
  (`log2HRs`/`pFacs`/`grSize` split), `absHR = 2^|log2HR|`,
  `prod = (absHR-1)*grSize/fullSize*1000`, `refSize` from the `[…]`
  token.
* O3: the per-method BH adjustment rbinds ONLY the 15-col adjusted
  subsets (all identical columns); the untouched 20-col stats tables
  are never re-rbind'd.
* Filter: `q.model < pmodel`, with the `CMP_TEST_NONSIGNIF` test
  backstop (a documented harness hook: run the block even when nothing
  clears the filter — never set in production).
* Table: `results/significant_model_results.csv`, the frozen 12-col
  `tabSel`, ordered by -prod.
* KM curves (kmfor != none): ONLY the methods present in the
  post-filter table are iterated (`metTypes <- unique(dd$met)` — frozen
  semantics; a method whose facets all drop out gets no curves), per
  method `survfit(Surv(time,status)~intF)` on the step4 KM rda's `dat`,
  `ggsurvplot` (pval + method, rainbow palette, no risk table) to
  `png(type="cairo")`.  O6: the load uses the met → prefix map
  (ViLoN→`vilon`, SNF→`snf`, LRAcluster→`lra`) instead of `tolower(met)`.
  kmfor=best: the -prod-first cn per table method (`km_best_<met>.png`);
  kmfor=all: every cn whose cluster rda EXISTS (step4 clamps the range to
  n-1; a NOTE is printed when the config range is clamped), the best cn
  taking the `km_best_` name (frozen semantics), the rest
  `km_all_<met>.<cn>.png`.
* Trade-off figure: `results/comparison.png` — the frozen base-graphics
  plot (symbol size = product-score, per-method pch, per-method
  best-model markers, h=0 line), with the O4/M2 guards
  (`max(c(0, ...))`, `if (nrow(ddd.best) > 0)`).  All figures are
  cairo PNGs (PNG default; no X11 device — frozen main needed X11 +
  xvfb, frozen online already used png cairo).
* O4/M1/M2 fixed as above; the dead frozen label computations
  (`col.idx`, `allcols`, `labelsAll`, `pchSel`, `labels.uq`,
  `sel.uq`) are dropped (computed, never used).
* No literature rows by default: frozen main's active `litProd` (the
  TCGA ccRCC reference table) is opt-in via the `litbench` config key
  (merged in step 6; default `none` = merged behavior).
* `dev.off()` via `on.exit` in both the KM and the figure devices
  (closes on the normal path AND if plotting errors midway).

### Findings (new, this step)

* **`seq(NROW(d))` on a 0-row frame is `seq(0)` = `c(1, 0)`** — the
  frozen `d$id <- seq(NROW(d))` assigns a length-2 vector into a
  0-row frame ("replacement has 2 rows, data has 0").  The zero-event
  cohort hits this BEFORE any significance logic.  The merged no-op
  ladder exits first.
* **ggsurvplot re-evaluates `fit$call$data` outside the calling
  function's frame.**  `survfit(..., data = kmData$dat)` inside a
  closure fails with `object 'kmData' not found` when `ggsurvplot`
  re-evaluates the stored call (the frozen linear script hid this by
  keeping `kmData` a top-level variable).  The merged script exposes
  `kmData` in the global env for the plot's lifetime
  (`assign(..., envir = globalenv())`, removed via `on.exit`).
* **The fixture's real (SEEDED) data is significant under the default
  filter**: with pmodel = 1 the 24-patient stats expand to 3 facet rows
  (ViLoN cn2 q.model 0.031; SNF cn7/cn8 q.model 0.425) — the result block
  executes on REAL stats, not just the harness's synthetic synsig
  injection.  LRAcluster's stats hold 8 model rows (all q = 0.513 < 1)
  but every row has nSig = 0 / empty `log2HRs`, and the facet expansion
  correctly yields zero rows for it — real-data coverage of the drop
  path (test section A).  An unseeded RNG draw had once produced a
  significant LRA cn4 facet; O12's seed pins the deterministic outcome,
  and test section G's synthetic injection covers the LRA KM path instead.
* **O12 found while pinning the step-5 expectations** (fixed in step4c,
  see register): LRA stratification was non-deterministic between fresh
  R processes — unseeded `LRAcluster()` RNG consumption plus unseeded
  `kmeans` initialization.  Two fresh runs gave different LRA stats; after
  `set.seed(19340314)` before `LRAcluster()` and per cn before `kmeans()`,
  two fresh runs give byte-identical artifacts (md5-verified).  The step-4
  and step-5 tests were re-run on the seeded code (ALL PASS).

### Harness notes (merge step 7)

* The case expectations already carry `merged = ok6` for all five
  cases; `CMP_SHIM[["merged"]]` stays NULL — the merged step5 is
  robust unshimmed.  `cmp_run_step5` runs it from the run dir without
  xvfb (cairo only), and `cmp_collect_table`/`cmp_collect_figures`
  already read the merged artifacts (`results/significant_model_results.csv`,
  `results/*.png`) via the non-main branch.
* The synsig case's synthetic stats injection stays online-only; on
  the merged side the real stats clear the filter, so the block
  executes there without injection.

## Merge step 6 (done): TCGA/TCGA2STAT dropped + literature benchmark opt-in

Deliverables: `alt.step1_getData.ViLoN.R` removed (the TCGA2STAT
download flow — replaced by the CSV-based step1 in merge step 2; no
references remained), the `litbench` opt-in in `step5_genFigs.R` +
`vilon_common.R` + `config.txt`, and section H of
`tests/test_step5_genFigs.R` (ALL PASS).

### What was dropped

* `alt.step1_getData.ViLoN.R` — the TCGA2STAT/RTCGAToolbox download
  flow (`getTCGA()` calls, hard-coded `TCGA-THCA` projects).  The merged
  step1 reads input CSVs from the working root; the alt script was
  unreferenced.
* The merged step5 no longer reads the TCGA reference table by default
  (frozen main had `read.table("literature/tcga_cell14_clinRiskRes.txt")`
  hard-wired ON in the result block).

### What was kept (requirement: keep tests / literature / interactive plotting)

* `literature/` — the benchmark tooling (`survivalAnalysis.R`, which
  produces `tcga_cell14_clinRiskRes.txt` from the Cell 2014 TCGA-THCA
  data) and the benchmark table itself: the opt-in's source.
* `vilon_literature_file()` in `vilon_common.R` (code-root resolution,
  used by the opt-in).
* The `tests/` tree (old testthat suite + the compare harness).

### The opt-in design (`litbench`)

* Config key `litbench`, default `none` (documented in `config.txt` +
  `vilon_config_defaults()`).  Values: `none`, or the name of a
  benchmark table in the code root's `literature/` dir (existence
  checked with a clear error).
* When enabled, frozen-main semantics are restored exactly:
  `litProd$q < 0.05` filter (the table's own q, not pmodel),
  `litProd$AIC <- NA`, `litProd$q.model <- litProd$q`, ids extended
  beyond the facet rows, rbind into the 12-col table and into the
  comparison plot frame, `clinical` met plotted with pch 0 (invisible
  reference symbols), 5-entry legend with 'reference' + 'best model'.
* A key absent from an older meta rda (contract key added after the meta
  was written) reads as `none`.
* The no-op ladder is untouched: the literature table is an overlay of
  the significant-model result block; no significant model still means
  a clean no-op without a literature table.

### Findings (new, this step)

* The shipped `tcga_cell14_clinRiskRes.txt` holds 5 rows, 3 of which
  clear q < 0.05 (2 tcga14_macis cn4, 1 tcga14_risk cn3) — those are
  what test section H asserts.
* `Rscript -e '...' --args x`: `commandArgs(TRUE)` INCLUDES the
  `--args` token itself (R 4.3.1) — `[1]` is not the first user
  argument.  (Caught probing the opt-in; the test's `set_cfg()` uses a
  direct function call, so the test is unaffected.)

### Harness notes (merge step 7)

* Merged run dirs already get `literature/` symlinked (shared asset), so
  the opt-in works under the harness; the materialized config leaves
  `litbench` at its default `none`, so merged tables stay lit-free
  (consistent with the case expectations).

## Merge step 7 (done): cross-version harness green on `main,online,merged`

Deliverables: the `merged` version wired into `tests/compare/`
(compare-lib.R + compare.R), and a full 5-case x 3-version matrix
driven green: **unexpected outcomes 0, deterministic mismatches 0,
overall PASS, exit 0**.

### Wiring (all in `tests/compare/`)

* **`merged` as a first-class version**: `CMP_STEPS` gains `step1`
  (7 steps); `CMP_RUNNERS[["step1"]]` runs the real merged step1 in
  the run dir; the frozen versions skip step1 (materialized-rda
  world).  All five case expectations carry `step1` (`ok7`/`sk7`
  helpers; `ok6` = step2..step5).
* **Materialization**: merged run dirs are seeded with real step1
  inputs — `THCA.<type>.csv` per type + `THCA.clinical.csv` (dash
  barcodes verbatim, `sample` column) + an explicit `config.txt`
  (kmin 2, kmax 9, pmodel 1, ppairwise 0.05, coxfor all, kmfor best,
  litbench none, snf/lra on, cores 8, SNF K/alpha/T 5/0.5/10); `can`
  is auto-derived from the CSV names (= "THCA").  `cmp_write_input_csv`
  writes the leading ID column with an EMPTY header cell (step1
  promotes it to row names) at `format(digits=17, scientific=FALSE)`
  round-trip precision — write.table's default 7 significant digits
  would perturb the deterministic step2/step3 comparisons; exact
  round-trip verified on all fixture matrices + clinical.
* **Live-repo hashing**: the merged version's identity is the md5 of
  the actual pipeline sources (`MERGED_SRC_FILES`) + generation tag
  `MERGED_MAT_GEN = "1"` — a static manifest would mask in-repo
  edits, so any pipeline change re-materializes merged automatically.
  main/online keep `MAT_GEN = "4"` (frozen manifests), so their
  memoized runs are untouched.  `VILON_ROOT = <repo root>` is
  exported for every merged step run (code-root resolution; the repo
  `tools/genBPGs.pl` is byte-identical to both frozen copies,
  preserving step3 determinism).
* **Collectors**: `cmp_collect_step1` (combined rda + meta; sample
  names dash->dot); `cmp_collect_clusters`/`cmp_collect_km` prefix
  fixes (cluster-CSV prefix `LRA`, km-rda prefix `lra` — the O6
  pair); cluster-CSV normalization for the headerless 4-field ViLoN
  schema (patient in the row-name column -> `sample` column; SNF/LRA
  already write a `sample` column).
* **Report**: step1 in the collect/pair/det-mismatch set (always n/a
  cross-version — step1 is merged-only — so no gate risk), manifest
  header via `cmp_manifest_lines()`, and per-case expected-diff
  causes for the missing step4/5 artifacts (noclin: no clinical ->
  cox never runs; tiny: zero events; 2type: main hard-codes 3 types
  and fails at step2).

### Matrix results (the gate)

* **merged: all 7 steps ok in all 5 cases** (per-case wall time:
  3type ~150s, synsig ~148s, 2type ~102s, noclin ~143s, tiny ~55s).
* **main/online: exactly the characterized patterns** — 2type main
  fails at step2 (hard-coded 3 types); noclin main fails step4/5
  (requires clinical); tiny main+online fail step4 (small-n /
  zero-event crashes documented in the report footer); everything
  else ok and memoized-reused.
* **Deterministic equality**: step2 rnk + step3 bpg artifacts are
  byte-equal pairwise in every comparable pair — 72/72 (3type,
  synsig, noclin), 24/24 (tiny), 48/48 online<->merged (2type; main
  absent after its step2 fail).  The merged CSV round-trip inputs
  reproduce main's rda-input pipeline and online's outputs exactly.
* **Step4/step5**: all differences tagged expected-diff with causes
  (dataInt scope; O1-O12 fixes + seeded LRA; synsig injection).
  online<->merged ViLoN int.2 stats rows are identical — both
  consume the frozen-lineage seed.

### Gate verification (step5 result block on REAL data)

* merged 3type + synsig: `results/significant_model_results.csv`
  with the real seeded rows (SNF.int.7 q=0.044, SNF.int.8 q=0.044,
  ViLoN.int.2 q=0.031; q.model 0.425/0.425/0.031) +
  `km_best_SNF.png`, `km_best_ViLoN.png`, `comparison.png` — the
  block EXECUTED on the real (non-TEST_NONSIGNIF) path, filter
  non-empty, no litbench rows (litbench=none).
* merged 2type: the block executes there too (LRAcluster.int.8
  q=0.039, SNF.int.6 q=0.038 + 2 KM figs + comparison.png).
* merged noclin: clean no-op (`results/nonesig.txt`, no table) —
  the explicit no-clinical path.

### Findings (new, this step)

* The ViLoN cluster CSV (all versions) stores the patient in the
  ROW-NAME column: `read.csv` promotes it to row names, leaving
  `V1, V2, cluster` — the collector must recover `sample` from the
  row names (and reset the row names, since the frame comparison
  checks row-name identity).  SNF/LRA cluster CSVs write a real
  `sample` column; main writes no cluster CSVs at all.
* `cmp_write_input_csv` round-trip probe: read.csv type-converts
  all-numeric clinical columns (vitalstatus etc.) to integer —
  harmless (consumed via `as.numeric()`; `gender` stays character).
* The old "(degenerate: zero events in fixture)" report tag was
  wrong for noclin/2type (both are 16-event thca_toy_24 fixtures;
  only tiny is zero-event) — the per-case causes now live in
  `cmp_expected_diffs`.

## Merge sequence (approved)

1. ~~`config.txt` contract + code root.~~ **done** — `vilon_common.R` +
   `config.txt` + `tests/test_vilon_common.R` (see section above).
2. ~~step1: CSV reader, `can` auto-derived, inroot/outroot.~~ **done** —
   see "Merge step 2 (done)" above.
3. ~~step2/step3: re-parameterized (types from config, name-based
   indexing, `1t_nt.` strip — O7).~~ **done** — see "Merge step 3
   (done)" above.
4. ~~step4: K/alpha/T from config (defaults 5/0.5/10), cluster range
   `min(kmax, n-1)`, K ≤ n-1, zero-event handling, LRA `lapply` fix (O8, O9,
   O10), `stats$met` (O5).~~ **done** — see "Merge step 4 (done)" above.
5. ~~step5: robust stats path (O1-O6), PNG default, config-driven filter,
   clinical optional.~~ **done** — see "Merge step 5 (done)" above
   (plus the O12 LRA seed fix in step4c).
6. ~~Drop TCGA/TCGA2STAT; literature benchmark opt-in.~~ **done** — see
   "Merge step 6 (done)" above.
7. ~~Wire the `merged` harness version; drive
   `--versions main,online,merged` green (tiny/noclin/2type are the
   merged-version acceptance tests).~~ **done** — see "Merge step 7
   (done)" above.
8. ~~Per-patient SBM explore range restored to 2..Inf (paper recipe).~~
   **done** — `1058202`.
9. ~~O13/O14 prod-parity fixes (SNF clinical filter `!is.na(time)` only +
   full-matrix network; step5 hard-coded 0.05 summary filter) + O15
   root-cause documentation (mislabelled meth intermediates, σ, patient
   order).~~ **done** — verified by the snffix2 rerun (SNF partitions and
   all.tab match production; see the O13/O14 verification notes above and
   O15 below).
10. ~~O15 probe completion (2/Inf + production bpgs, archival)~~ **done**
    (2026-12-06) — the last matrix cell is filled (2/Inf + production
    bpgs + production order → ARI 0.29–0.71; the 2/Inf fused A differs
    from the 2/9 A by max element |diff| 0.135; verdict unchanged:
    production behaved as 2/9); see the O15 probe matrix above.  The
    remainder of this item — the full `compare_thca.R` reproduction
    (REPRO_PAPER.md) and the LRA check — remains **in progress**.

## O16 (2026-12-07): step2 modern-limma cleanup + D1 config key

* **Dead `toptable` branch removed (step2, both DE functions).**  The
  `eB=FALSE` variant called `toptable(cf, ..., genelist=cf$genes)` — a
  helper that exists in no limma release (checked 3.50.1 prod and
  3.56.2 merged; the limma function is `topTable`, which has a
  `genelist` arg in 3.50.1 but none in 3.56.2).  No call site ever
  passed `eB=FALSE` (both callers use the default `eB=TRUE`), so the
  branch was unreachable — but it would have crashed on any stack had it
  been reached.  A no-eBayes fit also carries no `B` (posterior), which
  the rank files require, so the branch could never have produced usable
  output.  Removed; the `eB` parameter dropped with it.
* **Vacuous ID guard replaced by a real row-order check.**  The guard
  `if (!all(tf.temp$ID==rownames(cf))) stop(...)` is vacuous in every
  limma version: `topTable()` returns a data frame WITHOUT an `ID`
  column (verified on 3.50.1 and 3.56.2), so `tf.temp$ID` is NULL,
  `NULL == rownames` is logical(0), and `all(logical(0))` is TRUE — the
  check never fires.  It was written for the (dead) `toptable` helper,
  which did carry an ID column.  Alignment actually relies on row order
  (`sort.by='none'`), so the guard now checks
  `identical(rownames(tf.temp), rownames(cf))` — a real safety net that
  passes on both limma versions (verified).  No behavior change on the
  live path.
* **D1 resolved: per-patient SBM explore range is now configurable.**
  `ppexplore.min`/`ppexplore.max` (defaults 2/Inf = paper recipe; the
  Jan-2023 web production deployment behaved as 2/9 — set
  `ppexplore.max 9` to reproduce it).  step4 reads + validates the keys
  (min >= 2; max >= min or Inf).  CONFIG_DELTA.md D1 + table updated;
  shipped config.txt carries active lines.  The default keeps every
  existing run bit-identical.

## O18 (2026-12-07): sequential-backend environment leak in the step4
## patient loops

* **Bug (crash under the test pin; latent in any non-isolating backend).**
  Both `%dopar%` loops in step4_ViLoN.R accumulate into a variable
  initialized ONCE outside the loop body (`ppList <- list()` before the
  per-patient loop; `ppDf <- df` before the compare loop) and rely on
  each task evaluating the body in a FRESH copy of the caller
  environment — which is what `doMC` does (forked worker, env copy per
  task).  The O17 test pin swaps `registerDoMC(ncores)` for
  `registerDoSEQ()`; the SEQ backend shipped with foreach >= 1.5.x
  evaluates EVERY iteration in the caller's environment (the
  `foreachDoparLocal` option creates only ONE child env shared by all
  iterations — no help).  Under the pin, `ppList[[p1]] <- comm`
  therefore accumulates across tasks: task i returns the CUMULATIVE list
  of patients 1..i, `ppClust[[d]]` holds those cumulative lists, and the
  compare loop's `unlist(data[i][[1]])` yields vectors of length 40*i vs
  40*j.  `igraph::compare()` (C-level
  `R_igraph_compare_communities`) then aborts on the first pair:
  `community membership vectors have different lengths, Invalid value`
  (`community_misc.c:529`).  The compare loop carries the same latent
  flaw (`ppDf` would accumulate across tasks under a leaking backend and
  every patient pair would appear multiple times in the rbind result); it
  surfaced only as a crash through the first loop, because the length
  mismatch aborted the run first.
* **Why it was masked everywhere else.**  doMC (the original
  web/production backend) copies the environment per task; the compare
  harness's custom sequential backend creates a fresh child env per
  iteration; and no merged run had ever used the real `registerDoSEQ`
  before the O17 pin.  The 2-type 8-patient case (test-08) was the first
  to run step4 under the pinned backend.
* **Fix (no science change).**  Re-initialize the accumulators as the
  FIRST statement of each loop body (`ppList <- list()` / `ppDf <- df`,
  O18-marked in step4_ViLoN.R).  Under an isolating backend this is a
  no-op (the task copy starts with the same value); under a leaking
  backend it restores the intended per-task result: each per-patient task
  returns a single-entry list `list(<patient id> = community vector)` and
  each compare task returns exactly its own patient's pair rows.  The
  patient-patient network regains its intended structure — exactly
  n(n-1)/2 unique pairs per type (verified on the 8-patient fixture: 28
  pairs per type, no duplicates, `compare()` clean).
* **Verified.**  test-08 step4 now runs to completion under the pinned
  backend (integrated rda written); the full testthat suite is green
  (362 passed / 0 failed / 0 errors, 10 golden skips until
  capture_golden.R); the compare harness stays green (the in-body reset
  is a no-op under its per-iteration-isolating backend, so merged output
  is bit-identical to the pre-fix runs).

## O19 (2026-12-07): gate-completion sweep — first full runs of the
## remaining steps and of capture_golden.R

With O18 fixed, step4_ViLoN passed under the pinned sequential backend and
the suite went green — but the remaining steps (step4_SNF,
step4_LRAcluster, step5) had never actually run in this environment
(test-04..07 skip until goldens exist, and `capture_golden.R` had never
been executed).  Running them end-to-end for the first time surfaced
five latent defects:

* **step4_SNF + step4_LRAcluster crashed on web-form clinical input
  (merge-introduced incompatibility).**  Both build the survival table
  through a `grab()` helper
  (`if (col %in% colnames(clinical)) clinical[[col]] else rep(NA, ...)`).
  `matrix[["name"]]` raises "subscript out of bounds" in R, so with the
  web-server rda input — whose `clinicalData` is a 22-column character
  MATRIX (the form the Jan-2023 production run received; the toy fixture
  reproduces it) — `grab()` died on the first present column.  The frozen
  online scripts used only `clinical[,"col"]` access (matrix-safe); the
  merge took the standalone scripts' `grab()` blocks, which had only ever
  seen the standalone's CSV-derived data.frame.  Fix: coerce right after
  loading (`if (!is.data.frame(clinical)) clinical <- as.data.frame(clinical)`),
  so both input forms work; the data.frame path is bit-identical
  (coercion preserves values, colnames, rownames).  Verified on the
  fixture (matrix-form) input: both scripts pass the clinical block and
  build the survival table.
* **`patch_script()` could not find step4_LRAcluster.R.**  The LRA script
  lives in the `LRAcluster/` subdirectory; `patch_script()` only looked
  at the repo root.  The LRA runner had never been exercised (test-06
  skips on missing goldens; `capture_golden.R` was broken, below).  Fix:
  fall back to `LRAcluster/<name>` when the root path is absent.
* **`capture_golden.R` REPO scoping.**  `REPO <-` was assigned inside a
  `local({...})` block, invisible to the rest of the script ("object
  'REPO' not found" at first use).  Dropped the `local()` wrapper (same
  shape as `run_tests.R`).
* **`vilon_run_step5` invoked xvfb-run AFTER Rscript.**  The runner built
  `Rscript xvfb-run -a <script>`; Rscript took `xvfb-run` as the script
  file to execute and died with `cannot open file 'xvfb-run'`
  (status 2, empty stderr — only visible in `step5.out`).  xvfb-run is a
  process wrapper: it must PRECEDE Rscript.  Fix in
  `tests/lib/pipeline.R`: `xvfb-run -a Rscript <script>`.
* **step5 golden contract was stale (pre-merge).**  The capture and
  test-07 expected the frozen standalone's `THCA.all.tab`, but the merged
  step5 writes `results/significant_model_results.csv` (model clears the
  filter) or `results/nonesig.txt` (no-op marker; the toy fixture lands
  here).  Capture now copies whichever exists (and the 2-type case-B
  section was rewritten: the pre-merge "2-type fails" expectation is gone
  post-merge — test-08 is the behavioral gate; case B now runs fully
  end-to-end).  test-07 matches the same artifact pair.

## O20 (2026-12-07): SNF per-data-type affinityMatrix K-clamp (small cohorts)

The D2 revision (snf.K default 5 → 20, user decision) exposed a latent
crash in step4_SNF: only the final `SNF()` fusion call was clamped to
`n-1` (O10); the per-data-type `affinityMatrix(dist, K, alpha)` call used
the raw K.  SNFtool's `affinityMatrix` indexes `sortedColumns[, 1:K+1]`,
so K+1 > n (an 8-patient toy with K=20) dies with "subscript out of
bounds".  The frozen K=20 hard-code carries the same latent defect for
any cohort with n < 21; the merged default K=5 had masked it.  Fix:
clamp the per-type call to the same `min(K, nPatients - 1)` as the
fusion call.  No effect at paper/prod scale (n=496 >> 20); the compare
harness is untouched (explicit K=5 fixture config, n=496).

## O21 (2026-12-07): analysis/ — paper-style supplementary analyses
## (S10/S15/S14 routes) added to the repo (user request)

The route to the paper's Table S10 / Fig. S15 (THCA) / Fig. S14 (NB)
outputs lived only in the companion vilon_paper_repro project, with
disease-specific scripts and hard-coded production paths.  On request,
the routes were ported into the merged repo as a self-contained,
cancer-agnostic `analysis/` folder, connected to the standard run dir:

* `analysis/make_pw_weights.R` — generalized pw-weights producer (the
  two per-cancer scripts collapsed into one: groups come from any
  step4 stratification CSV via `--groups name=cluster-id`; data types /
  blocks from the meta rda; `--recipe raw|plogis` for the THCA/NB
  producer difference).  Generalized the 186 hard-code to the run's
  actual KEGG extract (40 on the toy) with the same .tsv/.ids label
  orders (step3's resolution rule: run-dir data/ first, code root
  fallback; line-based loader — read.table's default record-merging
  must NOT be used on the variable-length .tsv gene-set tables).
  The paper producer's igraph `evcent` (ARPACK, random start vector)
  jitters at the last ulp between runs, which would break the merged
  repo's byte-identical re-run standard: the centrality is now the
  Perron eigenvector of the symmetric KEGG×KEGG marginal via base R
  `eigen(symmetric = TRUE)` (LAPACK dsyevr, deterministic; same
  max-abs-1 normalization).  Verified against evcent 2026-12-08:
  values agree to <= 3.2e-15 (24 toy bpgs) / <= 1.1e-14 (all 343 × 2
  production THCA bpgs), rank orders identical in both sets, and the
  label-shuffle file layout matches the paper-era evcent output to
  <= 4.3e-15.  Reducibility subtleties (bpg-derived M often has
  isolated KEGG nodes / disconnected components): the naive sign guard
  `max(v) < 0` is broken there (the exact zeros give `max(v) == 0`
  when dsyevr returns the negated Perron vector) -- sign fixed on the
  largest |component| instead; the raw solver's ~1e-45 leakage into
  the exact zero components would split the downstream zero tie in
  `rank()` -- exact zeros outside the dominant component are restored;
  a degenerate top eigenvalue (tied component spectral radii) is a
  hard error.  igraph dependency dropped from all three analysis
  scripts.
* `analysis/rank_change.R` — generalized S15/S14 rank-change consumer
  (ref/comp group files, `--thr`/`--focus`/`--top` params, paper
  orientation, `--noplots` for headless, `--expect-hl` for verification
  runs; the disease-specific highlight assertions became reports).
* `analysis/pathway_rank_change.R` — the S10 drill-down route, ported
  unchanged in behavior (it was already run-dir generic); two fixes:
  `--pathway` was silently REQUIRED despite the documented optionality
  (get_opt's NULL default = required; now an NA sentinel), and
  `--clusters` now resolves against the run dir like its sibling.
* `analysis/README.md` — the full contract; top-level README points
  at it (runbook section + related docs).
* Gate: tests/testthat/test-09-analysis.R exercises all three scripts
  on case A (8 patients × 3 types, ViLoN k=2 groups 1 vs 2, plus the
  SNF-format cluster CSV, a figure-path run and a --noplots consumer
  run), asserting the structural invariants (186→nKegg rows, twin
  blocks, ascending avgRank, rank = row index, delta identities,
  determinism), the Perron invariants on the weight columns
  (non-negative, per-column max == 1 -- a false-green guard: the first
  suite run passed with all-zero garbage columns), and the
  degenerate-bpg hard error (synthetic two-block bpg → the
  eigenvalue-gap guard fires).

Verification of the paper targets themselves (stored 2022 files,
published figures) remains in vilon_paper_repro — it needs the
production bpg trees on /bi/ala; analysis/ is the new-data route.

## O22 (2026-12-08): clustfor — de-novo clustering with partial
## clinical data (user request: survival data exist only for some
## patients)

The user's new research cohort carries survival data for only a subset
of the patients.  With the merged code as committed, the three step4
methods behaved three different (all wrong-for-this-use) ways on such
data:

* step4_ViLoN: `pats <- samClinical` — the patient-patient network and
  the clustering were built on the pre-filtered clinical rows only;
  patients without a survival row were silently excluded from the
  clustering.
* step4_SNF: the network correctly covered all data patients (O13),
  but the per-k survival block did `clinTemplate[rownames(comm.SNF), ]`
  and hard-stopped ("SNF: N network patient(s) have no clinical row")
  whenever a network patient lacked a clinical row — unconditionally,
  even with coxfor=none.
* LRAcluster: `complete <- intersect(rownames(clinical), samAll)` —
  silently clinical-subset-only, like ViLoN.

Design (user-approved): a new config key `clustfor` with values
`clinical` (default) | `full`, read+validated in step1 and frozen into
the meta like every other key:

* `clinical` = the frozen behavior (ViLoN/LRAcluster network = the
  pre-filtered clinical subset; SNF network = all data patients,
  survival fits on the clinical rows).
* `full` = the de-novo network covers EVERY data patient (with bpgs in
  every type for ViLoN); the survival analysis — cox stats, the
  `<meth>.clusters.<k>.Rda` KM inputs, the stats tables — is restricted
  to the clustered patients with usable survival data (the method's
  pre-filter, plus ViLoN's frozen `time > 1` fit filter), with an
  explicit NOTE and counts.  The cluster CSVs carry group assignments
  for all clustered patients.  An empty fit set degrades to the
  no-clinical path (cluster CSVs only).

Why the default must stay `clinical` (verified, not assumed): the
frozen THCA repro log (vilon_paper_repro/THCA/logs/step4a.log) prints
"Patients with bpgs in all 3 data types: 496" — the paper recipe's
ViLoN network ran on 496, i.e. TCGA-FY-A3NN (time = 0) was pre-filtered
out of the clinical object and with it out of the network.  An
unconditional "cluster all 497" default would re-admit that patient and
shift every THCA ViLoN/LRA partition, breaking the machine-precision
paper repro.  The A-3type suite fixture (8/8 complete clinical rows,
all passing the pre-filter) is indistinguishable between the modes, so
the suite baseline is stable for both.

Implementation (the frozen code path is guarded, not rewritten):

* `vilon_common.R`: `clustfor = "clinical"` default.
* step1: `vilon_check_choice("clustfor", ..., c("clinical", "full"))`.
* step4_ViLoN: `pats <- samClinical` becomes mode-conditional (full:
  all data-matrix columns; the existing bpg-presence filter applies in
  both modes); a `fitPats` (fit-set) variable is computed once
  (clinical: pats — the frozen expression `clinical[nodeNames,]` is
  kept verbatim in the per-k block; full: the nodeNames-order
  intersection with the clinical rows, `comm` subset to the same
  rows); the per-k and stats-table blocks are gated on
  `hasClinical && length(fitPats) > 0`; a new else-if message for the
  empty-fit-set case (the frozen "no clinical data" message is
  untouched).
* step4_SNF: the hard stop is replaced by the same fit-set restriction
  (`fitPats <- intersect(samAll, rownames(clinTemplate))`; the
  nameless `comm.SNF$int` is indexed via `match`, since char-indexing a
  nameless vector returns NA); NOTE + counts; same gate/message
  changes.  On complete-clinical cohorts fitPats == the frozen fit set
  row-for-row, so the behavior is unchanged.
* LRAcluster: `complete` becomes mode-conditional (full: samAll);
  `clinTemplate` is built first and `complete` (clinical mode) is
  re-derived from it so the frozen expression is value- and
  order-identical; the per-k fit block branches explicitly (clinical:
  the frozen `clinTemplate[names(rclust$cluster), ]` verbatim; full:
  `clinTemplate[fitPats, ]` with `rclust$cluster[fitPats]`).
* Docs: config.txt, CONFIG_REFERENCE.md (key table + §3 bullet),
  README (input-contract section), the three step4 headers.

Verification: the default mode is the frozen code path (the new
expressions are active only under `clustfor == "full"` or in the
replaced SNF stop); test-10 adds (a) the config-contract checks
(default, step1 validation, meta freezing), (b) a full-mode run of case
A — with 8/8 clinical rows it must be output-identical to the
clinical-mode outputs (cluster CSVs, stdout, stats rda), (c) a
partial-clinical scratch case (2 of 8 rows dropped) exercising ViLoN /
SNF / LRA in both modes: full mode clusters all 8 (cluster CSV row
count), the survival fit set is 6 (NOTE counts, KM-rda row count),
SNF no longer stops, clinical mode still clusters the 6 (ViLoN/LRA) or
the full 8 (SNF, O13 network), (d) the boundary: a clinical set with
no usable row at all still hits the frozen align_clinical hard stop
(unchanged; the zero-row fit-set gates in the code are defensive and
unreachable while align_clinical rejects such inputs).

Harness fixes found while wiring the tests:

* helper-pipeline.R::vilon_ensure_case compared the manifest via
  `readLines(man, n = 1)` against the multi-element `want` vector —
  which never matched, so the case dir was re-seeded (wiped) on every
  call (steps were memoized separately, so the suite still passed, but
  any test-created scratch dir inside the case dir was destroyed by the
  next call).  Now all manifest lines are compared.
* The case-seed manifest now also hashes config.txt + vilon_common.R
  (the meta rda is synthesized at seed time from them; a config-contract
  change must force a re-seed or the cached meta lacks the new key).

Suite: 593 → 657 (all pass; the step4 golden byte-identity tests
confirm the default mode is unchanged).

## O23 (2026-12-09): step1 rejects a clinical CSV whose leading
## sample-ID column is not promotable to row names (silently-default
## rownames no longer accepted)

The epu25 pilot run (200 ESCC patients, HUMAnN relative abundances)
surfaced a step1 validation gap: a clinical CSV that carries a
`sample` column but has NO leading ID column (first header cell named
`sample`, not empty) passed step1 with default row names `"1".."50"`.
step1's old check only rejected a clinical file when the `sample`
column was *absent* (`"has neither a 'sample' column nor a leading ID
column"`); with a `sample` column present, a non-promotable leading
column fell through silently.  step4's `align_clinical` (step4_ViLoN.R:68
and the step4_SNF.R copy) matches clinical rows to data columns by
ROW NAMES — default row names match nothing, and the run died at
startup with the misleading "No clinical row matches any data column."
The 657-test suite never caught the gap: every test fixture (and the
frozen web-server output) uses the documented layout — an empty first
header cell with the sample IDs, plus the `sample` column.

The documented contract (step1 header) already required the leading
ID column; O23 makes step1 enforce it instead of trusting the file:

* step1: read the clinical CSV into `raw`, promote via
  `vilon_promote_rownames`, and require that promotion actually
  happened: `ncol(d) == ncol(raw)` → hard stop
  "no usable leading sample-ID column ... A 'sample' column alone is
  not sufficient -- step4 aligns clinical rows to data columns by row
  names."  The condition is promotion-invariance, so it can never
  false-positive: `vilon_promote_rownames` (vilon_common.R:152)
  promotes exactly when the first column is named `""`/`X`, character,
  NA-free and duplicate-free — those inputs promote and pass.  The
  old synthesized-`sample`-column branch is kept for the conforming
  no-`sample`-column case.
* tests/test_step1_readData.R: new `inE6` failure-mode block — a
  clinical CSV written with `write.csv(..., row.names = FALSE)`
  (first column literally named `sample`, the exact layout that broke
  the epu25 run) must make step1 stop with the new message.  (With the
  default `row.names = TRUE`, the leading column reads back as a
  legitimate character ID column and step1 must accept it — the test
  deliberately avoids that shape.)

Verification: the standalone step1 test file is ALL PASS (32 checks,
incl. the new one); re-running step1 on the corrected epu25 pilot
input reproduces BOTH rdas byte-identically (md5 of
humannrelab.T.comPatients.escc.rda and meta.T.comPatients.escc.rda
unchanged) — i.e. the new validation is accept-invariant for
conforming files.  The full testthat suite re-run is tracked in the
run log.  No step2/step3 artifacts were affected (the data matrix was
proved cell-identical before and after the step1 re-run).

## O24 (2026-12-09): step4 robustness package behind a new `ppmon`
## config key (default 0): dead-worker tolerance, per-patient progress,
## checkpoints + resume, read-only interim analysis

The 40-patient step4 preview of the epu25 ESCC cohort (389 patients,
clustfor=full, ppexplore, 80 cores planned for the overnight launch)
showed the failure mode a multi-hour run must survive: 2 of 40
per-patient slots came back as `try-error` records ("fatal error in
wrapper code"), and the frozen step4 turns a malformed slot into a hard
crash at the network stage — one bad worker would kill the whole run
and lose the rest of the compute.  O24 is the robustness package for
the 389 launch, built so that later clinical-data growth stays cheap.

Everything is gated by a new config key `ppmon` (0/1, default 0,
validated by step1 and frozen into the meta like every other knob): at
the default 0, step4 prints, writes, and computes exactly what the
frozen code did — paper-recipe byte-cleanliness enforced by the test-04
golden stdout, which passes byte-for-byte.  With `ppmon 1`:

* F1 — dead-worker tolerance (UNCONDITIONAL, both ppmon settings): after
  the per-patient loop, `vilon_pp_slots_filter` (vilon_common.R) keeps
  only slots holding a well-formed record (right component classes,
  `is.finite`-checked numerics, comm length, ksel inside the explored
  range).  If any slot is bad: the RAW pre-filter slot vectors are
  dumped to `results/step4_ppClust_<type>.raw.rds`, a NOTE names the
  dropped patients, and the network stage proceeds on the good slots
  (`pats <- setdiff(pats, badIds)`; in full mode `fitPats` is
  re-intersected with the surviving clinical rows).  The happy path
  (all slots good) prints and writes nothing.
* F2 — scheduling: the per-patient foreach gets
  `.options.multicore = list(preschedule = FALSE)`.  foreach 1.5.2's
  doMC honors it (mclapply's default `preschedule = TRUE` is what lets
  one long patient hold a core through the tail of the run); doSEQ
  ignores it, so the pinned sequential run is untouched.  Correctness
  never depends on it: BM_gaussian consumes no R RNG stream (measured)
  and the only `set.seed` sits after the per-patient stage, so
  per-patient values are scheduling-order independent — test-11(c)
  proves a doMC(2) dynamic run value-identical to the pinned run.
* F3 — progress (ppmon only): `STEP4 pp <patient>: start <ts>` and
  `STEP4 pp <patient>: done ksel=K nKexplored=N ICLbest=X elapsed=Ts <ts>`
  per patient, plus the F5 resume summary line per type.
* F4 — checkpoints (ppmon only): each finished patient is saved to
  `results/ppClust_<type>/<stem>.pp.rds` =
  `list(p1, comm, ksel, nKexplored, ICLbest, bpgmd5,
  ppexplore = c(minC, maxC))` BEFORE its done line, so a crash in
  between still leaves a valid checkpoint for resume.
* F5 — resume: re-running step4 on the same bpgs reloads valid
  checkpoints — full re-validation per patient (record shape, bpgmd5
  against the CURRENT bpg bytes, ppexplore range, slot validity) — and
  computes only what is missing/stale/corrupt ("STEP4 pp resume
  (<type>): k of N slots from checkpoints").  This is what makes later
  clinical-data growth cheap: the per-patient stage is
  clinical-independent, so adding survival rows to the same molecular
  cohort is a minutes-long re-run, not an overnight one.
* F6 — interim analysis: `VILON_STEP4_INTERIM=1` (requires ppmon 1)
  makes step4 READ-ONLY over the patients with a completed checkpoint
  in EVERY data type: no patient is computed (missing or corrupt
  checkpoint is a hard stop, never a partial compute), all outputs go
  to `results/interim/` (cluster CSVs, KM rda, stats rda), the stats
  carry a `runStatus = "INTERIM: provisional on k of N"` column, a
  banner labels the run PROVISIONAL, and ncores is capped at 8 so the
  pass can sit next to the main run.

Evidence behind the design choices:
* the two failed preview slots were genuine wrapper-code crashes,
  captured verbatim in tests/fixtures/pp40_ppClust.rds — the real
  40-slot preview vector converted to production shape (38 well-formed
  slots, comm length 1319, + 2 try-error records at positions 27 and
  30).  (An earlier "the preview rds is corrupt" verdict was a
  `load()`-on-a-`saveRDS`-file mistake; the file reads fine with
  `readRDS`.)
* preschedule facts measured from this R build's sources: mclapply
  defaults to `preschedule = TRUE`, and doMC reads `preschedule` from
  `.options.multicore`.

Bugs found and fixed while testing O24:
* `vilon_pp_slot_bad` called `finite()` (typo for `is.finite`); it sat
  in the UNCONDITIONAL F1 block, so it would have crashed EVERY step4
  run, ppmon 0 or 1 — caught by test-11 before commit.
* an early draft redirected the KM rda (`vilon.clusters.<k>.Rda`) and
  the stats rda (`<can>_<types>-int.ViLoN.Rda`) from the run ROOT to
  `results/` in normal mode — only the cluster CSV belongs under
  `results/` in the frozen layout.  `rdaRoot` now keeps both at the
  root in normal mode and moves them under `results/interim/` only in
  interim mode.
* the interim done-message split the frozen `".Rda)"` cat argument into
  three, and cat's separator added a space around the empty interim
  string (`"... .Rda  )"` vs the golden `"... .Rda)"`) — caught by the
  test-04 golden; the normal-mode cat is now argument-for-argument the
  frozen one.
* the interim checkpoint restriction subset a shrinking vector with a
  full-length per-type logical (recycling; dropped the wrong patients:
  banner said "7 of 8" while the analysis ran on 5).  Replaced by
  AND-ing per-type existence logicals over the FULL patient vector.

Verification: tests/testthat/test-11-step4-robust.R — 83 checks, 5
blocks (ppmon contract incl. step1 validation; F1 validator incl. the
real pp40 fixture; F2 doMC(2)-vs-pinned value identity; F4/F5
checkpoint + resume + happy path on the 8-patient scratch case; F6
interim read-only pass) — ALL PASS.  Full suite: 740 passed / 0 failed
/ 0 errors / 0 skipped (657 before O24).  The frozen THCA golden
bit-identity (test-04 stdout byte-for-byte plus all step4 artifacts)
still passes: the paper recipe is unchanged at `ppmon 0`.

Note: testthat 3.3.2's `filter=` matches `context_name()`, which strips
the `test-` prefix and `.R` suffix — run this file with
`filter = "step4-robust"`, not `"test-11"` ("No test files found").

## O25 (2026-12-10): step4 tolerates degenerate per-patient bpgs —
## the epu25p389 task-146 incident (blockmodels get1index crash)

The 389-patient epu25p389 overnight run (clustfor=full, cap 31, ppmon 1,
80 cores, launched 2026-12-09 21:35) FAILED its per-patient stage at
05:20:09 — after all 388 of the other 389 patients had finished — with
every post-loop output unwritten:

```
Error in { :
  task 146 failed - "attempt to select less than one element in get1index"
Calls: %dopar% -> <Anonymous>
Execution halted
```

Root cause (fully confirmed, reproduced single-threaded on the patient's
own bpg): patient 146 (TXHQ11A0163) is an extreme low-magnitude DE
sample (nonzero bpg values 6.1e-07..5.1e-03 vs 1.0e-05..8.6e-02 in a
control; identical sparsity: 206 components, sizes 1091/6/6/4/3). The
frozen transform `dat1 <- plogis(dat1)` — plogis is the logistic CDF
(expit), NOT the logit (qlogis); the old "logit transform" comment in
step4 was wrong — maps tiny positive edges to 0.5 + x/4 and absent
edges (0) to exactly 0.5. For patient 146, ALL 1.74M off-diagonal
weights therefore fall within ~1.8e-5 of 0.5, leaving BM_gaussian a
1319x1319 adjacency constant to 5 digits. blockmodels 1.1.5 throws the
internal index error above in <1 s at EVERY k (probes k=2,4,8,16,31 and
the full 2:31 explore all fail instantly, all-NA ICL never even
returned). Two distinct paths reach the same `get1index` message: (a)
the internal throw inside BM_gaussian (what happened), and (b) a
non-error degenerate return with an all-NA ICL — `which.max` of
all-NA is `integer(0)`, and `x[[0]]` is exactly that message.

Why the run aborted instead of dropping the patient: the error is an
in-TASK-BODY R error. doMC re-raises task errors only at foreach
collection end, so the whole `foreach` aborted at the 388th done and
F1 (the O24 dead-worker filter) never got to run — F1 handles SLOT
shapes (try-error / NULL) after collection, not in-task R failures.
This also explains the 7-hour "silent" window: the worker died within
seconds of its 21:59:19 start; the error sat in the foreach queue until
the last other patient finished at 05:20:09.

Fix (the designed tolerance path, no algorithmic fallback):
* `vilon_pp_bm_selopt(res1)` (vilon_common.R): returns the ICL-best
  selection index, or 0 when the result is unusable (NULL result, NULL
  or all-NA ICL, memberships NULL/shorter than the selection, or a NULL
  `Z` at the selected k).
* the per-patient task body wraps `BM_gaussian` + `estimate()` in
  `tryCatch`, calls the selector, and on 0 prints
  `STEP4 pp <pat>: BAD-SLOT (<reason>)` (the blockmodels message, or
  the degenerate-ICL shape) and leaves the slot EMPTY — no `ppList`
  entry, no checkpoint.  The slot reassembly then yields a NULL slot
  (the dead-worker shape), so the existing F1 filter drops the patient
  with a NOTE and a raw dump (`results/step4_ppClust_<type>.raw.rds`)
  exactly like a dead worker.  The F1 NOTE wording now covers both
  bad-slot sources.
* the cohort-level `BM_gaussian` on the patient-patient network (fixed
  `selOpt = cn`, no `which.max` hazard) is untouched: if the COHORT
  network were degenerate, failing loudly is the right behavior.
* happy path: identical calls in identical order, no extra RNG,
  byte-identical checkpoints (the F5 invariants are unchanged).

Consequences for epu25p389: the ViLoN network is 388 patients (patient
146 dropped with NOTE + raw dump); patient 146 has no clinical row, so
the survival analysis (fit set 305 of 389, 156 events) is unaffected.
Recompute after resume costs seconds, not hours — the failure is
deterministic (frozen seed/BLAS/bpg bytes) and fails fast.  The resume
completed via chain_resume.sh (step4 F5: 388 checkpoints instant).

Evidence: /tmp/opencode/epu25p389/step4.log (388 done lines + the
verbatim error block); bpg md5 a7cc244b7945451f721663e8cf4277ef
(vs control 0ee88b2f...); repro146.R/repro146.log (single-threaded
probes on the patient's own bpg); the integration test below
reproduces the exact error on the toy.

Verification: tests/testthat/test-11-step4-robust.R gains (f) O25 —
unit checks of `vilon_pp_bm_selopt` over healthy/degenerate result
shapes, and an integration run where one patient's bpgs (all 3 types)
are scaled x1e-4, which deterministically triggers the exact get1index
error in the pinned sequential backend: the run COMPLETES (no abort),
21 of 24 slots done + 3 BAD-SLOT lines quoting the error, an F1 NOTE
per type naming the patient, raw dumps, a 7-patient network (k clamped
2:6), and an identical resume (7 good slots from checkpoints, the
degenerate patient failing the same way).  Full suite: 772 passed /
0 failed / 0 errors / 0 warnings / 0 skipped (740 before O25).

## O26 (2026-12-10): single-data-type cohorts — SNF's undefined one-view
## fusion (SNFtool::SNF divides by LW-1) and LRA's NA type dispatch

The chain resume after O25 (step4 ViLoN completed in 32 s: 388 slots
resumed from checkpoints, patient TXHQ11A0163 recomputed in 1 s and
dropped via the O25 BAD-SLOT/F1 path, 388-patient network, 8 model
rows) then FAILED the SNF stage 17 s in:

```
Error in eigen(NL) : infinite or missing values in 'x'
Calls: spectralClustering -> eigen
Execution halted
```

Root cause (reproduced, patient-independent): SNFtool::SNF is UNDEFINED
for a single data view.  Its fusion loop, for each view j, sums the
OTHER views' matrices (`for (k in 1:LW) if (k != j) sumWJ <- sumWJ +
Wall[[k]]`) and divides by (LW - 1).  With LW = 1 the sum is the zero
matrix and the divisor is 0, so the "fused" matrix is 0/0 = NaN in
every off-diagonal entry; `nextW <- newW %*% NaN-matrix %*% t(newW)`
is then all NaN, and the package's per-view normalization rescales the
NaN rows but sets only the diagonal to 0.5.  Measured on epu25p389:
the fused 389x389 matrix had exactly 150932 = 389x388 NaNs and a 0.5
diagonal; spectralClustering's row sums are NaN (its `d[d == 0] <-
.eps` guard only catches zero, not NaN) and eigen() aborts.  The
degenerate patient is NOT involved: its pre-fusion affinity row is
finite (row sum 1.35e-05, tiny because its raw HUMAnN profile is
~100x lower magnitude — the same sample as O25 — but finite), there
are no NaNs/Infs/zero degrees in the affinity, and every patient looks
identical in the fused NaN matrix.  epu25p389 (humannrelab only) is
the first single-type cohort to reach the SNF stage; every frozen
cohort (THCA 3-type, case B 2-type) has LW >= 2, where (LW-1) >= 1.

Fixes (the multi-view path is bit-identical: both changes are taken
only on single-type runs, which never ran before):
* O26a — step4_SNF.R: for a single data type the SNF network is the
  package's own per-view pipeline applied to the one view -- the exact
  steps SNF() performs on each view before the fusion iteration: row
  normalization (off-diagonal row sums scaled to 1/2, zero rows
  guarded to 1, diagonal 0.5), symmetrization, the K-NN dominateset
  (keep the K largest entries per row, rows re-normalized to sum 1),
  then the symmetrization the package applies to its final output.
  Only the view-mixing fusion is skipped (it is undefined for one
  view; t = 0 is no escape -- the loop is `for (i in 1:t)` and
  1:0 == c(1, 0) in R).  An explicit NOTE is printed (the run's log
  records that fusion was skipped and why).
* O26b — step4_LRAcluster.R: the frozen types map
  c(rnaseq="poisson", meth="gaussian", cnvsnp="gaussian") indexed by
  dataTypes returns NA for any other type name (humannrelab), and
  LRAcluster()'s dispatch stops with "unknown type NA".  The script's
  OWN preprocess already fixes the view contract ("rnaseq goes through
  TMM/voom (poisson view), every other type is z-score scaled
  (gaussian view)"); the types now derive from that same rule
  (`ifelse(dataTypes == "rnaseq", "poisson", "gaussian")` — identical
  for the frozen trio) and an out-of-trio name gets a NOTE.

Evidence: /tmp/opencode/epu25p389/step4snf.log (the verbatim eigen
abort), snfprobe.R / snfprobe.log / snfprobe146.rds (the fused-NaN map
and the clean pre-fusion affinity), snfo26probe2.R / its log (post-fix:
the exact single-view branch on all 389 patients -- finite symmetric
W, 20-142 nonzeros per row, spectral k=2..9 in 0.8 s; no zero-sd
patient column for the LRA scale()), chain.log (step4snf FAILED
rc=1 06:42:47).

Verification: tests/testthat/test-11-step4-robust.R gains (g) O26 — a
single-type scratch in the epu25p389 shape (the fixture's rnaseqT
renamed to humannrelabT in the combined rda; the single-type meta
built by hand, since vilon_make_meta validates the token against the
3-type fixture): SNF completes (before O26 it aborted in eigen) with
the single-view NOTE, the k=2..7 cluster CSVs (8 patients), the KM
rdas and the stats table; LRA completes (before O26: "unknown type
NA") with the gaussian-view NOTE, the cluster CSVs and the stats
table.  Multi-view bit-identity is enforced by the goldens (case A
3-type and case B 2-type both run SNF + LRA).

## O26c (2026-12-10): a time=0 death is infeasible for the Firth fit
## (SNF's frozen fit set, O13) — excluded with a NOTE

The O26-fixed chain ran step4snf to "done" in 16 s, but with ZERO
model rows: every one of the 8 k models failed identically,

```
Error in coxphf(Surv(time, status) ~ intF, data = dat) :
  NA/NaN/Inf in foreign function call (arg 3)
```

Root cause (reproduced on the real data, k=5 labels, coxprobe.R):
SNF's frozen fit set (O13: `!is.na(time)` only) is 308 patients =
ViLoN's 305 plus 3 time=0 patients, of which 2 are DEAD
(TXRY10A0558, TXRY13A1031: daystodeath = 0) and 1 is censored
(TXRY11A0629).  An event at the minimum time makes coxphf's
penalized-likelihood (Firth) update diverge: the fit on the 308 set
fails in 0.0 s, the same fit on 308 minus the 2 t=0 deaths (n=306,
keeping the t=0 censored patient) works (LR p=0.2157), and ViLoN's
305 set works (156 events).  So the frozen 308 set is numerically
infeasible, not merely shrunken -- no model can be fit on it at all.
No frozen cohort ever realized this case: THCA has no events and the
other frozen cohorts never had a t=0 death in the SNF fit set, so the
pre-merge `!time<=0` filter O13 removed (which O13 restored to keep
the time=0 CENSORED patient TCGA-FY-A3NN) was harmless there.  LRA is
unaffected: its frozen filter already contains `!time <= 0` (fit set
305, 8 model rows, fine).

Fix (step4_SNF.R, general to all cohorts): the SNF fit set now
excludes only the infeasible observations -- `time == 0 & censor == 1`
-- with an explicit NOTE naming them; O13's time=0 CENSORED patients
stay (that was the whole point of O13), and the network (389), the
cluster CSVs and the clustering math are untouched.  Result: SNF fit
set 306 / 156 events, 5 model rows (k=2..6); k=7..9 are dropped by
the stage's own frozen policy (Firth profile-likelihood CI/p-value
convergence warning -> error -> `try()` discard), a model-quality
guard unrelated to O26c.  Best SNF row: k=2, p=0.0557, q=0.2785,
non-significant.  The alternative (excluding ALL time=0, matching
ViLoN/LRA at 305) was rejected as a larger deviation from O13 than
the failure requires.

Evidence: /tmp/opencode/epu25p389/step4snf.log (first O26 run: 8x the
verbatim coxphf abort + "0 model row(s)"; re-run after O26c: the
t=0-death NOTE naming TXRY10A0558 + TXRY13A1031, 5 model rows k=2..6,
k=7..9 the verbatim profile-likelihood non-convergence warning),
coxprobe.R / coxprobe.log (the 308-vs-306-vs-305 fits + the raw t=0
rows + the vitalstatus table), chain.log (step4snf ok 07:49:36 with
0 rows; RERUN step4snf ok 08:14:17 with 5 rows).

Verification: tests/testthat/test-11-step4-robust.R gains (h) O26c --
the single-type toy with 3 time>0 deaths + 1 death AT time 0: the
stage completes with the t=0-death NOTE naming the patient, the stats
table has >= 1 row (pre-O26c: 0), and the t=0 death is in the cluster
CSV but out of the fit-set rda (7 of 8 patients).

## O27 (2026-12-10): N_eff mixed two populations (fit-set stratum size
## over the full-network size) — step4 gains three stats columns,
## step5 splits the summary table by population (original 12 column
## names kept, facet named in column 1; the _full mirror and the
## full-network figure only when fit set != network; paper's rounded
## HR kept)

The paper's N_eff (gkac988 Eq. 1, PMC9841426) is
round((HR-1)*Ng, 2)/N*1000 with Ng and N from the SAME population.
The pre-O27 step5 computed (HR-1)*grSize over fullSize: the stratum
size from the SURVIVAL fit set, the denominator from the FULL de-novo
network.  Invisible in every frozen cohort (there fit set == network),
but with clustfor=full and partial clinical data the epu25p389 run hit
it directly: 389-network, 305-fit set, so the ViLoN k=5 scores were
(1.71-1)*54/388 = 98 (intF1) and (1.79-1)*39/388 = 79 (intF3) instead
of population-consistent values.

Fix, in four parts (user-approved: BOTH population-consistent
variants with the survival-cohort one primary, plus facet labels;
the comparison figure in TWO versions when the populations differ;
the summary table SPLIT by population the same way -- O27c, after
the first reorganization put both variants in one 17-column table;
the paper's rounding kept):

1. step4_ViLoN.R / step4_SNF.R / LRAcluster/step4_LRAcluster.R:
   three new stats-table columns — fitSize (total survival-fit-set
   size), refSizeFull (reference stratum in the FULL network),
   grSizeFull (per-facet stratum sizes in the full network).
   Clustering and the network are untouched; only the stats record
   grows.  (An initial revision also stored the unrounded facet
   log2HRs as log2HRsExact so step5 could compute from them; that
   column was REMOVED again when the paper's rounding was kept --
   see part 2 -- because it then had no consumer.)

2. step5_genFigs.R: two N_eff scores per significant facet:
   prod = round((hrE-1)*grSize, 2)/fitSize*1000 — N_eff on the
   SURVIVAL cohort, the primary score (table order + symbol size);
   prodFull = round((hrE-1)*grSizeFull, 2)/fullSize*1000 — N_eff on
   the FULL de-novo network (denominator is the clustered population
   fullSize, not refSizeFull+grSizeFull).  Both are floored.  The
   hazard ratio stays on the PAPER's rounded HR: hrE = absHR =
   round(2^|log2HR|, 2) from the stats table's 2-dp log2HRs --
   exactly the value Eq. 1 was fed when the paper's tables were
   generated (the frozen pipeline is the reproduction), so the
   frozen numbers are reproduced bit-exactly on pre-O27 AND O27
   stats tables.  Computing from the unrounded coefficients instead
   is NOT reproduction-preserving: for epu25p389 intF3 (exact
   log2HR -0.842703) the full-network N_eff would move 95 -> 96
   (0.79*47/388*1000 = 95.70 vs 0.79345*47/388*1000 = 96.11).  New
   `facet` column: rows were previously identifiable only by
   matching grSize against the stratum table.  O27c (below): the
   summary table is SPLIT by population -- it is no longer one
   17-column frame but significant_model_results.csv (the survival
   cohort) plus, only when the fit set is a proper subset of the
   network, significant_model_results_full.csv (the full network);
   each keeps the ORIGINAL 12 column names with the facet/stratum
   name prepended as column 1.  Litbench reference rows belong to
   the PRIMARY table only (their strata are relative to their own
   cohorts) and carry NA for the facet (plotted with pch 0).  The
   trade-off figure is
   population-specific (x = affected fraction of that population,
   symbol size = that population's N_eff, colored best-model mark =
   its argmax): the SURVIVAL-cohort version (comparison.png, the
   frozen file -- bit-identical where fit set == network) is always
   drawn, and when any significant facet row has fit set a proper
   subset of the network (partial clinical data) the FULL-network
   version (comparison_full.png) is drawn as well; when the
   populations coincide the second figure would be a duplicate and
   is not written.

3. Backward compatibility (frozen cohorts / pre-O27 stats tables):
   fitSize <- fullSize, grSizeFull <- grSize, refSizeFull <- NA.
   Result: prod is BIT-IDENTICAL to the pre-O27 value and
   prodFull == prod exactly (fit set == network), so no frozen
   result changes -- and the frozen single comparison.png is
   unchanged (one population, one figure).

Edge cases (audited, all safe): (i) NO clinical data — step4 still
clusters the full network but step5 finds no fit set and is a no-op
(no significant rows, no table); (ii) clinical data for ALL
patients — fit set == network, both variants coincide; (iii)
PARTIAL clinical data (the fix's target) — fit set is a proper
subset, both variants reported.  In every mode the fullSize
denominator is the clustered population, clustering always covers
the full network and labels come from the fit table, so all
lookups are NA-free; the step5 zero-row edges (nSig=0, no model
clears the filter) predate O27 and are unreachable for a fitted
run.

epu25p389 effect (ViLoN k=5, HRs unchanged): intF1 prod 98 -> 125
(survival cohort), 131 on the full network; intF3 prod 79 -> 101,
95 on the full network (96 would be the exact-HR value -- the
part-2 counterexample in production; pre-O27 table: 12 cols, prod
only, from the fit set over 388).  Regenerated results verified
(O27c step5-only re-run; step4 artifacts untouched): primary
significant_model_results.csv
`intF1,ViLoN,int,5,0.041,0.041,1642,54,177,305,1.71,0.77,125` /
`intF3,ViLoN,int,5,0.041,0.041,1642,39,177,305,1.79,-0.84,101`
(ordered by -prod); significant_model_results_full.csv
`intF1,...,72,229,388,1.71,0.77,131` / `intF3,...,47,229,388,1.79,-0.84,95`
(fit 305 a proper subset of the 388 network -> both tables
written); km_best_ViLoN.png BIT-IDENTICAL to the pre-O27 file (md5
9dbad45f...); comparison.png + comparison_full.png BIT-IDENTICAL to
the O27b figures (md5 116289b1... / 0cde44e5...) -- the table
split changed no figure; cluster CSVs unchanged.

Verification: new tests/testthat/test-12-neff.R, 52 assertions
(15+5+32) —
(a) the THREE step4 columns' schema/content on the stats tables of
all three methods, including the 0-row (all-censored) schema (15);
(b) partial clinical x clustfor=full end-to-end: the fit set is
the KM rda (6 of 8), the network stays 8, the fit-set NOTE prints
(5); (c) step5 tables on a synthetic 8-network/6-fit-set world
(32): the pre-O27 fallback writes ONE table reproducing the frozen
columns 2-13 exactly (fullSize falls back to 8, prod =
floor(round((1.71-1)*5,2)/8*1000) = 443, no _full file, no
full-network figure); the O27 world writes the PRIMARY table on
the survival cohort (fullSize = 6, prod 591) and the _full mirror
on the network (fullSize = 8, grSize 7, prod 621) with the SAME
13-column schema, both from the 2-dp absHR (round(2^|0.77|,2) =
1.71), the N_eff geometry holds per population, and the
full-network table + figure contract (written only when the
populations differ).  Three test-side defects fixed during
development (test bugs, not pipeline bugs): as.data.frame() on a
named atomic vector yields a 1-column frame (use as.list),
stratum sizes had to fit the geometry (ref 1/sig 5 of fit set 6;
1/7 of network 8), and fullSize is INTEGER in real step4 output
(all other stats columns character).  Golden re-captured
2026-12-10 16:29 (the three step4 rdas lost the 4th,
since-removed column).  Full suite: 873 passed / 0 failed /
0 errors / 0 warnings / 0 skipped (pre-O27 baseline 821 + the 52
new).

Legacy harness (tests/test_step5_genFigs.R) REBASED, VERSION v3:
the harness's last green run (2026-12-05 02:06) predates commit
1058202 ("per-patient SBM explore range is 2..Inf, not kmin..kmax",
Dec 5 22:52), which changed the fixture's per-patient community
partitions and therefore every integrated cluster -- the REAL
fixture stats no longer clear step5's q.model < 0.05 filter, and
no toy fixture in the repo yields a significant model (testthat's
8-patient toy lands on the no-op path too).  The failure was NOT
environment drift: coxphf 1.13.4 and blockmodels 1.1.5 in the
shared arch library are unchanged since 2023-09-22, and the
testthat A-3type golden world is bit-reproducible through the same
BM_gaussian(ncores) path.  The rebase mirrors the
frozen-compare harness's established synsig idiom
(cmp_inject_synsig_stats): right before step5, the three stats
rdas are overwritten with ONE synthetic significant row per method
(real schema, strata summing to n = 24, cns that exist in the REAL
cluster rdas, O27 columns carrying the complete-clinical identity
fit set == network), so the result block EXECUTES on real step4
clusters -- A: 7 facet rows (2+2+3), km_best for all three
methods (the LRA curve proves the O6 prefix map), comparison.png
and NO full-network artifacts (no comparison_full.png, no
significant_model_results_full.csv -- fit set == network); D:
filter-empty
rebuilt to the O14 semantics (the filter is the frozen q.model <
0.05; pmodel only governs step4) by bumping every model q above
the threshold; E: kmfor = all over all three methods x 8 cns =
24 curves; G: the LRA row narrowed to ONE facet (re-proves O6);
H: + the 3 q < 0.05 literature rows (10 total).  Fixed values: a
code-path test, not a data claim.  O27c re-run: the harness checks
the split contract now (A: -prod order, the pinned ViLoN intF3 row
grSize 4 / refSize 18 / absHR 1.80 -> prod 133, no _full table;
H: lit facet NA, no _full table; every world's check_table on the
13-column schema) -- ALL PASS 102/0 (2026-12-10 19:20, the run
against the final step5), and the
O27c step5-only production re-run wrote the two tables above with
both comparison figures and all KM curves BIT-IDENTICAL to O27b
(the split touched no figure code).

Lit-in-figures semantics (verified against frozen main, co-author
question "should the literature models be shown in both?"): the
litbench rows are rbind'd into BOTH figure versions' data but are
drawn with pch 0 = invisible in both (frozen semantics; the legend
gains a "reference" entry only when litbench is on).  The
survival-cohort figure's best-mark loop has NO NA guard (frozen
code), so the max-prod lit row carries the black best-model mark
there (H world: tcga14_macis, absHR 50.89 at 6.1% of its own
cohort); the full-network figure guards on !is.na(selProd), so lit
rows never earn a mark there -- they have no N_eff on the de-novo
network.

## O28 (2026-12-10): analysis/ hard-coded a 3-type name and TCGA
## barcodes -- first production use (epu25p389, 1 type, GDC ids)
## created the S15/S14/S10 outputs

The analysis/ scripts (O21) had only ever run on the 3-type TCGA toy
(test-09).  First production use -- epu25p389 (1 data type
humannrelab, GDC-style patient ids TXDZ10D0484, 389 matrix / 388
network) -- exposed two latent bugs, both in make_pw_weights.R AND
pathway_rank_change.R (rank_change.R only reads weight files):

1. The combined-expression-rda discovery
   (^[^.]+[.][^.]+[.][^.]+[.]T[.]comPatients...) hard-coded a
   3-COMPONENT type name: every 1- or 2-type run died with
   "length(combFiles) >= 1 is not TRUE" (the 3-type toy masked it).
   Fix: 1..N components (^[^.]+([.][^.]+)*[.]T[.]comPatients...)
   plus an explicit meta-rda exclusion -- the relaxed pattern would
   otherwise match meta.T.comPatients.<can>.rda as a 1-"type" name.
   Unit-checked against 1/2/3/4-type names, the meta rda, and stats
   rda names.
2. Cluster-CSV id detection required TCGA-SHAPED barcodes
   (^TCGA[.-][A-Z0-9]{2}[.-][A-Z0-9]{4}$): GDC-style ids fell through
   to the positional fallback and died with "388 rows != 389
   patients" -- the 389th matrix patient is exactly the
   clinical-excluded one the id branch handles with its NOTE.  Fix:
   detection by membership in the run's patient set (dot-normalized),
   invariant to barcode shape and to the row-names-vs-first-column
   layout (both occur in the wild: write.table row.names depends on
   the upstream rownames).

Verification: full suite 873 green after the edits (test-09's 3-type
path unchanged, 2026-12-10 21:38).  epu25p389 production outputs
(first time the analysis suite ran on this run; single-threaded,
~30 min for the 389-patient weight loop, nKegg = 1319), in
epu25p389/analysis/, groups = the two significant facets vs the
reference stratum of ViLoN k=5 (mirroring results/pathway/):

* make_pw_weights: 389 patients (1 excluded with the NOTE);
  grRef (intF2) = 229, grF1 (intF1) = 72, grF3 (intF3) = 47 -- the
  full-network k=5 sizes; escc.gr{Ref,F1,F3}.pw-weights.recomputed.tsv.
* rank_change (focus=comp, default thr 2, top 25): intF1_vs_ref and
  intF3_vs_ref tables + S15-style figures (1650x1500 PNG); union
  rows 35, drilled down 33/34; the highlighted pathway in BOTH pairs
  is K00297 (ref rk 8 -> facet rk 1) -- the most central pathway in
  both survival facets.
* pathway_rank_change: full 1319-pathway rank-change CSVs + top-25
  union + report for both pairs (the top-25s are nearly identical
  across groups -- the microbiome core); greatest changes K12267
  (+17 vs intF1 / +15 vs intF3, i.e. ref-enriched), then K02945 /
  K00800.  S10-style drill-down of K00297 (46 member genes; each K
  number here is a multi-gene ortholog, tab-separated in the c2 file)
  for both pairs (drilldown_K00297_2vs{1,3}.csv).
* Data property, not a bug: HUMAnN relabel abundances are ~1e-5, so
  S10's per-patient log2(x+1) differences are ~1e-6 in magnitude by
  construction (the paper's RNA-seq counts make them O(1)); the
  Welch/Student p columns carry the group signal (a few genes at
  p < 0.05).  The results/pathway/ DE table uses ratio semantics,
  hence its O(1) log2FCs on the same matrix.

Also: tests/README.md's layout listing stopped at test-08 and never
listed the five tests/-root step-level harnesses (test_vilon_common,
test_step1/2/4/5) -- completed; the per-test detail stays in the
MERGE_NOTES O entries and the test file headers.

## O29 (2026-12-11): analysis/rank_change.R gains --names /
## --names-thr -- pathway-name annotation on the S15-style figure

Motivation: the epu25p389 big-movers drill-down (two survival
facets vs the reference stratum, both highlighted on K00297) ran
into "which pathway is this?": the figure shows KO ids, and a
highlighted id without its name is not self-explanatory.  The name
source is a KEGG KO -> name map (map_ko_name.txt.gz format), which
a run already carries for other purposes.

Behavior: --names FILE takes a <pathway>\t<name> map (plain text or
gzip; readLines autodetects .gz).  "KEGG_" prefixes are stripped so
both id forms match, [EC:...] suffixes are dropped (the figure
shows the enzyme/function name, not the EC number), duplicates keep
the first.  --names-thr (default 10) sets the |rk.diff| gate: a
name line is drawn under every comparison-side union entry with
|rk.diff| >= namesThr, and the highlighted pathway is ALWAYS named
regardless of the gate.  Names are word-boundary truncated to 52
characters ("..."), right-aligned, cex 0.68, just below the entry
in the entry's color.  The paper box (xLim -5.2..5.2, 1650x1500)
is widened to the left only if a name would overflow it; the width
is measured on a throwaway png device of identical type and size
(strwidth needs a current plot region on this R build), and the
10.4-unit box / 11-inch mapping is kept when widening so
character sizes are unchanged.  When any name is drawn, the log
file gains a "named figure: N ... annotated" line (the figure code
is otherwise untouched).

Default unchanged: without --names, both the figure and the log
stay byte-identical to the pre-O29 code -- verified on epu25p389
(md5-stable no-names re-gens for both intF1 and intF3 figures:
3b3067b4... / f13265bb...).  Implementation notes: get_opt's
optional-no-value sentinel is NA_character_ (not NULL) on this R
build; the code maps it to NULL.  nameLines is initialized at the
top (NULL) so the log block is defined in --noplots mode too.

Tests: test-09 extended -- a toy names map built from the union
table itself; the named figure is written; the log reports the
annotated count; and a no-names re-gen in a fresh outdir must be
byte-identical (raw) to the first no-names figure.  test-09 70/0
after the log fix (2026-12-11).
