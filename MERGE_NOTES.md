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
* **Significance filter**: main hard-codes 0.05 on `q.model`; online uses
  `cfgTable$online.pmodel` (1 in the materialized cfg).  Merged: config-driven.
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
| O1 `is.na` matrix test   | yes (step5)   | ☐ |
| O2 `$` on NA `d`         | yes (step5)   | ☐ |
| O3 mixed-col rbind       | yes (step5)   | ☐ |
| O4 `max()`-on-empty      | yes (step5)   | ☐ |
| O5 `met`/`meth` typo     | yes (step4 ×3, via `stats$met <- met`) | ☐ |
| O6 `lracluster`/`lra` KM filename | yes (step5, both KM branches) | ☐ |
| O7 3-token ID parsing    | no (materializer emulates production dot-names) | ☐ |
| O8 `fullSize` rnaseqT    | no            | ☐ |
| O9 LRA sapply→array      | no (fixtures use unequal shapes) | ☐ |
| O10 small-n/zero-event   | no (tiny case = acceptance test for merged) | ☐ |
| O11 dir.create warn      | no (cosmetic) | ☐ |
| M1 `max(dd$id)`          | yes (main step5) | ☐ |
| M2 `points()` on NULL    | yes (main step5) | ☐ |
| M3 hard-coding           | no (cases 2type/noclin = acceptance tests) | ☐ |
| E1 coxphf 1.13.4         | yes (env pin `CMP_RLIB`) | ☐ (robustness) |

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

## Merge sequence (approved)

1. ~~`config.txt` contract + code root.~~ **done** — `vilon_common.R` +
   `config.txt` + `tests/test_vilon_common.R` (see section above).
2. ~~step1: CSV reader, `can` auto-derived, inroot/outroot.~~ **done** —
   see "Merge step 2 (done)" above.
3. step2/step3: re-parameterized (types from config, name-based indexing,
   `1t_nt.` strip — O7).
4. step4: K/alpha/T from config (defaults 5/0.5/10), cluster range
   `min(kmax, n-1)`, K ≤ n-1, zero-event handling, LRA `lapply` fix (O8, O9,
   O10), `stats$met` (O5).
5. step5: robust stats path (O1-O6), PNG default, config-driven filter,
   clinical optional.
6. Drop TCGA/TCGA2STAT; literature benchmark opt-in.
7. Wire the `merged` harness version; drive
   `--versions main,online,merged` green (tiny/noclin/2type are the
   merged-version acceptance tests).
