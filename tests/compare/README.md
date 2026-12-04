# ViLoN cross-version comparison harness

Runs the **frozen source versions** of the ViLoN pipeline — standalone
(`main`) and web-server (`online`) — plus, once it exists, the **merged**
code, on a common set of fixture cases, and compares their outcomes and
artifacts at any time.  This is the safety net for the `vilon.online`
merge: before, during and after merging we can see exactly how the merged
code behaves relative to both parents.

## Usage

```sh
# everything (all cases x all available versions, all steps)
Rscript tests/compare/compare.R

# subsets
Rscript tests/compare/compare.R --cases 3type --versions main,online
Rscript tests/compare/compare.R --steps step2,step3

--force    ignore step memoization
--quiet    less console output
```

Outputs (gitignored scratch, under `tests/compare/run/`):

* `run/report.md`  — human-readable summary: outcomes vs expectations,
  failure messages, artifact comparisons, characterized-bugs appendix
* `run/report.rda` — structured results (`status`, `errors`, `verdicts`,
  `cmp_res`, `n_pat`)
* `run/<case>/<version>/` — per-(case, version) scratch dir mirroring that
  version's layout, with the step artifacts

**Exit code 0** iff (a) every (case, version, step) outcome matches the
case's expectation and (b) every step2/step3 artifact comparison where
both sides succeeded is equal.  Expectations encode *characterized behavior
of the frozen sources*; the `merged` row encodes *desired post-merge
behavior* (filled in as the merge lands).  The only place the harness
reaches into the frozen scripts is the documented **step5 robustness shim**
(see "How it works") — without it the frozen step5 cannot complete on any
fixture with clinical data at all.

## Versions

`versions/<name>/` holds a **frozen snapshot** of a source tree plus a
`manifest.txt` (file md5s + git provenance), built by
`make_snapshots.R`:

```sh
Rscript tests/compare/make_snapshots.R <name> <src-dir>
```

Snapshots exist for `main` (85d28b8) and `online` (2cdf0ea + 5 dirty
files).  `merged` is special: it points at the repo root and is only
considered available once the merged scripts exist there.  When the merge
lands: (1) implement its `cmp_materialize` layout (config.txt + inroot CSV
inputs), (2) set its expectation rows, (3) run
`Rscript tests/compare/compare.R --versions merged`.

## Cases

| case | fixture | types | clinical | purpose |
|------|---------|-------|----------|---------|
| `3type`  | `thca_toy_24.rda`                  | rnaseq(500), meth(480), cnvsnp(420) | yes  | full pipeline, both source versions run end-to-end |
| `synsig` | `thca_toy_24.rda`                  | rnaseq(500), meth(480), cnvsnp(420) | yes  | like 3type, but the online stats tables are overwritten with one synthetic significant row per method before step5, so the online result block (table + KM curves + `comparison.png`) *executes* end-to-end — the only case that exercises that path (real fixture never yields a significant online model) |
| `2type`  | `thca_toy_24.rnaseq.cnvsnp.rda`    | rnaseq(500), cnvsnp(420)             | yes  | type-set flexibility (main hard-codes 3 types — its one documented failure) |
| `noclin` | `thca_toy_24.rda` (clinicalData dropped) | all 3 | **no** | optional clinical (online made it optional; main requires it) |
| `tiny`   | `thca_toy_8x500.rda`               | all 3 (500 each)                     | yes  | degenerate case: 8 patients, zero events — every step-4 variant of both source versions crashes (characterized); the merged version must run it cleanly |

The primary fixture is 24 patients (all 16 THCA deaths + first 8 alive),
**500/480/420 features per type (deliberately unequal)**.  Both choices are
load-bearing:

* the frozen scripts use SNF `K=20` (needs n ≥ K+1 = 21) and cluster up to
  `cn=9` (needs n ≥ 9); 16 events keep the cox models non-degenerate so the
  stats tables (and step5) are non-empty;
* the per-type feature counts mirror production (where type dimensions
  differ by orders of magnitude) and avoid the online LRAcluster
  `sapply`-simplification bug (identical shapes → 3-D array → "the input
  data must be a list!").

`tests/make_fixture.R` rebuilds everything deterministically from the full
THCA rda (`scratch/tcga_datasets/`): all deaths + first-sorted alive
patients to reach `n_pat`, first-sorted genes per type.

The `tiny` case's failures are properties of the *frozen sources on a
small degenerate fixture* (root causes in
`lib/compare-lib.R::cmp_cases()` and the report appendix) — not harness
bugs.  They double as the acceptance test for the merged version's
robustness fixes (clamp cluster range to n−1, cap K at n−1, handle zero
events).

## How it works

* **Materialization** (`cmp_materialize`): builds `run/<case>/<version>/`
  in that version's native layout.  `main` gets
  `tmp/THCA/intermediate_files/<dTypes>.T.comPatients.THCA.rda` with the
  type matrices saved in `case$types` order (its step2 indexes objects by
  *position*).  `online` gets the flat `./<dTypes>.T.comPatients.
  vilon.online.rda` + a synthesized `meta.T.comPatients.vilon.online.rda`
  (cfgTable `online.*` columns, kmin=2, kmax=9, snf/lra on), and its
  sample names are dash→dot converted (its production CSV contract; its
  patient-ID parsing and clinical re-keying assume dot-separated names).
* **Determinism pinning** (`cmp_patch` + `CMP_SEQ_BACKEND_SRC`): the step
  scripts' `registerDoMC(...)` line is replaced by a small sequential
  backend that is a clone of foreach's default backend with **per-iteration
  environment isolation** (replicating doMC worker isolation; doSNOW is not
  installed).  This matters: foreach's no-backend fallback shares one
  environment across iterations, which silently breaks the scripts'
  per-iteration accumulator pattern (`ppList`).  Runs are also prefixed
  with `set.seed(20261124)` and single-threaded-BLAS env vars.  The env
  prefix is a shell `export A=1 B=2 &&` — bare `VAR=value &&` assignments
  are shell-local and **not** exported to the Rscript child, which
  silently voided the coxphf pin, the BLAS pin and the TEST_NONSIGNIF
  flag (caught 2026-12-04 by the flag landing on a fixture where the
  filter should have been bypassed).
* **Robustness shim** (`cmp_apply_shim` + `CMP_SHIM`): the frozen step5
  *cannot complete with clinical data as shipped* (see "Characterized
  bugs" below) — the fatal `if(!is.na(dd))` matrix test, `$` on an NA
  scalar, a mixed-column rbind, `max()`-on-empty traps under
  `options(warn=2)`, the `met`/`meth` typo (all three online step4
  scripts save `stats$meth` while step5 reads `d$met` — without the
  shimmed `stats$met <- met` the result block can never run on real
  data), and the `lracluster`/`lra` KM cluster-filename mismatch.  So
  the per-run `patched/` copies (never the frozen snapshots) get a
  handful of surgical line edits that make each degenerate path do what
  the surrounding code clearly intends (no-op marker / literature-only
  table / empty plot).  Every edit asserts its target occurs exactly
  once (or, for the KM filename, in *both* occurrences via
  `replace_all`), so a changed frozen source fails loudly.  Shims ≠
  fixes: the merged code must address every one of them — see
  `MERGE_NOTES.md`.  In addition, when the script's significance filter
  would drop **every row** the harness exports `CMP_TEST_NONSIGNIF=1` and
  the filter is bypassed, so the result block (table + KM curves + plot)
  still *executes* on whatever rows exist instead of being skipped.
* **Steps**: step2 (R), step3 (perl `tools/genBPGs.pl` directly, bypassing
  snakemake), step4a (ViLoN), step4b (SNF), step4c (LRAcluster), step5
  (under `xvfb-run` for X11 when available).  The `synsig` case injects
  synthetic significant stats rows into the online stats rdas right
  before step5 (`cmp_inject_synsig_stats`) so the online result block
  executes — deterministic, documented, online-layout-only.
* **Memoization**: successful steps cache under `run/<case>/<ver>/<step>/`
  keyed by a hash of snapshot manifest + fixture + case + seed + R version
  + layout + materialize generation (`MAT_GEN` — bump it when the
  materializer logic changes).  Failures/skips are never memoized.
* **Comparison**: step2/step3 artifacts (`.P.rnk`, `.prior01.bpg`) are
  compared exactly (ranked lists: content equality on ID→P, tie-break
  order differences are reported, not failed — online sorts ties by logFC,
  main does not).  Step4 stats tables are compared on (model, cn) keys
  with structural invariants; step5 summary tables + figure checksums.
  Known legitimate cross-version differences (dataInt, clinical optionality)
  are tagged `expected-diff`, never failing.

## Characterized bugs in the frozen sources (see report appendix)

**Step5 cannot complete with clinical data (both versions).**
Online: `if (!is.na(dd))` — `is.na()` on a data.frame returns a *matrix*,
so the test errors ("condition has length > 1") whenever `dd` is a data
frame, i.e. in **every** world where models were found; the "no
significant model found" no-op is only reachable via an accidental
mixed-column rbind error, i.e. only in the world where real results get
discarded.  With all stats NULL, `d` is NA and `d$id<-seq(NROW(d))`
crashes.  (Production evidence: the 2023 run left **no step5 artifacts**
— no `significant_model_results.csv`, no `nonesig.txt`, no
`comparison.png`.)  Main: `max(dd$id)` on the empty post-filter set →
warning → error under `options(warn=2)` (whenever no model beats the
hard-coded q<0.05); `100*max(ddd$absHR)+1` hits the same trap on the
empty frame.  The harness shim (above) makes these degenerate paths
behave as the surrounding code intends and runs the result block via
`CMP_TEST_NONSIGNIF` when no model has a significant facet.

**Online `met`/`meth` typo — the result block is dead code even after
those fixes.**  All three online step4 scripts save `stats$meth <- met`,
but step5 reads `d$met` everywhere (`dd$met`, the per-method BH loop, the
KM `cn` selection, the final plot).  `d$met` is NULL → `dd$met` is NULL →
the BH loop never runs and the subset rbind is empty → the block is a
no-op **regardless of significance** (pre-shim: it hits the `is.na`
crash instead).  This is the root cause of the missing production
artifacts.  A second KM-path bug: step5 loads
`paste0("./", tolower(met), ".clusters.", cn, ".Rda")` but LRA step4
saves `lra.clusters.<cn>.Rda` — `tolower("LRAcluster")` ≠ `"lra"`, so KM
crashes whenever LRAcluster is a best model.  The shim fixes both (step4
gets `stats$met <- met`; step5 maps the LRA prefix).  Full bug register
with line numbers, evidence and merge check-off:
`MERGE_NOTES.md` at the repo root.

Small-n / zero-event crashes (the `tiny` case; 8 patients, both versions):
step4a `BM_gaussian` at cn=9 (`blockmodelskmeans` eigenvector subscript),
step4b `affinityMatrix(Dist, K=20)` (subscript), step4c `kmeans(·, 9)`
(main) / `sapply`→3-D-array-vs-list (online); the resulting missing
stats rdas make main step5 fail at `load()`, while online step5 takes the
shimmed no-significant-models no-op (ok).  Zero-event fixture:
coxphf warns → error under `warn=2`, caught by `try()`.  Plus: online
last-3-dot-tokens ID parsing, online step4b `fullSize` assuming rnaseqT,
main step2 positional indexing, step2 tie-break order.

**coxphf version trap:** the step scripts set barcode rownames on the
survival frame; coxphf ≥ 1.13.4 (the 2026 release) indexes
`linear.predictors` with `as.numeric(rownames(data))` → "NAs are not
allowed in subscripted assignments" → every cox fit becomes a try-error in
*both* versions.  The harness pins coxphf 1.13.1 (the version current at
the 2023 production runs) via `CMP_RLIB`.
