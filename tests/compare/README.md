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
both sides succeeded is equal.  The harness itself never "fixes" a version:
expectations encode *characterized behavior of the frozen sources*; the
`merged` row encodes *desired post-merge behavior* (filled in as the merge
lands).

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
| `3type`  | `thca_toy_8x500.rda`            | rnaseq, meth, cnvsnp | yes | full pipeline |
| `2type`  | `thca_toy_8x500.rnaseq.cnvsnp.rda` | rnaseq, cnvsnp        | yes | type-set flexibility (main hard-codes 3 types) |
| `noclin` | `thca_toy_8x500.rda` (clinicalData dropped) | all 3 | **no** | optional clinical (online made it optional) |

The fixture is 8 patients x 500 features, **all patients alive (zero
survival events)** — deliberately degenerate: it exercises error paths and
keeps runs in minutes.  Because n=8 < 9 (the scripts' max cluster count)
and K=20 (the scripts' SNF neighbour count), **every step-4 variant of
both source versions crashes on it** — characterized in
`lib/compare-lib.R::cmp_cases()` and in the report appendix.  These are
properties of the *frozen sources on a small fixture*, not harness bugs.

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
  with `set.seed(20261124)` and single-threaded-BLAS env vars.
* **Steps**: step2 (R), step3 (perl `tools/genBPGs.pl` directly, bypassing
  snakemake), step4a (ViLoN), step4b (SNF), step4c (LRAcluster), step5
  (under `xvfb-run` for X11 when available).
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

Small-n crashes (8 patients, both versions): step4a `BM_gaussian` at
cn=9 (`blockmodelskmeans` eigenvector subscript), step4b
`affinityMatrix(Dist, K=20)` (subscript), step4c `kmeans(·, 9)` (main) /
`sapply`→3-D-array-vs-list (online), step5 missing upstream rdas
(main) / degenerate zero-event stats crash (online).  Zero-event fixture:
coxphf warns → error under `warn=2`, caught by `try()`.  Plus: online
last-3-dot-tokens ID parsing, online step4b `fullSize` assuming rnaseqT,
main step2 positional indexing, step2 tie-break order.
