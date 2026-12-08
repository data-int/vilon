# ViLoN configuration reference

Every configurable parameter of the merged pipeline: where it lives, its
default, its validation, and what it does.  Companions:

* `config.txt` (repo root) — the shipped default set with comments; copy it
  into your working directory if you want to override anything.
* `CONFIG_DELTA.md` — the decision evidence behind each default, incl. the
  frozen-version comparison summarized in §4 below.
* `README.md` — the input file contract, the runbook and the "not an error"
  events.

## 1. How the config is read

* **Location.** `./config.txt` in the *working* directory (alongside the
  input CSVs).  Optional: any missing file or key falls back to the code
  default (`vilon_common.R::vilon_config_defaults()`).
* **Format.** Tab-separated `key<TAB>value`, one per line; `#` comments and
  blank lines are ignored.
* **Key names** are case-sensitive and must match exactly (`snf.K`, not
  `SNF.K`); unknown keys are ignored with a warning.  **Toggle values**
  (`snf`, `lra`, `coxfor`, `kmfor`) are case-insensitive.
* **The config is frozen at step1.**  step1 is the *only* step that ever
  reads `config.txt`; it validates the toggles and `cores` fail-fast,
  then stores the parsed table inside `meta.T.comPatients.<can>.rda` —
  the snapshot.  Steps 2–5 never touch `config.txt`; they load the
  snapshot from the meta rda.  Consequence: **editing `config.txt` after
  step1 has no effect until step1 is re-run** (cheap — it only re-reads
  the input CSVs).  If you change the config mid-run, re-run from step1,
  not just from the step that consumes the changed key.
* **Not configurable via config.txt** (deliberate):
  * `clinical` — auto-derived: TRUE iff exactly one `*.clinical.csv` is in
    the working directory (more than one is an error).  Drives all
    survival-dependent outputs.
  * `VILON_ROOT` — environment variable resolving the code root (the repo
    directory); not needed when running from the repo root.
  * step3 parallelism — that is `snakemake -j <N>`, not a config key.
    step3 reads no config keys at all (its two gene-set tables come from
    `data/`).
  * input file names — the `<can>.<type>.csv` contract; cancer type and
    data types are derived from the file names.

## 2. Keys

### First, the two levels of clustering: `ppexplore` vs `k`

The stratification works on **two different graphs**, and the two range
parameters bound different things on them:

**Level 1 — pathways inside a single patient (range:
`ppexplore.min` … `ppexplore.max`).**  Each patient's differential-
expression data is turned (step3) into a 186-node KEGG-pathway network
(the bpg).  step4_ViLoN then asks, *for this patient alone*: how many
pathway communities does this patient's network split into?
`BM_gaussian` tries every candidate count in the ppexplore range and
keeps the one with the best ICL (Integrated Completed Likelihood, a
BIC-style model-selection score).  The result is a partition of the
186 *pathways* into, say, 7 groups — a per-patient description, chosen
**automatically** (the paper's recipe 2/Inf = "let the data decide"; 2/9
is the bounded, cheaper variant).

**Level 2 — the patients (range: `kmin` … `kmax`, i.e. k).**  Every pair
of patients' Level-1 partitions is compared with VI (variation of
information; 0 = identical — and it can compare partitions of *different*
community counts, so each patient may legitimately have a different
number).  Averaged over the data types, these pairwise similarities form
the patient–patient network, which is clustered into **k patient groups —
once for every k from kmin to kmax**.  step5 then scores each k by
survival statistics (Firth cox).  Here the range is **explicitly
evaluated**: every k is tried and reported.

In short: `ppexplore` = "how many pathway modules *might a single patient
have*" (an intermediate quantity, auto-selected per patient by ICL);
`k` = "how many *patient* groups do we want in the end" (the answer, one
per k, survival-scored).  Different node sets (186 pathways vs n
patients), different selection (ICL per patient vs cox over the whole
range).  Cost: Level 1 scales with ppexplore range width × n_patients ×
n_types; Level 2 with (kmax−kmin+1) per method.

### The keys

| key | default | allowed values / validation | read by | effect |
|---|---|---|---|---|
| `kmin` | 2 | number; no validation — keep ≤ n−1 (see §3) | step4 ×3, step5 | lower bound of the final patient-stratification k range |
| `kmax` | 9 | number; no validation — effectively capped at n−1 | step4 ×3, step5 | upper bound of that range (clamped per method) |
| `ppexplore.min` | 2 | number ≥ 2, hard error otherwise (step4_ViLoN) | step4_ViLoN | lower bound of each patient's internal pathway-community exploration |
| `ppexplore.max` | Inf | number ≥ `ppexplore.min` or Inf, hard error otherwise | step4_ViLoN | upper bound of that exploration |
| `pmodel` | 1 | number; no validation | step4 ×3 | BH-adjusted model-q threshold for *storing* model rows in the stats tables |
| `ppairwise` | 0.05 | number; no validation | step4 ×3 | pairwise-coefficient p threshold (`fit$prob < ppairwise`) for counting a facet significant |
| `coxfor` | all | `all`\|`best`\|`none` (validated in step1) | step4 ×3 | which models get a Firth cox fit and a stats row |
| `kmfor` | best | `all`\|`best`\|`none` (validated in step1) | step5 only | which models get a Kaplan-Meier figure |
| `litbench` | none | `none`, or a table name in the code root's `literature/` (step5 hard-errors if missing) | step5 only | optional literature-benchmark rows/points |
| `snf` | snf | `snf`\|`none` (validated in step1) | step4_SNF | **permits** the method; `none` makes step4_SNF a no-op (the script is still invoked per the runbook — see §3) |
| `lra` | lra | `lra`\|`none` (validated in step1) | LRAcluster step4 | **permits** the method; `none` makes that step4 a no-op (as above) |
| `clustfor` | clinical | `clinical`\|`full` (validated in step1) | step4_ViLoN, LRAcluster step4 | which patients enter the de-novo network/clustering: `clinical` = only patients with usable survival data (the frozen behavior — the paper/production cohorts had complete clinical data, so the modes coincide there and this default is bit-identical to the frozen recipe), `full` = every data patient (de-novo clustering of the whole cohort; the survival analysis is then restricted to the clustered patients with usable survival data, with an explicit NOTE).  The SNF network already covers all data patients (O13), so this key does not change the SNF network; the SNF survival fits are restricted to the patients with usable survival data in either mode (a hard stop on missing rows was replaced by this restriction) |
| `cores` | 8 | positive number (validated in step1); **not** auto-detected | step2, step4_ViLoN | doMC threads for step2 normalization and the step4_ViLoN per-patient loop (frozen main hard-coded 30 on the authors' 36-core machine — set to your machine) |
| `snf.K` | 20 | number; no validation — clamped to min(K, n−1) at run time | step4_SNF | kNN neighbourhood size per data type (paper/production value 20) |
| `snf.alpha` | 0.5 | number; no validation (pass-through) | step4_SNF | width multiplier σ (SNFtool `affinityMatrix`'s `sigma`) of the local Gaussian kernel turning distances into similarity weights; 0.5 = frozen/paper value |
| `snf.T` | 10 | number; no validation | step4_SNF | number of SNF fusion iterations |

`n` = the number of patients in the method's patient network (ViLoN:
patients common to all data types after the clinical filter; SNF: network
patients; LRAcluster: patients complete across all data types) — see the
`config.txt` comment on `kmin`/`kmax`.  `snf.K`/`snf.alpha`/`snf.T` are
parsed even when `snf=none`, but are then inert.

## 3. Interactions and non-obvious behavior

* **`pmodel` does not control the headline table.**  step4 stores a model
  row only if BH q < `pmodel` (default 1 → keep all).  step5 then filters
  the summary table `significant_model_results.csv` at a **hard-coded
  q.model < 0.05** regardless of `pmodel` (frozen-main behavior, O14).
  If no model clears it, step5 writes `nonesig.txt` instead — a normal,
  documented outcome, not an error.
* **`ppexplore.*` and `kmin`/`kmax` are independent** — they bound
  different graphs at different levels (see "the two levels of
  clustering" in §2): changing one neither constrains the other nor
  changes its interpretation.
* **`coxfor=best` and `kmfor=best` mean different things.**  `coxfor=best`
  fits all k but keeps only the min-AIC model's row (a failed fit counts as
  AIC = +Inf).  `kmfor=best` draws one KM curve per method at the *first*
  significant row of the stats table — rows are in ascending k, i.e. the
  smallest significant k (frozen-web semantics; not AIC-based).
  `kmfor=all` draws one curve per (method, k) for which step4 actually
  produced a cluster rda (the clamped range).
* **Clamping vs infeasible k.**  Each step4 clamps the range upper end to
  n−1 (`topC <- min(kmax, max(kmin, n−1))`).  The clamp protects the upper
  end only: setting `kmin` above n−1 attempts an infeasible k and fails —
  keep `kmin ≤ n−1`.
* **The method toggles *allow*, they do not *trigger*.**  There is no
  orchestrator: the runbook runs all three step4 scripts
  unconditionally, and a disabled method's script is a graceful no-op —
  it prints "… disabled (config key …=none); nothing to do." and exits
  without a stats table or `*.clusters.<k>.Rda`; step5 then simply has
  no rows, KM curves or comparison points for that method.  ViLoN has no
  toggle and always runs.
* **Clinical contract.**  The clinical CSV needs `daystolastfollowup`,
  `daystodeath`, `vitalstatus` (0 = alive/censored, 1 = dead; the pipeline
  derives `time` from the first two, selecting by `vitalstatus`) and
  optionally `gender` (male/female).  ViLoN keeps patients with non-NA
  time and vitalstatus and time > 0, and its cox fit set additionally
  requires the vestigial `time > 1` (D3 — a no-op on THCA); the SNF
  network requires non-NA time only.
* **Partial clinical data (some patients lack a survival row).**  Control
  the de-novo patient set with `clustfor` (see the key table): `full`
  clusters *every* data patient and then runs the survival analysis on the
  subset of clustered patients that carry usable survival data (an explicit
  NOTE is printed and the fit set is that subset); `clinical` (default)
  clusters only the patients with usable survival data, as before.  All
  three methods write the cluster CSVs for their full de-novo patient set,
  so `full` gives you group assignments for patients without survival
  data.  A clinical file in which *no* patient has a usable row is still a
  hard error (the frozen `align_clinical` data-integrity stop) — partial
  data (at least one usable row) is the supported case.
* **step5 needs a display**: headless machines run it as
  `xvfb-run -a Rscript step5_genFigs.R`.

## 4. Defaults: merged vs the frozen versions

Sources: **paper/standalone** — the frozen standalone `main` @ `85d28b8`
(the paper's code; no config file, everything hard-coded).  **web
committed** — the web-server snapshot `vilon.online` @ commit `2cdf0ea`
(the committed state of the web deployment; its config keys were
namespaced `online.*`).  **web deployed** — the *dirty working tree* of
the machine that actually ran the Jan-25-2023 production run: uncommitted
post-run edits (e.g. the Feb-3 re-hard-coding of 2/Inf), which is why its
column sometimes differs from committed.  Decision evidence for every
row: `CONFIG_DELTA.md` §3.

| key | paper/standalone | web committed | web deployed | merged default |
|---|---|---|---|---|
| kmin, kmax | 2:9 hard-coded | 2 / 9 (config) | 2 / 9 | 2 / 9 |
| per-patient explore | 2…Inf hard-coded | 2…9 (kmin/kmax *reused*) | 2…Inf (re-hard-coded post-run) | 2 / Inf (`ppexplore.min/max`) |
| pmodel / ppairwise | 1 / 0.05 hard-coded | 1 / 0.05 | same | 1 / 0.05 |
| coxfor / kmfor | all / all (hard-coded) | all / best | same | all / best |
| litbench | ON, hard-wired | (no such logic) | — | none (opt-in) |
| snf / K, σ, T | ON; 20 / 0.5 / 10 hard-coded | ON; 20 / 0.5 / 10 hard-coded | same | ON; 20 / 0.5 / 10 (K/σ/T now keys) |
| lra | ON (always run) | OFF (empty config value) | off | ON |
| cores | 30 hard-coded | no key (fallback 8) | 8 | 8 |
| clinical | hard-wired flow | auto-derived | auto-derived | auto-derived (not a key in any version) |

Since the D2 revision (2026-12-07, `snf.K` 5 → 20), the merged defaults
are the **paper's recipe for every algorithmic knob**.  The remaining
differences from the paper are deliberate: `kmfor=best` (the web's figure
choice — one representative KM per method instead of all k),
`litbench=none` (opt-in; the standalone hard-wired the literature
benchmark ON) and `cores=8` (machine-dependent; set to your machine).  The
web values are production-deployment choices: the bounded 2/9 per-patient
range (a key-reuse side effect, split out as `ppexplore.*` in the merge),
SNF K=20, and LRA-off / cores-8 as cost savings.

## 5. Typical config for a new research run

The defaults ARE the paper's recipe, so a minimal config only sets the
machine size:

```
cores	<N>            # e.g. 64 (the THCA reproduction run used 64)
```

plus, optionally:

```
ppexplore.max	9     # reproduce the Jan-2023 web deployment's recipe
litbench	<name>    # include the literature/ benchmark rows in step5
```
