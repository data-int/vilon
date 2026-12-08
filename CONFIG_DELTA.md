# ViLoN config & default delta inventory — decision document

Inventory of every parameter that differs across the four states of the
pipeline, so each default the merged code ships with is a *decision*, not an
accident.  Sources:

* **main**  — frozen standalone A, `/bi/gap/work/dkreil/EPU25/vilon` @ `85d28b8`
  (dirty).  The paper's code.  No config file: everything hard-coded.
* **online** — frozen web-server B, `vilon.online` @ committed `2cdf0ea` *and*
  its deployed working tree (dirty; the dirty edits post-date the Jan-2023
  production runs and are marked **deployed** below).
* **paper-repro** — the config actually used for the THCA reproduction run
  (`vilon_paper_repro/THCA/config.txt`), executed on the **merged** code.
* **merged** — this worktree; code defaults in `vilon_common.R::vilon_config_defaults()`
  and the shipped `config.txt`.

## 1. Key-by-key table

| key | main (frozen A) | online committed (2cdf0ea) | online deployed (dirty) | paper-repro | merged default | merged config.txt |
|---|---|---|---|---|---|---|
| kmin | 2 (hard-coded `cns<-2:9`) | `online.kmin` = 2 (config) | 2 | 2 | 2 | 2 |
| kmax | 9 (hard-coded `cns<-2:9`) | `online.kmax` = 9 (config) | 9 | 9 | 9 | 9 |
| pmodel (model q cut) | 1 (hard-coded `pvalThr<-1`) | `online.pmodel` = 1 | 1 | 1 | 1 | 1 |
| ppairwise (facet prob cut) | 0.05 (hard-coded `probThr<-0.05`) | `online.ppairwise` = 0.05 | 0.05 | 0.05 | 0.05 | 0.05 |
| coxfor | all (code fits every k) | `online.coxfor` = all | all | all | all | all |
| kmfor | all (code draws every k) | `online.kmfor` = best | best | best | best | best |
| litbench | **ON, hard-wired** (`step5` reads `literature/tcga_cell14_clinRiskRes.txt`) | not present (no benchmark logic in online step5) | not present | none | none (opt-in) | none |
| snf | ON, K=20, alpha=0.5, T=10 hard-coded | `online.snf` = snf; K=20/0.5/10 hard-coded | same | snf; K=20/0.5/10 | snf; K=20, alpha=0.5, T=10 (D2, revised 2026-12-07) | snf; K=20 |
| lra | ON (separate `LRAcluster` step, always run) | `online.lra` = *(empty → off)* | empty | none | lra (on) | lra |
| cores | 30 (`cores <- 30/threads`) | fallback 8 (code); **no `online.cores` key in config** | 8 | 64 | 8 | 8 |
| per-patient explore range (step4 ViLoN) | 2 … Inf (hard-coded) | **2 … 9 (from `online.kmin`/`online.kmax`)** | **2 … Inf** (hard-coded Feb-3 edit, post-run) | 2/Inf (default) | **2/Inf (config keys `ppexplore.min`/`ppexplore.max` — D1 resolved 2026-12-07)** | 2/Inf (active lines) |

`clinical` is not a key in any version; the merged code auto-derives it from
the presence of a clinical CSV (matching the online behavior).

Per-patient range in the **Jan-25 production run** (worktree at `55bbec5`
+ dirty): behaved as **2/9** — settled empirically, not by code
archaeology (MERGE_NOTES O15: 2/9 + production bpgs + production patient
order → ARI 1.000000 at all k, `/tmp/opencode/ordertest.log`); consistent
with the run-dir `config.txt` (`online.kmin 2` / `online.kmax 9`, mtime
Jan 17).  The config-driven commit `2cdf0ea` is dated Jan 31 (after the
run); the frozen web snapshot is the post-run dirty state.

## 2. Behavior deltas that are NOT config keys

These changed results between the frozen sources and are *not* expressible
through the config file; each had to be decided in code.

| delta | main | online committed | online deployed | merged |
|---|---|---|---|---|
| step2 rnaseq logFC=0 tiebreak | absent | absent | **present** (Feb-10 edit) | present (port of the deployed edit; proven irrelevant to bpgs: `genBPGs.pl` reads `abs(P)` into a hash, Feb-10 logFC tiebreak cannot change bpgs — see MERGE_NOTES O15) |
| ViLoN `set.seed(19340314)` before final SBM | none | none | **present** (Feb-3 edit; a no-op — `BM_gaussian$estimate()` verified deterministic) | absent |
| SNF clinical filter (network patient set) | `time>1`-era code: is.na(time)/is.na(censor)/time>0 (496) | `!is.na(time)` ONLY (497; A3NN kept) | same | **`!is.na(time)` ONLY** (O13, prod parity) |
| ViLoN clinical filter | `time>1`-era code (496) | `!is.na(time) & !is.na(censor) & !time<=0` (496) | same | same as online (496; O13 kept this one as-is) |
| cox-fit patient filter (`dat`) | `time>1` | `time>0` | `time>0` | ViLoN `time>1` (inherited), SNF `time>0` — **no-op on THCA** (no patient with 0<time≤1), see D3 |
| summary-table significance filter | `ps < pvalThr` (1) | `q.model < 0.05` hard-coded | same | hard-coded 0.05 (O14, prod parity) — note: pmodel (1) gates *storage*, 0.05 gates the *summary table*; the frozen web code did both |
| ViLoN final `cns` range | `2:9` hard-coded | `minC:maxC` = 2:9 (config) | 2:9 (config) | `kmin : min(kmax, n-1)` (config, clamped) |

## 3. Decisions (and their evidence)

* **D1 — per-patient ViLoN explore range: 2…Inf (merged/paper) vs 2…9 (web config).**
  *What was done (updated 2026-12-06):* the Jan-25-2023 production run
  **behaved as per-patient 2/9** — settled empirically: the 2/9 +
  production-bpgs + production-patient-order probe reproduces ALL 8
  production ViLoN partitions at ARI 1.000000 with exact cluster sizes
  (MERGE_NOTES O15 probe matrix; `/tmp/opencode/ordertest.log`).  This is
  consistent with the run-dir `config.txt` (mtime Jan 17: `online.kmin 2`,
  `online.kmax 9`).  The earlier mtime-based recipe claim is superseded by
  the corrected timeline: the run-host worktree was at `55bbec5` + dirty on
  Jan 25, the config-driven commit `2cdf0ea` is dated Jan 31 (AFTER the
  run), and the frozen web snapshot carries the post-run dirty state with
  2/Inf re-hard-coded.  Code archaeology alone could not pin the Jan-25
  per-patient state; the probe did.  (The 2/Inf + production-bpgs probe
  remains as archival completeness — 2/9 already matches production
  exactly, so it cannot change the verdict.)  With **clean** (root-rda)
  bpgs both recipes drift vs production, because the mislabelled export
  (σ) is the sole drift source.
  *Decision:* keep **2/Inf** as the merged default (paper semantics;
  "allow for automated selection"), because (a) it is what the paper's
  stratification used, (b) 2/9 is a property of the *web config* of one
  production deployment, not of the algorithm, and (c) the merged step4
  reproduces the production Jan-2023 partitions anyway when given the same
  (production) inputs — clinical-CSV patient order + deterministic per-cn
  SBM.  **Open question (user):** expose a per-run per-patient range
  (e.g. a `ppexplore` key, or reuse `kmin`/`kmax`) so the web deployment
  can declare its own recipe; default stays 2/Inf.
  *Resolved (2026-12-07, user decision: "if this is different anywhere,
  make it configurable, discuss possible defaults"):* it IS different
  across deployments (paper/standalone 2/Inf vs web production 2/9), so
  it is now a config key pair `ppexplore.min`/`ppexplore.max`
  (vilon_common.R defaults + shipped config.txt active lines), read and
  validated in step4 (min >= 2; max >= min or Inf).  **Default 2/Inf** —
  the paper recipe, and the value every merged run so far used, so the
  default changes no result; 2/9 (the Jan-2023 production behavior) is
  reproducible by setting `ppexplore.max 9`.  2/9 is NOT made the
  default: it is a property of one deployment's config, not of the
  algorithm, and the paper's results were produced with 2/Inf.

* **D2 — snf.K default: 20 (merged) — REVISED 2026-12-07.**
  Merged code parameterized the hard-coded K=20; the first merge shipped
  5 as a cheap generic default, with the paper-repro config setting 20
  for reproduction parity (production W == merged W to 2.78e-17 with
  K=20).  **Revised (user decision 2026-12-07):** the default is the
  paper/production value **20** again — 5 was chosen only for cheap
  testing, was never validated against a paper result, and a research
  tool's default should reproduce the published method.  Unit-test
  expectations were updated to match; the test/compare harnesses keep
  their explicit `snf.K 5` fixture configs for speed (they write
  config.txt explicitly, so the default change does not touch them).

* **D3 — cox-fit patient filter `time>1` vs `time>0`.**
  Inherited verbatim from the frozen sources (ViLoN `time>1`, SNF `time>0`).
  No THCA patient has 0<time≤1, so this cannot affect THCA results.
  Decision: keep as-is (frozen parity); note in README that `time>1` is
  intentional-looking-but-vestigial (comment in code says "should remove
  earlier").  Revisit only if a cohort shows a difference.

* **D4 — litbench default: none (merged) vs ON (main hard-wired).**
  Frozen main always appends the `tcga_cell14_clinRiskRes` literature rows;
  the paper-repro run set `litbench=none`.  Decision: opt-in via config
  (merged status quo), because the benchmark is a comment on results, not
  part of them, and its absence changes row counts of
  `significant_model_results.csv` (13 vs 14+ rows).  Accepted.

* **D5 — cores default: 8 (merged) vs 30 (main) vs 64 (paper-repro) vs 8 fallback (online).**
  Decision: 8 is a safe cross-machine default; the paper-repro config sets
  64.  Accepted.

* **D6 — `online.` key prefix dropped in merged code.**
  The frozen web code namespaced every key `online.*`; the merged standalone
  contract drops the prefix.  A web-deployment config must be rewritten
  (mechanical: strip `online.`).  Accepted; documented in config.txt header.

## 4. ViLoN drift vs production — settled (mislabelled input, not config)

An earlier draft of this section hypothesized a limma/edgeR *version*
delta as the residual drift source (measured on a 10-patient step2
subset: cnvsnp bit-identical, meth ≤1.3e-14, rnaseq ≤2.7e-12 between the
prod R 4.1.2 and repro R 4.3.x stacks).  That is NOT the cause.  The
settled root cause (MERGE_NOTES O15, full evidence chain):

* **Production ViLoN consumed mislabelled meth intermediate CSVs.**  The
  Jan-20 `orig.step2` read `intermediate_files/*.csv` (not the root rda);
  the meth path carries a fixed row permutation σ of the 23400-probe gene
  list (93 contiguous cyclic-rotation runs; 82.9 % of genes displaced ≤ 1;
  same lineage in the Jan-20 P.rnk files — verified 100 % on two
  patients).  Only meth is affected; the rnaseq path of the same export
  matches the root exactly.
* **ViLoN is sensitive to the relabel, SNF/LRA are invariant.**  A bpg row
  carries the pathway membership of its *label* but the statistics of the
  gene its *row* holds → the `t(bpg) %*% bpg` pathway adjacency is
  scrambled.  SNF's `affinityMatrix` builds per-feature-vector kNN graphs
  (names never enter), so W and every SNF/LRA result is invariant — which
  is exactly why only ViLoN drifted (SNF reproduces to 10 digits, O13).
* **The recipe + order probes close the loop.**  2/9 + production bpgs +
  production (clinical-CSV) patient order reproduces all 8 production
  partitions at ARI 1.000000 with exact sizes.  Production patient order =
  the author's Jan-17 clinical CSV row order minus the 7
  filter-dropped patients (adjacent-preservation 1.0) — the convention the
  merged step4 derives by construction.
* **No version/determinism/core-count drift exists.**  blockmodels 1.1.5
  is the only CRAN version since 2021-12-01; `BM_gaussian` is RNG-free
  (deparse scan of the whole namespace); ARI identical in R 4.3.1 and
  4.1.2; ncores irrelevant.

Consequence: the merged pipeline on clean (root-rda) input will never
match the production partitions — that partition is an artifact of the
mislabelled export, not a benchmark to chase.  The reproduction target
remains the frozen standalone recipe (2/Inf) on the root rda
(paper-repro run).
