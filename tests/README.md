# ViLoN test harness (Phase 1: characterization of the *current* code)

Golden-master / characterization net for the ViLoN pipeline, built **before**
the data-type configurability refactor, so that the refactor can be proven
behaviour-preserving on the deterministic core.

## What is tested

| Case | Input | Expected (current code) |
|------|-------|--------------------------|
| `A-3type` | 3-type toy (rnaseq+meth+cnvsnp, 8 patients x 500 features) | full default pipeline runs end-to-end |
| `B-2type` | 2-type toy (rnaseq+cnvsnp, no meth) | step2/step4 **fail** (hard-coded type list + `can`) -- documented limitation; after the Phase-3 refactor this case must run successfully |

Boundaries and how they are compared (all under case `A-3type`):

| Step | Deterministic? | Compared against golden |
|------|----------------|--------------------------|
| step2 -> `.P.rnk` | yes (voom/limma, per-patient) | exact text |
| step3 -> `.bpg` (perl `tools/genBPGs.pl`) | yes (pure Perl) | exact text |
| step4 ViLoN (SBM/VI/Firth) | stochastic | **[PIN]ned** (sequential backend + `set.seed`), exact if stable across two capture runs, else structural invariants (`STABLE` flag in the golden dir) |
| step4 SNF (spectral + Firth) | stochastic (kmeans init) | **[PIN]ned** seed, same policy |
| step4 LRAcluster (runif EM loop + kmeans) | stochastic | **[PIN]ned** seed, same policy |
| step5 -> `THCA.all.tab` | yes (given the 3 stats RDAs) | exact text (PDF is cosmetic, not checked) |

## Layout

```
tests/
  run_tests.R           # entry point:  Rscript tests/run_tests.R
  capture_golden.R      # one-shot: (re)write tests/golden/  [long-running]
  make_fixture.R        # rebuild tests/fixtures/ from scratch/tcga_datasets/
  lib/pipeline.R        # case builder, [PIN] patches, step runners, memoization
  test_vilon_common.R   # unit: config.txt contract + code-root resolution
  test_step1_readData.R # step1 end-to-end: CSV reader, artifact contract
  test_step2_normData.R # step2 end-to-end: DE ranked lists, outroot support
  test_step4_stratification.R  # step4 end-to-end: ViLoN/SNF/LRA artifacts
  test_step5_genFigs.R  # step5 end-to-end: worlds A-H (real pipeline; the
                        #   result block runs on injected significant stats)
  fixtures/             # committed, small
    thca_toy_8x500.rda                  # 3-type toy (step-1 output contract)
    thca_toy_8x500.rnaseq.cnvsnp.rda    # 2-type toy (no methT)
    go_extract.tsv                      # 300 GO terms, each w/ >=1 fixture gene
    kegg_extract.tsv                    # 40 pathways, same rule
    kegg_extract.ids                    # same pathways, original .ids order
    manifest.txt                        # parameters + source rda md5
  golden/               # committed baselines (from the pinned run)
  run/                  # gitignored scratch: per-case dirs, memoized step caches
  testthat/
    helper-pipeline.R   # memoized runners + golden compare helpers
    test-01-contract.R  # fixture/annotation contract
    test-02-step2.R     # .P.rnk exact golden
    test-03-step3.R     # .bpg exact golden + snakemake wiring check
    test-04-step4-vilon.R
    test-05-step4-snf.R
    test-06-step4-lra.R
    test-07-step5.R
    test-08-known-limitation-2type.R   # flipped after Phase 3
    test-09-analysis.R  # analysis/ S10/S15/S14 scripts on the toy (O21)
    test-10-clustfor.R  # clustfor: fit set vs network, all modes (O22)
    test-11-step4-robust.R  # step4 robustness on long runs, ppmon (O24)
    test-12-neff.R      # O27: N_eff population-consistent split tables
```

The `test_step*.R` / `test_vilon_common.R` files at the `tests/` root
are standalone step-level harnesses (each runs the REAL merged scripts
on scratch fixture runs, exits 0/1, no testthat): run them individually
with `Rscript tests/<file>.R`.  The `testthat/` suite is what
`run_tests.R` drives (memoized case A; a full run is minutes, reruns
faster).

## Running

```sh
Rscript tests/run_tests.R            # test suite (memoized: first run ~min, reruns fast)
Rscript tests/capture_golden.R       # re-capture goldens (runs the pipeline x2, ~10-30 min)
Rscript tests/make_fixture.R         # rebuild fixtures (needs scratch/tcga_datasets/)
```

## How it works

* A **case** is a scratch dir (`tests/run/<case>/`) mirroring the layout the
  monolithic step scripts expect (`tmp/THCA/...`, `data/`, `tools/`,
  `literature/`, `LRAcluster/R/`), so the **unmodified** scripts run
  verbatim with CWD = case dir.
* **Pinning** (`[PIN]` markers, see `lib/pipeline.R::vilon_pin_edits`): the
  only changes to any script are `registerDoMC -> registerDoSEQ` and a
  `set.seed(20261124)` at the stochastic steps. No scientific change.
* **Determinism env**: single-threaded BLAS (`OPENBLAS/OMP/MKL/VECLIB/NUMEXPR
  _NUM_THREADS=1`) for bitwise-reproducible numerics.
* **step3** is invoked as the exact shell command of the snakemake rule
  (`perl tools/genBPGs.pl <in> <GO> <KEGG> abs > <out>`); a separate test
  checks the snakemake `INFILES` wiring picks up all `.rnk` files.
* **Memoization**: each step caches artifacts + an input hash (all step
  scripts, LRAcluster R sources, perl, snakemake file, fixtures, annotation
  extracts, pin spec, R version). Editing any pipeline input re-runs the
  affected case end-to-end -- which is exactly the invalidation we want
  during the refactor. Force with `force = TRUE`.
* step5 runs under `xvfb-run` when available (headless X for `X11()`).

## Known pre-existing quirks preserved as-is (characterized, not fixed)

1. **`.ids` vs `.tsv` order mismatch**: step4 names the SBM membership rows
   with `data/c2.cp.kegg.v6.0.symbols.ids` (alphabetical) while the `.bpg`
   columns follow the `.tsv` (non-alphabetical) order. Labels are
   cross-wired, but the VI comparison uses both patients' community vectors
   in the *same* (tsv) order, so no numeric output changes. The extracts
   preserve this property (`.ids` extract keeps `.ids` order).
2. **`step2` position-based load**: `Data[[1]][[n]]` indexes the loaded
   objects by save-order position, not by name.
3. **LRAcluster `names`/`data` length mismatch** (3 names vs 2 matrices) is
   harmless: `names` is only used as a display label for the first two.
4. `step2` compares each tumor patient against all *other* tumor patients
   (the `datB` "control" set is the rest of the cancer cohort).

## Caveats

* Goldens are **machine/R-version bound** (single-thread BLAS, pinned seeds,
  `R 4.3.1`). After an R or key-package (limma/edgeR/blockmodels/SNFtool/
  coxphf) upgrade, re-capture with `capture_golden.R` and re-review.
* The toy fixture (8 x 500) keeps a full run in minutes instead of the
  production ~hours; it does **not** re-validate GO/KEGG annotation coverage
  (the full tables are still used in production runs; the extract exercises
  the identical perl/SBM logic on a smaller, overlap-guaranteed set).
* step1 (GDC download) is out of test scope; the fixtures play its role.
