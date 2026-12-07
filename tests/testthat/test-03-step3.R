# ---------------------------------------------------------------------------
# step3 (.P.rnk + GO/KEGG tables -> .bpg via tools/genBPGs.pl).
# Pure Perl, fully deterministic: golden files must match EXACTLY.
# The harness invokes the exact shell command of the snakemake rule; a second
# test checks the snakemake wiring (INFILES glob) picks up all .rnk inputs.
# ---------------------------------------------------------------------------

test_that("step3 produces exactly the golden set of .bpg files", {
  skip_if(!dir.exists(gdir("step3")),
          "no step3 golden yet (run: Rscript tests/capture_golden.R)")
  cd   <- ensure_a("step3")
  bpgs <- file.path(cd, "bpgs")

  a <- sort(list.files(bpgs, pattern = "\\.bpg$", full.names = FALSE))
  b <- sort(list.files(gdir("step3"), pattern = "\\.bpg$", full.names = FALSE))
  expect_identical(a, b, label = "step3 .bpg file set")
  expect_length(a, 24)
})

test_that("step3 .bpg contents match the golden exactly", {
  skip_if(!dir.exists(gdir("step3")),
          "no step3 golden yet (run: Rscript tests/capture_golden.R)")
  cd   <- ensure_a("step3")
  bpgs <- file.path(cd, "bpgs")
  a <- sort(list.files(bpgs, pattern = "\\.bpg$", full.names = FALSE))
  for (f in a)
    expect_text_file_equal(file.path(bpgs, f), file.path(gdir("step3"), f))
})

test_that("step3 .bpg shape matches the annotation extracts (GO x pathway)", {
  skip_if(!dir.exists(gdir("step3")),
          "no step3 golden yet (run: Rscript tests/capture_golden.R)")
  cd   <- ensure_a("step3")
  bpgs <- file.path(cd, "bpgs")
  n_go  <- length(readLines(file.path(REPO, "tests", "fixtures", "go_extract.tsv"),
                            warn = FALSE))
  n_kea <- length(readLines(file.path(REPO, "tests", "fixtures", "kegg_extract.tsv"),
                            warn = FALSE))
  f <- list.files(bpgs, pattern = "\\.bpg$", full.names = FALSE)[1]
  d <- read.delim(file.path(bpgs, f), header = FALSE, stringsAsFactors = FALSE,
                  check.names = FALSE)
  expect_equal(nrow(d), n_go,  label = "rows = #GO terms")
  expect_equal(ncol(d), n_kea, label = "cols = #pathways")
  # entries are non-negative scalars
  expect_true(all(sapply(d, function(x) all(is.numeric(as.numeric(x)) &
                                             as.numeric(x) >= 0))))
})

test_that("snakemake wiring of step3 would pick up all .rnk inputs", {
  skip_if(!nzchar(Sys.which("python3")), "python3 not available")
  cd <- ensure_a("step3")
  # The workflow resolves INFILES relative to the CWD (INDIR='normalized/'),
  # so execute it from the working root (the case dir), where the .rnk
  # inputs live, with the workflow file visible there (as in production,
  # where it sits next to the working root's inputs).
  ifdir <- cd
  file.copy(file.path(REPO, "step3_genBPGs.ViLoN.py"), ifdir, overwrite = TRUE)
  py <- "exec(open('step3_genBPGs.ViLoN.py').read().split('### TRIGGER ###')[0]); print(len(INFILES))"
  outf <- file.path(ifdir, "infiles.count")
  cmd <- paste0("python3 -c ", shq(py), " > ", shq(outf))
  run_cmd(ifdir, cmd, extra_env = vilon_ver_env(REPO))
  out <- readLines(outf, warn = FALSE)
  n_rnk <- length(list.files(file.path(ifdir, "normalized"),
                             pattern = "\\.P\\.rnk$"))
  expect_equal(trimws(paste(out, collapse = "")), as.character(n_rnk),
               label = "INFILES count == #.rnk files")
})
