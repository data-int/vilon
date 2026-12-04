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
  bpgs <- file.path(cd, "tmp", "THCA", "intermediate_files", "bpgs")

  a <- sort(list.files(bpgs, pattern = "\\.bpg$", full.names = FALSE))
  b <- sort(list.files(gdir("step3"), pattern = "\\.bpg$", full.names = FALSE))
  expect_identical(a, b, label = "step3 .bpg file set")
  expect_length(a, 24)
})

test_that("step3 .bpg contents match the golden exactly", {
  skip_if(!dir.exists(gdir("step3")),
          "no step3 golden yet (run: Rscript tests/capture_golden.R)")
  cd   <- ensure_a("step3")
  bpgs <- file.path(cd, "tmp", "THCA", "intermediate_files", "bpgs")
  a <- sort(list.files(bpgs, pattern = "\\.bpg$", full.names = FALSE))
  for (f in a)
    expect_text_file_equal(file.path(bpgs, f), file.path(gdir("step3"), f))
})

test_that("step3 .bpg shape matches the annotation extracts (GO x pathway)", {
  skip_if(!dir.exists(gdir("step3")),
          "no step3 golden yet (run: Rscript tests/capture_golden.R)")
  cd   <- ensure_a("step3")
  bpgs <- file.path(cd, "tmp", "THCA", "intermediate_files", "bpgs")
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
  # make the workflow file visible from the case dir (as in production)
  file.copy(file.path(REPO, "step3_genBPGs.ViLoN.py"), cd, overwrite = TRUE)
  cmd <- paste0(
    "python3 -c \",
    \"exec(open('step3_genBPGs.ViLoN.py').read().split('### TRIGGER ###')[0])\",
    \"print(len(INFILES))\")
  out <- system(paste0("cd ", shq(cd), " && ", cmd),
                env = vilon_env(), wait = TRUE, stdout = TRUE)
  n_rnk <- length(list.files(file.path(cd, "tmp", "THCA",
                                       "intermediate_files", "normalized"),
                             pattern = "\\.P\\.rnk$"))
  expect_equal(trimws(paste(out, collapse = "")), as.character(n_rnk),
               label = "INFILES count == #.rnk files")
})
