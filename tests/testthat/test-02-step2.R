# ---------------------------------------------------------------------------
# step2 (voom/limma per patient & type) -> .P.rnk files.
# Fully deterministic: golden files must match EXACTLY (text, byte for byte).
# ---------------------------------------------------------------------------

test_that("step2 produces exactly the golden set of .P.rnk files", {
  skip_if(!dir.exists(gdir("step2")),
          "no step2 golden yet (run: Rscript tests/capture_golden.R)")
  cd   <- ensure_a("step2")
  norm <- file.path(cd, "tmp", "THCA", "intermediate_files", "normalized")

  a <- sort(list.files(norm, pattern = "\\.P\\.rnk$", full.names = FALSE))
  b <- sort(list.files(gdir("step2"), pattern = "\\.P\\.rnk$", full.names = FALSE))
  expect_identical(a, b, label = "step2 .P.rnk file set")
  # 8 patients x 3 types
  expect_length(a, 24)
})

test_that("step2 .P.rnk contents match the golden exactly", {
  skip_if(!dir.exists(gdir("step2")),
          "no step2 golden yet (run: Rscript tests/capture_golden.R)")
  cd   <- ensure_a("step2")
  norm <- file.path(cd, "tmp", "THCA", "intermediate_files", "normalized")
  a <- sort(list.files(norm, pattern = "\\.P\\.rnk$", full.names = FALSE))
  for (f in a)
    expect_text_file_equal(file.path(norm, f), file.path(gdir("step2"), f))
})

test_that("step2 .P.rnk files are well-formed (ID + P, ranked desc, P in [0,1])", {
  skip_if(!dir.exists(gdir("step2")),
          "no step2 golden yet (run: Rscript tests/capture_golden.R)")
  cd   <- ensure_a("step2")
  norm <- file.path(cd, "tmp", "THCA", "intermediate_files", "normalized")
  a <- sort(list.files(norm, pattern = "\\.P\\.rnk$", full.names = FALSE))
  for (f in a) {
    d <- read.delim(file.path(norm, f), header = FALSE,
                    col.names = c("ID", "P"), stringsAsFactors = FALSE)
    expect_equal(nrow(d), 500, label = f)
    expect_true(all(d$P >= 0 & d$P <= 1), label = f)
    expect_true(all(diff(d$P) <= 0), label = paste0("ranked desc: ", f))
    # filename encodes type + method:  THCA.<type>.<method>.1t_nt.<patient>.prior01.P.rnk
    expect_match(f, "^THCA\\.(rnaseq|meth|cnvsnp)\\.(limmaTMMVoom|scaleLimma)\\.1t_nt\\..*\\.prior01\\.P\\.rnk$")
  }
  # rnaseq is the only voom-TMM type (dataTypesVoom <- c(1,0,0))
  expect_equal(length(grep("limmaTMMVoom", a)), 8)
  expect_equal(length(grep("scaleLimma", a)), 16)
})
