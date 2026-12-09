## tests/test_step1_readData.R -- end-to-end test for the merged step1
## (CSV reader, auto-derived can, inroot/outroot).  Merge step 2.
##
## Builds scratch input dirs from the 24-patient fixture, runs the real
## step1_getData.ViLoN.R, and checks the artifact contract:
##   <types>.T.comPatients.<can>.rda  (objects <type>T + clinicalData)
##   meta.T.comPatients.<can>.rda     (nData, dataTypes, dataTypesVoom,
##                                     cfgTable incl. auto clinical)
## plus the failure modes (missing/bare/mismatched names, bad config).
##
## Run:  Rscript tests/test_step1_readData.R
## Exits 0 on success, 1 on the first failure.

test_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE),
                                      value = TRUE)[1])
test_dir <- dirname(normalizePath(test_file))
repo_root <- normalizePath(file.path(test_dir, ".."))

fails <- 0
ok <- function(cond, msg) {
  if (isTRUE(cond)) cat("  ok:", msg, "\n")
  else { cat("FAIL:", msg, "\n"); fails <<- fails + 1 }
}

fx <- new.env()
load(file.path(repo_root, "tests", "fixtures", "thca_toy_24.rda"),
     envir = fx)

base <- file.path(tempdir(), "vilon_step1_test")
unlink(base, recursive = TRUE)
dir.create(base, recursive = TRUE)

## write the fixture out as <can>.<type>.csv inputs (dash barcodes kept:
## the merged step1 is a faithful reader; the O7 fix is in step4)
mk_inputs <- function(d, can = "THCA", types = c("rnaseq", "meth", "cnvsnp"),
                      clinical = TRUE) {
  dir.create(d, showWarnings = FALSE)
  for (t in types)
    write.csv(as.data.frame(get(paste0(t, "T"), envir = fx)),
              file.path(d, paste0(can, ".", t, ".csv")), row.names = TRUE)
  if (clinical) {
    cl <- fx$clinicalData
    write.csv(data.frame(sample = rownames(cl),
                         as.data.frame(cl, stringsAsFactors = FALSE),
                         row.names = rownames(cl), check.names = FALSE),
              file.path(d, paste0(can, ".clinical.csv")))
  }
}

## the child Rscript inherits VILON_ROOT from this process
Sys.setenv(VILON_ROOT = repo_root)

## run the real step1; `wd` sets the child's CWD (the flat-model test
## relies on it: no args -> inroot = outroot = CWD)
run_step1 <- function(arglist = character(0), wd = NULL) {
  cmd <- if (is.null(wd)) "Rscript"
         else paste0("cd ", shQuote(wd), " && Rscript")
  cmd <- paste0(cmd, " ", shQuote(file.path(repo_root, "step1_getData.ViLoN.R")))
  for (a in arglist) cmd <- paste0(cmd, " ", shQuote(a))
  tf <- tempfile("vilon_step1_")
  status <- system(paste0(cmd, " > ", shQuote(tf), " 2>&1"))
  out <- if (file.exists(tf)) readLines(tf, warn = FALSE) else character(0)
  unlink(tf)
  list(status = as.integer(status), out = out)
}

## ------------------------------------------------------------------
cat("happy path (inroot != outroot, no config.txt -> defaults)\n")
in1 <- file.path(base, "in1"); out1 <- file.path(base, "out1")
mk_inputs(in1)
r <- run_step1(c(in1, out1))
ok(r$status == 0, paste("exit 0 (stdout: ",
   paste(tail(r$out, 1), collapse = " "), ")"))
ok(any(grepl("Cancer type \\(auto-derived\\): THCA", r$out)),
   "can auto-derived from the CSV names")

combined <- "cnvsnp.meth.rnaseq.T.comPatients.THCA.rda"  ## dir() order
ok(file.exists(file.path(out1, combined)), "combined rda written to outroot")
ok(file.exists(file.path(out1, "meta.T.comPatients.THCA.rda")),
   "meta rda written to outroot")
ok(!file.exists(file.path(in1, combined)), "nothing written to inroot")

ce <- new.env()
load(file.path(out1, combined), envir = ce)
ok(identical(sort(ls(ce)),
             sort(c("rnaseqT", "methT", "cnvsnpT", "clinicalData"))),
   "combined rda objects")
for (t in c("rnaseq", "meth", "cnvsnp")) {
  a <- get(paste0(t, "T"), envir = ce)
  b <- get(paste0(t, "T"), envir = fx)
  ok(is.matrix(a) &&
     identical(rownames(a), rownames(b)) &&
     isTRUE(all.equal(a, b)),
     paste(t, "round-trips through CSV (matrix, rownames, values)"))
}
cl <- ce$clinicalData
ok(is.data.frame(cl) && identical(colnames(cl)[1], "sample") &&
   identical(as.character(cl$sample), rownames(fx$clinicalData)),
   "clinicalData is a data.frame with leading sample column")
ok(identical(colnames(cl)[-1], colnames(fx$clinicalData)),
   "clinical column names preserved (incl. spaced names)")
## the CSV round-trip may change types (the fixture's clinical is a
## character matrix; read.csv parses "74" -> 74); compare values as
## characters, cell by cell
flat <- function(x) unlist(lapply(as.data.frame(x), as.character),
                            use.names = FALSE)
ok(identical(flat(cl[, -1, drop = FALSE]), flat(fx$clinicalData)),
   "clinical values round-trip (NA kept as NA)")

me <- new.env()
load(file.path(out1, "meta.T.comPatients.THCA.rda"), envir = me)
ok(identical(me$dataTypes, c("cnvsnp", "meth", "rnaseq")),
   "dataTypes auto-derived, dir() order")
ok(identical(me$nData, 1:3), "nData = 1:3")
ok(identical(as.integer(me$dataTypesVoom), c(0L, 0L, 1L)) &&
   identical(names(me$dataTypesVoom), c("cnvsnp", "meth", "rnaseq")),
   "dataTypesVoom marks rnaseq")
ok(nrow(me$cfgTable) == 1 &&
   length(names(me$cfgTable)) == 17 && "clinical" %in% names(me$cfgTable),
   "cfgTable is a 1-row frame with the 16 keys + clinical")
ok(identical(as.character(me$cfgTable$kmax), "9") &&
   identical(as.character(me$cfgTable$snf.K), "20"),
   "defaults apply when config.txt is absent")
ok(identical(me$cfgTable$clinical, TRUE), "clinical auto-TRUE in meta")

## ------------------------------------------------------------------
cat("config.txt overrides + unknown key\n")
in2 <- file.path(base, "in2"); out2 <- file.path(base, "out2")
mk_inputs(in2)
writeLines(c("kmax\t4", "snf.K\t7", "bogus.key\t1"),
           file.path(in2, "config.txt"))
r <- run_step1(c(in2, out2))
ok(r$status == 0, "exit 0 with an unknown key (warns, continues)")
ok(any(grepl("unknown key 'bogus.key'", r$out)), "unknown key warned")
me2 <- new.env()
load(file.path(out2, "meta.T.comPatients.THCA.rda"), envir = me2)
ok(identical(as.character(me2$cfgTable$kmax), "4") &&
   identical(as.character(me2$cfgTable$snf.K), "7"),
   "overrides land in the meta cfgTable")

## ------------------------------------------------------------------
cat("default invocation (no args, run from inroot)\n")
in3 <- file.path(base, "in3")
mk_inputs(in3)
r <- run_step1(character(0), wd = in3)
ok(r$status == 0, "exit 0 with no arguments")
ok(file.exists(file.path(in3, "meta.T.comPatients.THCA.rda")),
   "flat model: outputs land in the CWD (inroot)")

## ------------------------------------------------------------------
cat("unquoted input format (empty leading header cell, no quoting)\n")
in4 <- file.path(base, "in4"); out4 <- file.path(base, "out4")
dir.create(in4, showWarnings = FALSE)
for (t in c("rnaseq", "meth", "cnvsnp"))
  write.csv(as.data.frame(get(paste0(t, "T"), envir = fx)),
            file.path(in4, paste0("THCA.", t, ".csv")),
            row.names = TRUE, quote = FALSE)
cl <- fx$clinicalData
write.csv(data.frame(sample = rownames(cl),
                     as.data.frame(cl, stringsAsFactors = FALSE),
                     row.names = rownames(cl), check.names = FALSE),
          file.path(in4, "THCA.clinical.csv"), quote = FALSE)
r <- run_step1(c(in4, out4))
ok(r$status == 0, "unquoted CSVs: exit 0")
ce4 <- new.env()
load(file.path(out4, combined), envir = ce4)
ok(isTRUE(all.equal(ce4$rnaseqT, fx$rnaseqT)) &&
   identical(colnames(ce4$clinicalData)[1], "sample"),
   "unquoted format gives identical matrices + clinical sample column")

## ------------------------------------------------------------------
cat("failure modes\n")
inE1 <- file.path(base, "e1"); dir.create(inE1, showWarnings = FALSE)
r <- run_step1(inE1)
ok(r$status != 0 && any(grepl("No input CSVs found", r$out)),
   "no CSVs -> error")

inE2 <- file.path(base, "e2")
mk_inputs(inE2, types = "rnaseq", clinical = FALSE)
file.rename(file.path(inE2, "THCA.rnaseq.csv"),
            file.path(inE2, "rnaseq.csv"))
r <- run_step1(inE2)
ok(r$status != 0 && any(grepl("must be <can>\\.<type>\\.csv", r$out)),
   "bare type name (no can) -> error")

inE3 <- file.path(base, "e3")
mk_inputs(inE3, types = c("rnaseq", "meth"), clinical = FALSE)
file.rename(file.path(inE3, "THCA.meth.csv"),
            file.path(inE3, "BRCA.meth.csv"))
r <- run_step1(inE3)
ok(r$status != 0 && any(grepl("disagree on cancer type", r$out)),
   "mismatched can across files -> error")

inE4 <- file.path(base, "e4")
mk_inputs(inE4, types = "cnvsnp", clinical = FALSE)
writeLines("coxfor\tbestest", file.path(inE4, "config.txt"))
r <- run_step1(inE4)
ok(r$status != 0 && any(grepl("config key 'coxfor' must be one of", r$out)),
   "bad coxfor value -> fail fast")

inE5 <- file.path(base, "e5")
mk_inputs(inE5, types = "cnvsnp", clinical = FALSE)
writeLines("cores\tzero", file.path(inE5, "config.txt"))
r <- run_step1(inE5)
ok(r$status != 0 && any(grepl("config key 'cores' must be a positive",
                              r$out)),
   "non-numeric cores -> fail fast")

## O23: a clinical CSV with a 'sample' column but NO leading ID column
## (named first header cell) used to be accepted with default rownames
## "1..N", which then failed in step4's align_clinical with a misleading
## "no clinical row matches" error; step1 must now reject it up front
inE6 <- file.path(base, "e6")
mk_inputs(inE6, types = "cnvsnp", clinical = FALSE)
clE6 <- as.data.frame(fx$clinicalData, stringsAsFactors = FALSE)
## row.names=FALSE is the POINT: the first (named) column is 'sample',
## there is no leading ID column with an empty header cell
write.csv(data.frame(sample = rownames(clE6), clE6, check.names = FALSE),
          file.path(inE6, "THCA.clinical.csv"), row.names = FALSE)
r <- run_step1(inE6)
ok(r$status != 0 && any(grepl("no usable leading sample-ID column", r$out)),
   "clinical with 'sample' column but no leading ID column -> error")

cat(if (fails == 0) "\nALL PASS\n" else
    sprintf("\n%d FAILURE(S)\n", fails))
quit(status = if (fails == 0) 0 else 1)
