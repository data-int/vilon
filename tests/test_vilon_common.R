## tests/test_vilon_common.R -- unit tests for the merged pipeline's
## config.txt contract and code-root resolution (merge step 1).
##
## Run:  Rscript tests/test_vilon_common.R
## Exits 0 on success, 1 on the first failure.

test_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE),
                                       value = TRUE)[1])
test_dir <- dirname(normalizePath(test_file))
repo_root <- normalizePath(file.path(test_dir, ".."))

stopifnot(file.exists(file.path(repo_root, "vilon_common.R")))
Sys.setenv(VILON_ROOT = repo_root)
source(file.path(repo_root, "vilon_common.R"))

`%||%` <- function(a, b) if (is.null(a)) b else a

fails <- 0
ok <- function(cond, msg) {
  if (isTRUE(cond)) cat("  ok:", msg, "\n")
  else { cat("FAIL:", msg, "\n"); fails <<- fails + 1 }
}

## --- code root -------------------------------------------------------------
cat("code root\n")
ok(identical(vilon_code_root(), repo_root), "VILON_ROOT resolves to the repo")
ok(file.exists(vilon_tool("genBPGs.pl")), "vilon_tool('genBPGs.pl') exists")
ok(file.exists(vilon_data_file("c2.cp.kegg.v6.0.symbols.ids")),
   "vilon_data_file(kegg ids) exists")
ok(file.exists(vilon_data_file("c5.bp.v6.0.symbols.tsv")),
   "vilon_data_file(go) exists")
ok(file.exists(vilon_literature_file("tcga_cell14_clinRiskRes.txt")),
   "vilon_literature_file(clinRisk) exists")
ok(file.exists(vilon_lra_source()), "vilon_lra_source() exists")

## --- defaults --------------------------------------------------------------
cat("config defaults\n")
d <- vilon_config_defaults()
ok(identical(d$kmin, "2") && identical(d$kmax, "9"), "kmin/kmax = 2/9")
ok(identical(d$pmodel, "1") && identical(d$ppairwise, "0.05"),
   "pmodel/ppairwise = 1/0.05")
ok(identical(d$coxfor, "all") && identical(d$kmfor, "best"),
   "coxfor/kmfor = all/best")
ok(identical(d$snf, "snf") && identical(d$lra, "lra"), "snf/lra toggles on")
ok(identical(d$cores, "8"), "cores = 8")
ok(identical(d$snf.K, "20") && identical(d$snf.alpha, "0.5") &&
   identical(d$snf.T, "10"), "SNF K/alpha/T = 20/0.5/10 (paper/prod value)")
ok(!"clinical" %in% names(d), "clinical is NOT a config key (auto-derived)")

## --- reading: no file -> defaults ------------------------------------------
cat("config reading\n")
tmp <- file.path(tempdir(), "vilon_cfg_test")
dir.create(tmp, showWarnings = FALSE)
setwd(tmp)
on.exit(setwd(repo_root), add = TRUE)

cfg0 <- vilon_read_config("config.txt")      ## absent -> pure defaults
ok(nrow(cfg0) == 1 && all(names(vilon_config_defaults()) %in% names(cfg0)),
   "absent config -> 1-row cfgTable with all default keys")
ok(identical(as.character(cfg0$kmax), "9"), "default kmax = 9")

## --- reading: overrides + comments + unknown key ---------------------------
writeLines(c(
  "## comment line",
  "",
  "kmax\t4",
  "snf.K\t7",
  "bogus.key\t1",
  "pmodel\t0.25"
), file.path(tmp, "config.txt"))
warns <- character()
cfg1 <- withCallingHandlers(
  vilon_read_config("config.txt"),
  warning = function(w) {
    warns <<- c(warns, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
ok(any(grepl("unknown key 'bogus.key'", warns)),
   "unknown key warns and is ignored")
ok(identical(as.character(cfg1$kmax), "4"), "kmax overridden to 4")
ok(identical(as.character(cfg1$snf.K), "7"), "snf.K overridden to 7")
ok(identical(as.character(cfg1$pmodel), "0.25"), "pmodel overridden to 0.25")
ok(identical(as.character(cfg1$ppairwise), "0.05"),
   "unlisted key keeps its default (ppairwise 0.05)")
ok(!"bogus.key" %in% names(cfg1), "unknown key not in cfgTable")

## --- the repo's own config.txt is a valid contract -------------------------
cat("repo config.txt\n")
cfgR <- vilon_read_config(file.path(repo_root, "config.txt"))
ok(identical(as.character(cfgR$kmin), "2") && identical(as.character(cfgR$kmax), "9"),
   "repo config.txt: kmin/kmax 2/9")
ok(identical(as.character(cfgR$snf.K), "20") &&
   identical(as.character(cfgR$snf.alpha), "0.5") &&
   identical(as.character(cfgR$snf.T), "10"),
   "repo config.txt: SNF 20/0.5/10")

## --- choice validation ------------------------------------------------------
cat("choice validation\n")
ok(identical(vilon_check_choice("kmfor", "Best", c("all", "best", "none")), "best"),
   "vilon_check_choice normalizes case")
e <- tryCatch({ vilon_check_choice("kmfor", "nope", c("all", "best", "none")); NULL },
             error = function(e) conditionMessage(e))
ok(grepl("must be one of", e %||% ""), "vilon_check_choice rejects bad value")

cat(if (fails == 0) "\nALL PASS\n" else sprintf("\n%d FAILURE(S)\n", fails))
quit(status = if (fails == 0) 0 else 1)
