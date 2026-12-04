## tests/test_step2_normData.R -- end-to-end test for the merged step2
## (DE ranked lists, meta-driven, name-based indexing).  Merge step 3.
##
##   A. synthetic 6-patient, 2-type run: real step1 -> real step2 via
##      CLI arguments (outroot != CWD); artifact contract:
##        <can>.<type>.<method>.<patient>.prior01.P.rnk   (NO 1t_nt.)
##   B. equivalence: real step1+step2 on the 8-patient fixture vs the
##      frozen MAIN step2 reference artifacts (the memoized harness run
##      run/tiny/main) -- same (ID -> P) per patient/type, tol 1e-6
##   C. failure modes (no meta / two metas / missing outroot)
##
## Run:  Rscript tests/test_step2_normData.R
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

## the child Rscript inherits VILON_ROOT from this process
Sys.setenv(VILON_ROOT = repo_root)

## run a step script; `wd` sets the child's CWD; returns status + output
run_step <- function(script, arglist = character(0), wd = NULL) {
  cmd <- if (is.null(wd)) "Rscript"
         else paste0("cd ", shQuote(wd), " && Rscript")
  cmd <- paste0(cmd, " ", shQuote(file.path(repo_root, script)))
  for (a in arglist) cmd <- paste0(cmd, " ", shQuote(a))
  tf <- tempfile("vilon_step2_")
  status <- system(paste0(cmd, " > ", shQuote(tf), " 2>&1"))
  out <- if (file.exists(tf)) readLines(tf, warn = FALSE) else character(0)
  unlink(tf)
  list(status = as.integer(status), out = out)
}

base <- file.path(tempdir(), "vilon_step2_test")
unlink(base, recursive = TRUE)
dir.create(base, recursive = TRUE)

## ------------------------------------------------------------------
cat("A. synthetic end-to-end (6 patients, 2 types, outroot != CWD)\n")
set.seed(1)
nP <- 6
pats <- sprintf("TC%02d", seq_len(nP))
nG <- 50; nC <- 40
genes <- sprintf("G%03d", seq_len(nG))
cprobes <- sprintf("P%03d", seq_len(nC))
## rnaseq: raw counts with a real patient-wise signal (TC01 vs rest)
rnaseq <- matrix(rpois(nG * nP, 50), nrow = nG,
                 dimnames = list(genes, pats))
rnaseq[, 1] <- rnaseq[, 1] * 4
## cnvsnp: log2 scale around 0
cnvsnp <- matrix(round(rnorm(nC * nP), 3), nrow = nC,
                 dimnames = list(cprobes, pats))
cl <- data.frame(sample = pats,
                 time   = c(12, 25, 30, 41, 55, 60),
                 event  = c(1, 1, 0, 1, 0, 1),
                 row.names = pats, stringsAsFactors = FALSE)

inA <- file.path(base, "inA"); outA <- file.path(base, "outA")
dir.create(inA); dir.create(outA)
write.csv(as.data.frame(rnaseq), file.path(inA, "THCA.rnaseq.csv"),
          row.names = TRUE)
write.csv(as.data.frame(cnvsnp), file.path(inA, "THCA.cnvsnp.csv"),
          row.names = TRUE)
write.csv(cl, file.path(inA, "THCA.clinical.csv"), row.names = TRUE)

r1 <- run_step("step1_getData.ViLoN.R", c(inA, outA))
ok(r1$status == 0, paste("step1 exit 0 (", paste(tail(r1$out, 1),
   collapse = " "), ")"))
## step2 with an EXPLICIT outroot, from a different CWD
r2 <- run_step("step2_normData.ViLoN.R", outA, wd = base)
ok(r2$status == 0, paste("step2 exit 0 (", paste(tail(r2$out, 1),
   collapse = " "), ")"))

normA <- file.path(outA, "normalized")
got <- sort(list.files(normA, pattern = "\\.P\\.rnk$",
                       full.names = FALSE))
want <- sort(c(sprintf("THCA.rnaseq.limmaTMMVoom.%s.prior01.P.rnk", pats),
               sprintf("THCA.cnvsnp.scaleLimma.%s.prior01.P.rnk", pats)))
ok(identical(got, want),
   paste("exactly the 12 expected rnk files, no '1t_nt.' token"))
ok(!any(grepl("1t_nt", got)), "no file name carries the 1t_nt. token")

chk_file <- function(f, nfeat, feats) {
  d <- read.table(file.path(normA, f), header = FALSE,
                  col.names = c("ID", "P"), stringsAsFactors = FALSE)
  identical(sort(d$ID), sort(feats)) &&
    nrow(d) == nfeat &&
    all(d$P > 0 & d$P <= 1) &&
    !any(is.na(d$P)) &&
    all(diff(d$P) <= 1e-12)  # ranked: non-increasing P
}
ok(all(vapply(got[grepl("rnaseq", got)],
              function(f) chk_file(f, nG, genes), logical(1))),
   "rnaseq lists: feature set, P in (0,1], ranked non-increasing")
ok(all(vapply(got[grepl("cnvsnp", got)],
              function(f) chk_file(f, nC, cprobes), logical(1))),
   "cnvsnp lists: feature set, P in (0,1], ranked non-increasing")
p1 <- read.table(file.path(normA, want[1]), header = FALSE,
                 col.names = c("ID", "P"))
p2 <- read.table(file.path(normA, want[2]), header = FALSE,
                 col.names = c("ID", "P"))
ok(any(abs(p1$P - p2$P) > 1e-6), "lists differ across patients (DE ran)")

## ------------------------------------------------------------------
cat("B. equivalence vs frozen main (8-patient fixture)\n")
fx <- new.env()
load(file.path(repo_root, "tests", "fixtures", "thca_toy_8x500.rda"),
     envir = fx)
ref_dir <- file.path(repo_root, "tests", "compare", "run", "tiny", "main",
                     "tmp", "THCA", "intermediate_files", "normalized")
ok(dir.exists(ref_dir) && length(list.files(ref_dir)) == 24,
   "frozen-main reference rnk files present (run/tiny/main)")

inB <- file.path(base, "inB"); outB <- file.path(base, "outB")
dir.create(inB); dir.create(outB)
for (t in c("rnaseq", "meth", "cnvsnp"))
  write.csv(as.data.frame(get(paste0(t, "T"), envir = fx)),
            file.path(inB, paste0("THCA.", t, ".csv")), row.names = TRUE)
cl8 <- fx$clinicalData
write.csv(data.frame(sample = rownames(cl8),
                     as.data.frame(cl8, stringsAsFactors = FALSE),
                     row.names = rownames(cl8), check.names = FALSE),
          file.path(inB, "THCA.clinical.csv"))

r1 <- run_step("step1_getData.ViLoN.R", c(inB, outB))
ok(r1$status == 0, "fixture step1 exit 0")
r2 <- run_step("step2_normData.ViLoN.R", outB, wd = base)
ok(r2$status == 0, "fixture step2 exit 0 (24 DE runs)")

ref <- list.files(ref_dir, pattern = "\\.P\\.rnk$", full.names = FALSE)
merged <- list.files(file.path(outB, "normalized"),
                     pattern = "\\.P\\.rnk$", full.names = FALSE)
## canonical key: type|method|patient (1t_nt. token dropped, patient
## dots preserved)
keyB <- function(f) {
  toks <- strsplit(sub("\\.prior01\\.P\\.rnk$", "",
                       sub("^THCA[.]", "", f)), "[.]")[[1]]
  toks <- toks[toks != "1t_nt"]
  paste(toks[1], toks[2], paste(toks[-(1:2)], collapse = "."),
        sep = "|")
}
kr <- sort(unname(vapply(ref, keyB, character(1))))
km <- sort(unname(vapply(merged, keyB, character(1))))
ok(identical(km, kr),
   paste("same 24 (type|method|patient) keys as frozen main:",
         paste(head(kr, 2), collapse = ", "), "..."))

tol <- 1e-6
maxdiff <- 0; ncomp <- 0
for (f in ref) {
  k <- keyB(f)
  m <- merged[vapply(merged, keyB, character(1)) == k]
  if (length(m) != 1) { ok(FALSE, "missing merged twin for ", k); next }
  a <- read.table(file.path(ref_dir, f), header = FALSE,
                  col.names = c("ID", "P"))
  b <- read.table(file.path(outB, "normalized", m), header = FALSE,
                  col.names = c("ID", "P"))
  if (!identical(sort(a$ID), sort(b$ID))) {
    ok(FALSE, "feature sets differ for ", k); next
  }
  o <- match(a$ID, b$ID)
  maxdiff <- max(maxdiff, max(abs(a$P - b$P[o])))
  ncomp <- ncomp + 1
}
ok(ncomp == 24, "all 24 reference lists have a merged twin")
ok(maxdiff <= tol,
   paste0("P values equal to frozen main (max |diff| = ",
          format(maxdiff, digits = 3), ")"))

## ------------------------------------------------------------------
cat("C. failure modes\n")
e1 <- file.path(base, "empty"); dir.create(e1)
r <- run_step("step2_normData.ViLoN.R", e1, wd = base)
ok(r$status != 0 && any(grepl("meta[.]T[.]comPatients", r$out)),
   "no meta rda -> non-zero exit with a useful message")

e2 <- file.path(base, "twometas"); dir.create(e2)
dummy <- 1
save(dummy, file = file.path(e2, "meta.T.comPatients.AAAA.rda"))
save(dummy, file = file.path(e2, "meta.T.comPatients.BBBB.rda"))
r <- run_step("step2_normData.ViLoN.R", e2, wd = base)
ok(r$status != 0 && any(grepl("exactly one", r$out)),
   "two meta rdas -> non-zero exit (one analysis per working dir)")

r <- run_step("step2_normData.ViLoN.R", file.path(base, "nope"), wd = base)
ok(r$status != 0, "missing outroot -> non-zero exit")

## ------------------------------------------------------------------
cat(if (fails) sprintf("\n%d FAILURE(S)\n", fails) else "\nALL PASS\n")
quit(status = if (fails) 1L else 0L)
