# ---------------------------------------------------------------------------
# ViLoN compare harness -- snapshot a source version into versions/<name>/
#
#   Usage:  Rscript tests/compare/make_snapshots.R <name> <source-dir>
#
# Copies the frozen set of pipeline scripts from <source-dir> into
# tests/compare/versions/<name>/ and writes a manifest (file list + md5 +
# source git state).  Snapshots make the cross-version comparison stable:
# later edits to either source repo cannot silently change what is compared.
#
#   make_snapshots.R main    <standalone repo working tree>
#   make_snapshots.R online  <web-server repo working tree>
# ---------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: make_snapshots.R <name> <source-dir>")
name <- args[1]; src <- args[2]
stopifnot(dir.exists(src))

here <- dirname(normalizePath(sub("^--file=", "",
           grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
out <- file.path(here, "versions", name)
unlink(out, recursive = TRUE)
dir.create(out, recursive = TRUE)

# frozen set: everything the compare runners need (no data/ -- the case dirs
# provide annotation extracts; no step1 -- fixtures play that role)
files <- c(
  "step2_normData.ViLoN.R",
  "step3_genBPGs.ViLoN.py",
  "step4_ViLoN.R",
  "step4_SNF.R",
  "step5_genFigs.R",
  file.path("LRAcluster", "step4_LRAcluster.R"),
  paste("LRAcluster/R", list.files(file.path(src, "LRAcluster", "R"),
                                   pattern = "\\.R$"), sep = "/"),
  file.path("tools", "genBPGs.pl"),
  file.path("literature", "tcga_cell14_clinRiskRes.txt")
)
# version extras (reference copies; not executed by the compare runners)
extras <- list.files(src, pattern = "^(config\\.txt|new\\.step1_.*\\.R|orig\\..*\\.R)$",
                     full.names = FALSE)
missing <- files[!file.exists(file.path(src, files))]
if (length(missing)) stop("missing in source ", src, ":\n  ",
                          paste(missing, collapse = "\n  "))
for (f in files) {
  dest <- file.path(out, f)
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  file.copy(file.path(src, f), dest, overwrite = TRUE)
}
for (f in extras) file.copy(file.path(src, f), file.path(out, f), overwrite = TRUE)

# --- manifest ---------------------------------------------------------------
git <- tryCatch(
  system2("git", c("-C", src, "log", "-1", "--format=%H%x20%cs%x20%s"),
          stdout = TRUE, stderr = TRUE),
  error = function(e) character(), warning = function(w) character())
gitstat <- tryCatch(
  system2("git", c("-C", src, "status", "--porcelain"),
          stdout = TRUE, stderr = TRUE),
  error = function(e) character(), warning = function(w) character())
out <- normalizePath(out)
snap.files <- list.files(out, recursive = TRUE, full.names = TRUE)
md5 <- vapply(snap.files, function(f) as.character(tools::md5sum(f)),
              character(1))
names(md5) <- sub(paste0(out, "/"), "", snap.files, fixed = TRUE)
writeLines(c(
  paste0("name=", name),
  paste0("source=", normalizePath(src)),
  paste0("git_head=", paste(git, collapse = " | ")),
  paste0("git_dirty_lines=", length(gitstat)),
  paste0("captured=", format(Sys.time(), "%Y-%m-%dT%H:%M:%OS")),
  "",
  "# md5  file",
  paste(unname(md5), names(md5))
), file.path(out, "manifest.txt"))

cat("snapshot", name, "written to", out, "(",
    length(list.files(out, recursive = TRUE)), "files )\n")
cat("git:", git[1], "\n")
if (length(gitstat)) {
  cat("NOTE: source has uncommitted changes:", length(gitstat), "lines, e.g.\n")
  cat(paste0("  ", gitstat[seq_len(min(5, length(gitstat)))], "\n"), sep = "")
}
