##########################
## step1: read data (merged)
##
## Reads the per-patient data-type CSVs and the clinical CSV from the
## input root, auto-derives the cancer type (can) and the data types
## from the file names, and writes the combined and meta rdas to the
## output root.  (Replaces the TCGA2STAT download flow of the standalone
## ViLoN; the merged pipeline works on local CSVs only.)
##
## Usage:
##     Rscript step1_getData.ViLoN.R [inroot] [outroot]
##
##   inroot   -- directory holding the input CSVs and an optional
##                config.txt          [default: .]
##   outroot  -- directory receiving
##                <types>.T.comPatients.<can>.rda and
##                meta.T.comPatients.<can>.rda   [default: .]
##
## Input contract: EVERY *.csv in inroot is named <can>.<type>.csv
## (can = cancer type, e.g. THCA; type = data type, e.g. rnaseq, meth,
## cnvsnp, clinical).  All files must share the same can prefix; a
## type whose name contains "clinical" is the clinical/survival file
## (clinical is auto-derived, not a config key).  Data types whose name
## matches rna-?seq are Voom/TMM-normalized in step2.
##
## CSV layout: the FIRST column holds the feature IDs (gene symbols /
## probes) for data types, or the sample IDs for clinical, and its header
## cell is EMPTY (this step promotes that leading column to row names --
## base R's read.csv/read.table never does this automatically).  All
## remaining columns are one per patient and must be numeric.  The
## clinical file must also carry a "sample" column (it is kept, matching
## the web-server output; if absent, it is synthesized from the leading
## ID column), and empty cells in character columns are normalized to NA.
##
## The code root (tools/, data/, literature/, LRAcluster/) is located via
## VILON_ROOT or the CWD, see vilon_common.R.
##########################

## -- shared preamble: code root + config contract --
source(file.path(Sys.getenv("VILON_ROOT", unset = getwd()), "vilon_common.R"))

args <- commandArgs(trailingOnly = TRUE)
inroot  <- if (length(args) >= 1) args[1] else "."
outroot <- if (length(args) >= 2) args[2] else "."
if (!dir.exists(inroot)) stop("inroot does not exist: ", inroot)
dir.create(outroot, recursive = TRUE, showWarnings = FALSE)

## -- config (fail fast on bad keys before the long steps) --
cfgTable <- vilon_read_config(file.path(inroot, "config.txt"))
ncores <- suppressWarnings(as.numeric(cfgTable$cores))
if (length(ncores) != 1 || is.na(ncores) || ncores < 1)
    stop("config key 'cores' must be a positive number (got '",
         as.character(cfgTable$cores), "')")
vilon_check_choice("coxfor", cfgTable$coxfor, c("all", "best", "none"))
vilon_check_choice("kmfor",  cfgTable$kmfor,  c("all", "best", "none"))
vilon_check_choice("snf",    cfgTable$snf,    c("snf", "none"))
vilon_check_choice("lra",    cfgTable$lra,    c("lra", "none"))
vilon_check_choice("clustfor", cfgTable$clustfor, c("clinical", "full"))
vilon_check_choice("ppmon",    cfgTable$ppmon, c("0", "1"))

## -- collect the input CSVs; auto-derive can and the data types --
files  <- dir(inroot, ignore.case = TRUE, pattern = "*.csv")
if (length(files) == 0)
    stop("No input CSVs found in ", inroot,
         ".  Expected files named <can>.<type>.csv (e.g. THCA.rnaseq.csv).")

tokens <- strsplit(sub("[.]csv$", "", files, ignore.case = TRUE), "[.]")
nTok   <- lengths(tokens)
if (any(nTok < 2))
    stop("Input CSV names must be <can>.<type>.csv; got: ",
         paste(files[nTok < 2], collapse = ", "))

cans  <- vapply(tokens, function(t) t[1],        character(1))
types <- vapply(tokens, function(t) t[length(t)], character(1))

can <- unique(cans)
if (length(can) > 1)
    stop("Input CSVs disagree on cancer type: ",
         paste(sort(can), collapse = ", "),
         ".  All files must share the same <can> prefix.")
can <- can[1]

isClinical <- grepl("clinical", types, ignore.case = TRUE)
if (sum(isClinical) > 1)
    stop("Multiple clinical CSVs: ",
         paste(files[isClinical], collapse = ", "))
dataTypes <- types[!isClinical]
if (length(dataTypes) == 0)
    stop("No data-type CSVs (only clinical).  Expected e.g. THCA.rnaseq.csv.")
if (any(duplicated(dataTypes)))
    stop("Duplicate data types among input CSVs: ",
         paste(sort(unique(dataTypes[duplicated(dataTypes)])), collapse = ", "))

## which data should be Voom-TMM normalized
dataTypesVoom <- ifelse(grepl("rna-?seq", dataTypes, ignore.case = TRUE), 1, 0)
names(dataTypesVoom) <- dataTypes
nData <- 1:length(dataTypes)

cat("Cancer type (auto-derived):", can, "\n")
cat("Data types:", paste(dataTypes, collapse = ", "), "\n")

## -- read the CSVs --
Data <- list()
for (i in seq_along(files)) {
    f <- file.path(inroot, files[i])
    if (isClinical[i]) {
        cat("Reading clinical survival data from", files[i], "\n")
        raw <- tryCatch(
            read.csv(f, stringsAsFactors = FALSE, check.names = FALSE),
            error = function(e)
                stop("Error reading ", files[i], ": ", conditionMessage(e)))
        d <- vilon_promote_rownames(raw)
        ## the leading sample-ID column (empty first header cell) is
        ## MANDATORY: step4 aligns clinical rows to data columns by ROW
        ## NAMES, so a file that keeps default rownames (e.g. a 'sample'
        ## column without a leading ID column, or an ID column with
        ## blanks/duplicates) would slip through here and fail downstream
        ## with a misleading "no clinical row matches" error (O23)
        if (ncol(d) == ncol(raw))
            stop("Clinical CSV ", files[i],
                 " has no usable leading sample-ID column: the first column",
                 " must carry the sample IDs with an empty header cell (no",
                 " blanks or duplicates). A 'sample' column alone is not",
                 " sufficient -- step4 aligns clinical rows to data columns",
                 " by row names.")
        ## the clinical file must carry a 'sample' column (web-server
        ## output keeps it); synthesize from the leading ID column if absent
        if (!"sample" %in% colnames(d))
            d$sample <- rownames(d)
        ## CSVs have no missing-value marker: empty cells come back as "".
        ## Normalize them to NA in character columns (numeric columns are
        ## already parsed to NA by type.convert) so downstream steps see
        ## proper missings.
        chr <- vapply(d, is.character, logical(1))
        if (any(chr))
            d[chr] <- lapply(d[chr], function(v) ifelse(v == "", NA_character_, v))
        Data[["clinicalData"]] <- d
    } else {
        cat("Reading", types[i], "data from", files[i],
            ifelse(dataTypesVoom[types[i]] > 0,
                   "for Voom/TMM normalization", ""), "\n")
        d <- tryCatch(
            vilon_promote_rownames(read.csv(f, stringsAsFactors = FALSE,
                                            check.names = FALSE)),
            error = function(e)
                stop("Error reading ", files[i], ": ", conditionMessage(e)))
        if (!all(vapply(d, is.numeric, logical(1))))
            stop(files[i], ": all columns after the leading ID column must be numeric.")
        Data[[paste0(types[i], "T")]] <- as.matrix(d)
    }
}
cfgTable[["clinical"]] <- isTRUE(sum(isClinical) == 1)

## -- save (same artifact contract as the web-server version, with the
##    auto-derived can in the file names) --
cachefile <- paste0(paste(dataTypes, collapse = "."),
                    ".T.comPatients.", can, ".rda")
metafile  <- paste0("meta.T.comPatients.", can, ".rda")

dataenv <- as.environment(Data)
cat("Saving", file.path(outroot, cachefile), "\n")
save(list = ls(dataenv), file = file.path(outroot, cachefile), envir = dataenv)
rm(dataenv)
cat("Saving", file.path(outroot, metafile), "\n")
save(list = c("nData", "dataTypes", "dataTypesVoom", "cfgTable"),
     file = file.path(outroot, metafile))
cat("Step 1 - read data - done.\n")
