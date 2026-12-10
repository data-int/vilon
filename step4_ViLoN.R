##########################
## step4: ViLoN stratification (merged)
##
## ViLoN: per-patient pathway-network clustering (SBM on the bpg
## co-occurrence of KEGG pathways), VI comparison of the community
## structures, integration over all data types, patient-patient SBM
## clustering for every k in the configured range, and Firth cox
## survival tests of the groups.
##
## Artifacts (in the working root):
##     results/integrated_stratification_ViLoN.<k>.clusters.csv
##     vilon.clusters.<k>.Rda          (clustered clinical data for
##                                       step5's KM curves; clinical only)
##     <can>_<dataTypes>-int.ViLoN.Rda  (stats table; clinical only)
##
## Usage:
##     Rscript step4_ViLoN.R
##
##   Run FROM the working root (the directory holding the single
##   meta.T.comPatients.<can>.rda, the combined rda, bpgs/ and data/).
##   Nothing is hard-coded: the cancer type, the data types, the
##   clustering range (kmin/kmax, clamped to min(kmax, n-1)), the
##   significance thresholds (pmodel/ppairwise), the coxfor toggle and
##   the core count all come from the step1 meta rda.  Clinical data is
##   optional: without it the stratification still runs (cluster CSVs),
##   but no KM rdas / stats table are written.
##
##   clustfor selects the patients entering the de-novo network:
##   clinical (default) = the pre-filtered clinical subset (the frozen
##   behavior; bit-identical on cohorts with complete clinical data),
##   full = every data patient (de-novo clustering of the whole cohort;
##   the survival analysis is then restricted to the clustered patients
##   with usable survival data, and an explicit NOTE is printed).
##
##   ppmon (config, default 0 = the frozen behavior): 1 prints a
##   start/done line per patient (live with stdbuf -o0 -e0) and writes a
##   per-patient checkpoint as each patient completes (results/
##   ppClust_<type>/<stem>.pp.rds).  A later run reuses the valid
##   checkpoints instead of recomputing (resume: a dead worker or a crash
##   loses only the in-flight patients; a clinical-data-only change
##   re-runs only the survival tail).  The per-patient loop also dispatches
##   dynamically (a freed core takes the next pending patient; the
##   per-patient results are scheduling-independent, so only the wall time
##   changes).  Dead worker slots are dropped with a NOTE instead of
##   poisoning the VI stage.
##
##   VILON_STEP4_INTERIM=1 (requires ppmon 1): READ-ONLY interim analysis
##   on the completed checkpoints -- stages 2-3 (VI, patient-patient SBM,
##   coxphf) on the finished subset, every output under results/interim/
##   with an INTERIM stats label.  It computes no per-patient work, caps
##   the worker count at 8, and can run alongside the main run.
##
##   The code root is located via VILON_ROOT or the CWD, see
##   vilon_common.R.
##########################

### load essential packages ###
library(igraph)                # for graph preprocessing, vi, etc.
library(blockmodels)           # for SBM methods (instead of Wmixnet; same author)

## -- shared preamble: code root + config contract --
source(file.path(Sys.getenv("VILON_ROOT", unset = getwd()), "vilon_common.R"))

## -- find the step1 meta (one analysis per working dir) --
metas <- dir(".", pattern = "^meta[.]T[.]comPatients[.][^.]+[.]rda$")
if (length(metas) != 1)
    stop("Expected exactly one meta.T.comPatients.*.rda in the working dir ",
         "(found ", length(metas), ")")
metafile <- metas[1]
can <- sub("^meta[.]T[.]comPatients[.]", "", sub("[.]rda$", "", metas[1]))
cat("Loading", metafile, "\n")
load(metafile) ## cfgTable, dataTypes, nData, dataTypesVoom

cachefile <- paste0(paste(dataTypes, collapse = "."),
                    ".T.comPatients.", can, ".rda")
if (!file.exists(cachefile))
    stop("Combined data file not found: ", cachefile)
cat("Loading", cachefile, "\n")
Data <- mget(load(cachefile))

## -- patients, clinical alignment --
## The web-server production input used DOT-separated sample names while
## the standalone CSVs use dash barcodes; align the clinical rows to the
## data columns by exact name first, with a dash<->dot re-keying
## fallback (with a note) when the direct match is empty.
align_clinical <- function(clinical, samAll) {
    samC <- rownames(clinical)
    if (length(intersect(samC, samAll)) > 0) {
        clinical <- clinical[intersect(samC, samAll), , drop = FALSE]
        return(clinical)
    }
    doted  <- sub("[-]", ".", samC)
    dashed <- sub("[.]", "-", samC)
    h1 <- intersect(doted, samAll)
    h2 <- intersect(dashed, samAll)
    if (length(h1) >= length(h2) && length(h1) > 0) {
        keep <- match(h1, doted)
        clinical <- clinical[keep, , drop = FALSE]
        rownames(clinical) <- doted[keep]
        clinical$sample <- doted[keep]
        cat("NOTE: clinical names matched the data columns only after a ",
            "dash->dot re-keying (", length(h1), " patients)\n")
    } else if (length(h2) > 0) {
        keep <- match(h2, dashed)
        clinical <- clinical[keep, , drop = FALSE]
        rownames(clinical) <- dashed[keep]
        clinical$sample <- dashed[keep]
        cat("NOTE: clinical names matched the data columns only after a ",
            "dot->dash re-keying (", length(h2), " patients)\n")
    } else {
        stop("No clinical row matches any data column.  Sample names in ",
             "the clinical data and the data matrices must agree (up to ",
             "dash/dot differences).")
    }
    clinical
}

hasClinical <- "clinicalData" %in% names(Data)
if (hasClinical) {
    clinical <- Data$clinicalData
    for (c in c("daystolastfollowup", "daystodeath", "vitalstatus"))
        if (!c %in% colnames(clinical))
            stop("clinical data is missing column '", c, "'")
    ## patients alive at last check carry daystolastfollowup, dead ones
    ## daystodeath; vitalstatus tells which is which
    clinical[is.na(clinical[,"daystolastfollowup"]),"daystolastfollowup"] <-
        clinical[is.na(clinical[,"daystolastfollowup"]),"daystodeath"]
    if ("gender" %in% colnames(clinical)) {
        clinical[clinical[,"gender"]=="male","gender"] <- 1
        clinical[clinical[,"gender"]=="female","gender"] <- 2
    }
    clinical <- data.frame(sample = rownames(clinical),
                           time   = as.numeric(clinical[,"daystolastfollowup"]),
                           censor = as.numeric(clinical[,"vitalstatus"]),
                           status = as.numeric(clinical[,"vitalstatus"]) + 1, # 1=censored, 2=dead
                           sex    = if ("gender" %in% colnames(clinical))
                               as.numeric(clinical[,"gender"]) else NA_real_)
    clinical <- clinical[!is.na(clinical$time), ]
    clinical <- clinical[!is.na(clinical$censor), ]
    clinical <- clinical[!clinical$time <= 0, ]
    rownames(clinical) <- clinical$sample
    ## name-based column reference: the combined rda's object order is
    ## ALPHABETICAL (step1 saves via ls()), so Data[[1]] is not a
    ## reliable data matrix
    clinical <- align_clinical(clinical,
                                colnames(Data[[paste0(dataTypes[1], "T")]]))
    samClinical <- rownames(clinical)
} else {
    samClinical <- colnames(Data[[paste0(dataTypes[1], "T")]])
}

## -- O24: per-patient monitoring (progress + checkpoints + resume) --
ppmon <- vilon_check_choice("ppmon", cfgTable$ppmon, c("0", "1")) == "1"
interim <- nzchar(Sys.getenv("VILON_STEP4_INTERIM"))
if (interim && !ppmon)
    stop("VILON_STEP4_INTERIM requires config key ppmon 1 (per-patient ",
         "checkpoints); configure the main run with ppmon 1")

## -- bpg discovery by EXACT constructed name --
## The frozen versions greped the patient ID into the file list and then
## parsed the ID back out of the file name (O7: wrong for any ID with
## dots).  Here the file names are constructed and the patient set is
## carried explicitly; patients are required to have a bpg in EVERY data
## type (the frozen code assumed this without checking).
netDir <- "./bpgs/"
## paste0, NOT file.path(netDir, stems, ".bpg"): file.path treats a
## leading-dot component as a DIRECTORY name ("bpgs/stem/.bpg")
netSuffix <- ".bpg" ## the stems below already end in .prior01
results <- "./results"
## O24 (interim mode): all outputs go to a provisional subdirectory so an
## interim pass can never clobber the final artifacts of the complete run
resDir <- if (interim) paste0(results, "/interim") else results
dir.create(resDir, recursive = TRUE, showWarnings = FALSE)
## The FROZEN step4 writes the KM rda (vilon.clusters.<k>.Rda) and the
## stats rda (<can>_<types>-int.ViLoN.Rda) to the run ROOT (only the
## cluster CSV lives under results/).  rdaRoot keeps those frozen root
## locations in normal mode and moves them under results/interim/ only in
## interim mode -- a non-interim run must stay byte-layout-identical.
rdaRoot <- if (interim) resDir else "."

methodOf <- function(type)
    ifelse(dataTypesVoom[[type]] == 1, "limmaTMMVoom", "scaleLimma")
## clustfor (frozen in the meta by step1): which patients enter the
## de-novo network.  clinical = the pre-filtered clinical subset (the
## frozen behavior, bit-identical on complete-clinical cohorts); full =
## every data patient.
clustfor <- vilon_check_choice("clustfor", cfgTable$clustfor,
                               c("clinical", "full"))
pats <- if (clustfor == "full")
    colnames(Data[[paste0(dataTypes[1], "T")]]) else samClinical
nPatientsTotal <- length(pats) ## O24: the pre-filter network size
## O24 (interim mode): the network is the set of patients with COMPLETED
## per-patient checkpoints; the per-patient stage below is then read-only
## (no compute, so the interim pass can run alongside the main run on a
## few cores).  Full checkpoint validity (bpg bytes + explore range) is
## re-checked per patient in the per-type loop below.
if (interim) {
    ## the finished subset = patients with a checkpoint in EVERY type.
    ## AND the per-type existence logicals over the FULL pats (each
    ## aligned to pats); sequentially subsetting a shrinking vector with
    ## a full-length logical would recycle and drop the wrong patients.
    ckptOK <- rep(TRUE, length(pats))
    for (d in 1:length(dataTypes)) {
        ckptDir_d <- paste0(results, "/ppClust_", dataTypes[d])
        if (!dir.exists(ckptDir_d))
            stop("VILON_STEP4_INTERIM: no checkpoint directory ", ckptDir_d,
                 " (run the main step4 with ppmon 1 first)")
        stems_d <- paste0(can, ".", dataTypes[d], ".", methodOf(dataTypes[d]),
                          ".", pats, ".prior01")
        ckptOK <- ckptOK & file.exists(file.path(ckptDir_d,
                                                 paste0(stems_d, ".pp.rds")))
    }
    if (!any(ckptOK))
        stop("VILON_STEP4_INTERIM: no completed per-patient checkpoints yet")
    cat(sprintf("INTERIM ANALYSIS: %d of %d patients have completed per-patient checkpoints; ALL outputs are PROVISIONAL (%s/, INTERIM stats label)\n",
                sum(ckptOK), nPatientsTotal, resDir))
    pats <- pats[ckptOK]
}
allData <- list()
patsByType <- list()
for (d in seq_along(dataTypes)) {
    type <- dataTypes[d]
    stems <- paste0(can, ".", type, ".", methodOf(type), ".", pats,
                    ".prior01")
    have <- file.exists(paste0(netDir, stems, netSuffix))
    pats <- pats[have]
    stems <- stems[have]
    if (length(stems) == 0)
        stop("No bpgs of type '", type, "' for any patient in ", netDir,
             " (run step3 first)")
    allData[[d]] <- stems
    patsByType[[d]] <- pats ## O24: this type's patients, in slot order
}
names(allData) <- dataTypes
nPatients <- length(pats) ## O8: fullSize is this common-patient count
cat("Patients with bpgs in all", length(dataTypes), "data types:",
    nPatients, "\n")

## fit set: the clustered patients carrying usable survival data.  In
## clinical mode this is the whole network (the frozen behavior); in
## full mode it is the intersection with the pre-filtered clinical rows.
fitPats <- if (clustfor == "full" && hasClinical)
    intersect(pats, rownames(clinical)) else pats
if (hasClinical && length(fitPats) < nPatients)
    cat("NOTE: survival analysis restricted to", length(fitPats), "of",
        nPatients, "clustered patient(s) (", nPatients - length(fitPats),
        "have no usable survival data)\n")

## -- nodeNames: the pathway labels --
## bpg = GO terms x KEGG pathways, so the adjacency built from it is
## pathway x pathway and its dimension must match the number of labels.
## Resolution mirrors step3's gene-set rule: the working root's data/
## first, the code root as fallback; the .ids file (pathway name list)
## is preferred, the .tsv's first column (the names in bpg-column order)
## is the fallback when the .ids file is missing or inconsistent.
probeBpg <- paste0(netDir, allData[[1]][1], netSuffix)
ncolBpg <- ncol(read.table(probeBpg, header = FALSE, nrows = 2))
idCands <- unique(c(file.path("data", "c2.cp.kegg.v6.0.symbols.ids"),
                    vilon_data_file("c2.cp.kegg.v6.0.symbols.ids")))
tsvCands <- unique(c(file.path("data", "c2.cp.kegg.v6.0.symbols.tsv"),
                     vilon_data_file("c2.cp.kegg.v6.0.symbols.tsv")))
nodeNames <- NULL
for (f in idCands) {
    if (!file.exists(f)) next
    nn <- read.table(f, stringsAsFactors = FALSE)[, 1]
    if (length(nn) == ncolBpg) { nodeNames <- nn; break }
}
if (is.null(nodeNames))
    for (f in tsvCands) {
        if (!file.exists(f)) next
        nn <- read.table(f, stringsAsFactors = FALSE)[, 1]
        if (length(nn) == ncolBpg) {
            cat("NOTE: node names taken from", basename(f), "(the .ids ",
                "file was missing or inconsistent with the bpg column ",
                "count)\n")
            nodeNames <- nn
            break
        }
    }
if (is.null(nodeNames))
    stop("Cannot derive ", ncolBpg, " pathway node names: no ",
         "data/c2.cp.kegg.v6.0.symbols.{ids,tsv} (working root or code ",
         "root) matches the bpg column count.  Regenerate the bpgs with ",
         "step3 using the same gene-set files used here.")

## Set thresholds [OPTIONAL] ##
thrs <- c(rep(list(0), length(dataTypes))) # a thr per each data type

## BM params ##
threads <- 1 # more threads do not seem to make the method run faster

## Parallel execution params ##
library(foreach)
library(doMC)
ncores <- suppressWarnings(as.numeric(cfgTable[["cores"]]))
if (length(ncores) != 1 || is.na(ncores) || ncores < 1)
    stop("meta cfgTable has no usable 'cores' value.")
## O24 (interim mode): the interim pass does no per-patient work; cap the
## worker count so it does not fight the main run for cores
if (interim) ncores <- min(ncores, 8)
registerDoMC(ncores)
cat("Using", ncores, "cores\n")

### --- Clustering patient networks internally --- ###

## initialize an object with all patients' clusterings
ppClust <- rep(list(c()), length(dataTypes))
names(ppClust) <- c(dataTypes)

## force a specific # of clusterings to make the analysis computable in a
## reasonable time; VI can compare groups with different # of clusterings
## so we just take the best ICL (Integrated Completed Likelihood, a
## BIC-style model-selection score) per patient.  This range is the per-patient
## community-detection range, a separate config key pair
## (ppexplore.min/ppexplore.max) -- NOT kmin/kmax (which sets the final
## patient-patient stratification range below).  The frozen standalone
## (paper) step4 hardcodes 2/Inf and the
## paper's results were produced with it; the frozen web step4 snapshot
## instead carries the post-run dirty state (2/Inf hard-coded, the
## config-driven line commented out).  The Jan-25-2023 production run
## behaved as 2/9: the 2026-12 probe (2/9 + production bpgs + production
## patient order) reproduces ALL 8 production ViLoN partitions at ARI
## 1.000000 with exact cluster sizes (see MERGE_NOTES O15).  The range is
## a config key pair (ppexplore.min/ppexplore.max; CONFIG_DELTA D1,
## resolved 2026-12-07): the default 2/Inf is the paper recipe and keeps
## every existing run bit-identical, while a web deployment can declare
## its own recipe (2/9 for the Jan-2023 production behavior).
minC <- suppressWarnings(as.numeric(cfgTable[["ppexplore.min"]]))
maxC <- suppressWarnings(as.numeric(cfgTable[["ppexplore.max"]]))
if (length(minC) != 1 || is.na(minC) || minC < 2)
    stop("config key 'ppexplore.min' must be a number >= 2 (got '",
         cfgTable[["ppexplore.min"]], "')")
if (length(maxC) != 1 || is.na(maxC) || maxC < minC)
    stop("config key 'ppexplore.max' must be a number >= ppexplore.min, ",
         "or Inf (got '", cfgTable[["ppexplore.max"]], "')")

for (d in 1:length(dataTypes)) {

    # select data type
    data <- allData[[d]]
    patD <- patsByType[[d]] ## O24: this type's patients, in slot order

    ## O24 (F4/F5): per-patient checkpoints (ppmon only).  A checkpoint
    ## is valid while the bpg bytes (md5) and the explore range are
    ## unchanged: a patient's BM_gaussian result depends only on its bpg
    ## matrix (it consumes no R RNG stream -- measured on the frozen THCA
    ## bpg, two full sweeps bit-identical), so a valid checkpoint is
    ## bit-identical to a recompute.  A corrupt/incomplete checkpoint
    ## file (e.g. a worker killed mid saveRDS) fails the read and is
    ## treated as absent.
    ckptDir <- paste0(results, "/ppClust_", dataTypes[d])
    bpgmd5 <- vapply(data, function(s)
        as.character(tools::md5sum(paste0(netDir, s, netSuffix))), character(1))
    resumedSlots <- list(); resumedIdx <- integer(0)
    if (ppmon) {
        if (!interim) dir.create(ckptDir, recursive = TRUE, showWarnings = FALSE)
        for (i in 1:length(data)) {
            cf <- file.path(ckptDir, paste0(data[i], ".pp.rds"))
            ok <- FALSE
            if (file.exists(cf)) {
                ok <- tryCatch({
                    z <- readRDS(cf)
                    identical(z$p1, patD[i]) &&
                        identical(z$bpgmd5, bpgmd5[i]) &&
                        identical(z$ppexplore, c(minC, maxC)) &&
                        !vilon_pp_slot_bad(stats::setNames(list(z$comm),
                                                            patD[i]), ncolBpg)
                }, error = function(e) FALSE)
            }
            if (ok) {
                resumedIdx <- c(resumedIdx, i)
                resumedSlots <- c(resumedSlots,
                                  list(stats::setNames(list(z$comm), patD[i])))
            }
        }
        cat(sprintf("STEP4 pp resume (%s): %d of %d slots from checkpoints\n",
                    dataTypes[d], length(resumedIdx), length(data)))
    }

    ## O24: only the patients without a valid checkpoint need computing
    toDo <- setdiff(1:length(data), resumedIdx)
    if (interim && length(toDo) > 0)
        stop("VILON_STEP4_INTERIM: ", length(toDo), " checkpoint(s) of type '",
             dataTypes[d], "' are corrupt or stale (bpg bytes or explore ",
             "range changed); delete them or let the main run recompute: ",
             paste(patD[toDo], collapse = " "))

    computed <- list()
    if (length(toDo) > 0) {

    # initiate the per-iteration accumulator; the body re-initializes it
    # on every iteration (O18), this only provides the initial value
    ppList <- list()

    # set the number of patients that need internal clustering
    iterations <- toDo

    ## O24 (F2): preschedule=FALSE -> DYNAMIC dispatch (a freed core takes
    ## the next pending patient instead of a static round-robin share:
    ## with a heavy-tailed per-patient cost, the static mode pins the wall
    ## to the core that drew several slow patients).  The per-patient
    ## results are scheduling-independent (BM_gaussian consumes no R RNG
    ## stream -- measured), so only the wall time changes; the sequential
    ## backend (the pinned tests) ignores the option.  foreach 1.5.2
    ## collects it as .options.multicore -> mclapply(mc.preschedule=...).
    computed <- foreach(i=iterations,
                        .options.multicore = list(preschedule = FALSE)) %dopar% {

        # O18: re-initialize on EVERY iteration. Under a sequential backend
        # (foreach >= 1.5.x provides registerDoSEQ, whose body evaluates in
        # the caller's environment) without this reset ppList would
        # accumulate across tasks and each task would return the CUMULATIVE
        # list (patients 1..i) instead of this patient's single entry. The
        # compare loop below then unlists vectors of lengths 40*i vs 40*j
        # and igraph's compare() aborts ("community membership vectors have
        # different lengths"). doMC's per-task environment copies masked
        # this in the original runs; a per-iteration-isolating sequential
        # backend (like the compare harness's) masks it too.
        ppList <- list()

        ### first patient ###
        file <- data[i]
        p1 <- patD[i] # id of a patient (explicit; no file-name parsing)
        if (ppmon) {
            t0 <- Sys.time()
            cat(sprintf("STEP4 pp %s: start %s\n", p1, format(Sys.time())))
        }

        # create an adjacency matrix from patient's bipartite graph
        dat1 <- as.matrix(read.table(paste0(netDir, "/", file, netSuffix), sep="\t", head=F, fill=TRUE, stringsAsFactors=FALSE))
        dat1 <- t(dat1) %*% dat1

        # remove an edge filtered on a preselected threshold [optional]
        thr <- thrs[[d]][i]
        dat1[dat1 <= thr] <- 0
        diag(dat1) <- 0 # get rid of self-loops

        # logistic-CDF transform of the data to make it analysable under
        # Gaussian distribution; only Gaussian distribution can potentially
        # be applied to our data (wrt its properties).  O25: plogis is the
        # logistic CDF (expit), NOT the logit (qlogis); the frozen paper
        # recipe is plogis and it stays -- tiny positive edges map to
        # 0.5 + x/4 and absent edges (0) to exactly 0.5.
        dat1 <- plogis(dat1)
        diag(dat1) <- 0 # get rid of self-loops

        # find communities in the first patient
        ## O25 (2026-12-10, epu25p389 task 146 / TXHQ11A0163): a degenerate
        ## bpg (an extreme low-magnitude DE sample: every plogis-mapped edge
        ## weight within ~1e-5 of 0.5) leaves BM_gaussian an adjacency
        ## matrix constant to 5 digits and makes blockmodels 1.1.5 throw an
        ## internal index error before it returns ("attempt to select less
        ## than one element in get1index", <1 s, every k; reproduced
        ## single-threaded on the patient's own bpg).  Uncaught, that
        ## task-body error propagates out of the doMC foreach and aborts
        ## the whole run after all the other patients have finished, with
        ## every post-loop output unwritten.  Now: catch the error,
        ## validate the result (the non-error degenerate return -- an
        ## all-NA ICL, whose which.max is integer(0) -- would crash the
        ## same selection below, x[[0]] being a get1index error), and on
        ## either failure leave the slot EMPTY: the F1 filter below drops
        ## the patient with a NOTE and a raw dump, exactly like a
        ## dead-worker slot.  Happy path: identical calls in identical
        ## order, no extra RNG, byte-identical checkpoints.
        bmCtx <- new.env()
        res1 <- tryCatch(
            {
                res1 <- BM_gaussian(membership_type='SBM', adj=dat1, verbosity=0, autosave='', plotting='', exploration_factor=1.5, explore_min=minC, explore_max=maxC, ncores=threads)
                res1$estimate()
                res1
            },
            error = function(e) { bmCtx$err <- conditionMessage(e); NULL })
        ## select the optimal number of clusters
        ## if we set a hard minC and maxC, the optimal will be this number;
        ## 0 means the result is unusable (O25) and the slot goes bad
        selOpt <- vilon_pp_bm_selopt(res1)
        if (selOpt == 0L) {
            if (ppmon) {
                reason <- if (!is.null(bmCtx$err))
                    paste0("BM_gaussian error: ", bmCtx$err)
                else if (is.null(res1)) "BM_gaussian error (no message)"
                else sprintf("unusable result: ICL len=%d, finite=%d",
                             length(res1$ICL), sum(is.finite(res1$ICL)))
                cat(sprintf("STEP4 pp %s: BAD-SLOT (%s) %s\n",
                            p1, reason, format(Sys.time())))
            }
            ## no ppList entry, no checkpoint: the F1 filter drops the slot
        } else {
            # select data with the clusters
            clustering1 <- as.data.frame(res1$memberships[[selOpt]]$Z, row.names=nodeNames)
            clustering1$cluster <- apply(clustering1, 1, function(x) as.numeric(which.max(x))) # label data point's cluster
            comm <- clustering1$cluster

            # save results into a patient-patient network
            ppList[[p1]] <- comm

            ## O24 (F4/F3): checkpoint + done line (ppmon only).  The
            ## checkpoint is written BEFORE the done line, so a crash in
            ## between still leaves a valid checkpoint for the resume of
            ## the next run.  Under doMC (silent=FALSE, the default) the
            ## task stdout reaches the launch log; live with stdbuf -o0 -e0.
            if (ppmon) {
                saveRDS(list(p1 = p1, comm = comm, ksel = selOpt,
                             nKexplored = length(res1$ICL),
                             ICLbest = res1$ICL[selOpt],
                             bpgmd5 = bpgmd5[i], ppexplore = c(minC, maxC)),
                        file = file.path(ckptDir, paste0(data[i], ".pp.rds")))
                cat(sprintf("STEP4 pp %s: done ksel=%d nKexplored=%d ICLbest=%.2f elapsed=%ds %s\n",
                            p1, selOpt, length(res1$ICL), res1$ICL[selOpt],
                            as.integer(difftime(Sys.time(), t0, units = "secs")),
                            format(Sys.time())))
            }
        }

        # make the result final - necessary because of the parallel runs
        ppList <- ppList

    }
    }

    ## O24: reassemble the slot list in original patient order (resumed +
    ## freshly computed).  ppClust[[d]] keeps its frozen shape: a list of
    ## 1-element lists named by patient id, in patient order.
    slots <- vector("list", length(data))
    slots[resumedIdx] <- resumedSlots
    if (length(toDo) > 0) slots[toDo] <- computed
    ppClust[[d]] <- slots
}

## O24 (F1): tolerate dead per-patient worker slots.  A worker killed
## mid-task (signal / OS / C-level crash) leaves its foreach slot a
## try-error ("fatal error in wrapper code" -- the mclapply wrapper marker
## for an abnormally-dead child, which taints the core's whole scheduled
## share) or NULL (SIGKILL before result delivery); either would poison
## the VI comparison below (compare() called on a string) and abort the
## run after hours of compute with all outputs still unwritten -- the
## exact failure of the 40-patient preview run (2 SIGINTed slots; the real
## slot shapes are tests/fixtures/pp40_ppClust.rds).  Drop the affected
## patients with a NOTE, keep the raw slots for post-mortem, and shrink
## pats/nPatients/fitPats so the VI normalization (1/log(nPatients)), the
## k clamp and stats$fullSize describe the network that actually exists.
## O25 (2026-12-10) extends the tolerated shapes to in-task R failures: a
## degenerate bpg (epu25p389 task 146, TXHQ11A0163) made BM_gaussian throw
## inside the task body, which propagated out of the foreach and aborted
## the run after all 388 other slots had finished; the O25-guarded task
## body now catches that (and any BM error / unusable result) and leaves
## the slot empty, so it arrives here as a NULL-ish bad shape.
## The happy path (no bad slots) prints and writes nothing.
badIdsAll <- character(0)
for (d in 1:length(dataTypes)) {
    f <- vilon_pp_slots_filter(ppClust[[d]], patsByType[[d]], ncolBpg)
    if (length(f$badIds) > 0) {
        saveRDS(ppClust[[d]], file = paste0(results, "/step4_ppClust_",
                                            dataTypes[d], ".raw.rds"))
        cat("NOTE: ", length(f$badIds), " per-patient slot(s) of type '",
            dataTypes[d], "' unusable (dead worker / degenerate BM result, ",
            "O25); dropped from the network: ", paste(f$badIds,
            collapse = " "), " (raw slots in results/step4_ppClust_",
            dataTypes[d], ".raw.rds)\n", sep = "")
        ppClust[[d]] <- f$slots
        badIdsAll <- c(badIdsAll, f$badIds)
    }
}
if (length(badIdsAll) > 0) {
    pats <- setdiff(pats, badIdsAll)
    nPatients <- length(pats)
    if (clustfor == "full" && hasClinical)
        fitPats <- intersect(pats, rownames(clinical))
}

### --- Comparing clustered patients with each other --- ###

## initialize patient-patient network
df <- data.frame(p1=character(), p2=character(), vi=as.numeric())
ppNet <- list()
for (i in 1:length(dataTypes)) {
    ppNet[[i]] <- df
}
names(ppNet) <- dataTypes

## run the comparison
for (d in 1:length(ppClust)) {

    data <- ppClust[[d]]

    # initiate the per-iteration row buffer; the body re-initializes it on
    # every iteration (O18), this only provides the initial value
    ppDf <- df

    # set the number of patients (-1) for first loop
    iterations <- 1:(length(data)-1)

    ppNet[[names(ppClust[d])]] <- foreach(i=iterations, .combine=rbind) %dopar% {

        # O18: re-initialize on EVERY iteration (same sequential-backend
        # environment leak as above). Without this, ppDf would accumulate
        # across tasks under a non-isolating backend and the rbind-combined
        # network would contain each patient pair multiple times.
        ppDf <- df

        ### first patient ###
        p1 <- names(data[i][[1]]) # id of a patient

        # get the communities
        comm1 <- unlist(data[i][[1]]) ## compare() requires vectors

        js <- c((i+1):length(data))
        for (j in js) {

            ### next patient to be compared with the previous one ###
            p2 <- names(data[j][[1]]) # id of a patient

            # create an adjacency matrix from patient's bipartite graph; filter on a preselected threshold [optionally]
            comm2 <- unlist(data[j][[1]])

            # get a metric (distance!) of similarity between the two community structures
            vi <- compare(comm1, comm2, method = "vi")

            # save results into a patient-patient network
            ppRow <- data.frame(p1=p1, p2=p2, vi=vi)
            ppDf <- rbind(ppDf, ppRow)

        }

        # make the result final outside of the loop - because of the parallel runs
        ppDf <- rbind(ppDf)

    }
}

### --- Integrating patient-patient multi-valued edge --- ###

## average vi over the data types to be integrated: the merged version
## integrates ALL data types (online's model; main integrated
## rnaseq.meth only)
dataInt <- dataTypes

# initialize integrated data entry with vi from the 1st data type
ppNet$int <- ppNet[[dataInt[1]]]

# loop through the other data types
for (d in dataInt[-1]) {
    ppNet$int$vi <- ppNet$int$vi + ppNet[[d]]$vi
}

# average the distance based on multiple data types
ppNet$int$vi <- ppNet$int$vi/length(dataInt)

# from VI calculate a weight, create an adjacency matrix
dataSetups <- c("int")
adj <- list()
for (d in 1:length(dataSetups)) {
    nam <- dataSetups[d]
    dat <- ppNet[[nam]]

    # normalize vi (as suggested in the original publication); distance - the smaller the more similar
    dat$nvi <- 1/log(nPatients)*dat$vi

    # weight with vi (for clustering with SBM); weight - the larger the more similar
    dat$wnvi <- 1-dat$nvi

    # from edge list create undirected graph
    sel <- c('p1','p2','wnvi')
    edge_list <- dat[,sel]
    G <- graph.data.frame(edge_list, directed=FALSE)
    attribute <- 'wnvi'

    # set edge weights to values from 'vi' attribute
    A <- as_adjacency_matrix(G, type="both", names=TRUE, sparse=FALSE, attr=attribute)
    adj[[d]] <- A
}
names(adj) <- dataSetups

samData <- colnames(adj$int)
adj <- lapply(adj, function(x) x[samData, samData])

### --- Clustering patients in the patient-patient network --- ###

clustMet <- c("spectrClust", "SBM")[2]

library("survival")
library("coxphf")
## methods: SNF (some functions)
library("SNFtool")

## coxfor: all = fit cox for every k in the range (the frozen behavior),
## best = keep only the best-AIC k in the stats table, none = clustering
## only (no stats rows)
coxfor <- vilon_check_choice("coxfor", cfgTable$coxfor,
                             c("all", "best", "none"))

## don't trust Firth cox when there are warnings
opt.prev <- options(warn=2)
fits <- list(int=list())
## O27: per-cn full-network cluster tables + fit-set sizes.  The fit
## set is the clustered patients with a usable survival row (a
## clinical-data SUBSET of the network since clustfor=full), so the
## N_eff score (paper: 1000 * Ng * (HR-1) / N) needs BOTH populations
## -- step5 computes the survival-cohort variant (fitSize) and the
## full-network variant (fullSize) from these.
fullTab <- list(); fitN <- list()

kmin <- as.numeric(cfgTable$kmin)
kmax <- as.numeric(cfgTable$kmax)
## O10: clamp the cluster range to the patient count (the frozen scripts
## ran kmin:kmax unclamped and crashed for n < kmax)
topC <- min(kmax, max(kmin, nPatients - 1))
cns <- if (kmin <= topC) kmin:topC else integer(0)
for (cn in cns) {
    patientGroups <- list()
    nodeNames <- rownames(adj$int)

    d <- 1; ## there is only 1 data setup - int
    nam <- dataSetups[d]
    dat <- adj[[nam]]
    set.seed(19340314);

    if (clustMet == "SBM") {
        ## group patients using SBM
        res <- BM_gaussian(membership_type='SBM', adj=dat, verbosity=0, autosave='', plotting='', exploration_factor=1.5, explore_min=cn, explore_max=cn, ncores=threads)
        res$estimate()
        ## select the optimal number of clusters
        selOpt <- cn
        ## select data with the clusters
        clustering <- as.data.frame(res$memberships[[selOpt]]$Z, row.names=nodeNames)
        clustering$cluster <- apply(clustering, 1, function(x) as.numeric(which.max(x))) # label data point's cluster
        comm <- clustering$cluster
    }
    if (clustMet == "spectrClust") {
        ## group patients using spectral clustering
        C <- cn
        comm = spectralClustering(dat, C); # the final subtypes information
    }

    if (hasClinical && length(fitPats) > 0) {
        ## nodes are now the patients (previously pathways)
        if (clustfor == "full") {
            ## de-novo network: the fit set keeps the clustered patients
            ## with a usable survival row.  The order follows nodeNames
            ## so the assignment aligns positionally with comm.
            inClin <- nodeNames %in% rownames(clinical)
            clinTemplate <- clinical[nodeNames[inClin], ]
            comm <- comm[inClin]
        } else {
            clinTemplate <- clinical[nodeNames,]
        }

        ## save results into a patient-patient network
        clinTemplate$group <- comm
        patientGroups[[d]] <- clinTemplate
        names(patientGroups) <- dataSetups
        ## --- Survival analysis --- ##
        ## compare survival times for the different groups obtained from the clustering
        clinicalAllData <- patientGroups[[1]][,-dim(patientGroups[[1]])[2]]
        clinicalAllData[,dataSetups[1]] <- patientGroups[[1]]$group

        ## get data for survival analysis
        dat <- clinicalAllData[clinicalAllData$time>1, ] # should remove earlier

        ## refactor to the factor with most patients
        dat$intF <- as.factor(dat$int);
        maxSam <- which(table(dat$int) == max(table(dat$int)))
        dat$intF <- relevel(dat$intF, ref=maxSam[1])
        dat <- dat[!is.na(dat$status), ]

        ## save clustered clinical data for KM curves in step5
        save(dat, file=file.path(rdaRoot, paste0("vilon.clusters.", cn, ".Rda")))
        ## O27: the survival-cohort size (nrow of the fit set) and the
        ## FULL-network stratum table (the de-novo cohort the clustering
        ## was defined on); both feed the N_eff variants in step5
        fitN[[cn]] <- nrow(dat)
        fullTab[[cn]] <- table(clustering$cluster)

        ## zero-event (or single-patient) cohorts cannot fit a cox model;
        ## store an explicit try-error slot instead of relying on try()
        ## to catch a warn=2-escalated coxphf error (O10)
        nevent <- sum(dat$censor)
        if (coxfor != "none" && nevent > 0 && nrow(dat) > 1) {
            rownames(dat) <- NULL # E1: keep barcode rownames out of coxphf
            fits[['int']][[cn]] <- list(try(coxphf(Surv(time, status)~intF, data=dat)));
        } else {
            fits[['int']][[cn]] <- list(try(stop("cox fit skipped: no survival events in the fit set")))
        }
        fits[['int']][[cn]][[2]] <- table(dat$intF)
    }

    write.table(clustering, file=paste0(resDir, "/integrated_stratification_ViLoN.", cn, ".clusters.csv"), sep=",", dec=".", quote=T)
}

if (hasClinical && length(fitPats) > 0) {
    options(opt.prev);  ## revert to as before

    pvalThr <- as.numeric(cfgTable$pmodel)
    probThr <- as.numeric(cfgTable$ppairwise)

    stats <- NULL;
    for (fn in names(fits)) {
        myfits <- fits[[fn]][cns];
        ## calculate the overall pvalue
        ps <- sapply(myfits, function(fit){
            f <- fit[[1]];
            ifelse(inherits(f,"try-error"), NA,
                   (1 - pchisq(2 * diff(f$loglik), f$df)));
        });
        ## store the raw p-values
        pr <- ps
        ## adjust p-values for multiple testing
        ps <- p.adjust(ps, method="BH");
        ## select only significant results
        sel <- !is.na(ps) & ps < pvalThr;
        if (coxfor == "best") {
            aics <- sapply(myfits, function(fit)
                if (inherits(fit[[1]], "try-error")) Inf
                else extractAIC(fit[[1]])[2])
            bn <- which.min(aics)
            sel <- if (is.infinite(aics[bn])) logical(0)
                   else sel & (seq_along(myfits) == bn)
        }
        for (fit.n in which(sel)) {
            fit <- myfits[[fit.n]][[1]];
            cn <- cns[fit.n];
            coef.sel <- fit$prob < probThr;
            coefs <- exp(mean(abs(fit$coef[coef.sel])));
            gr.sizes <- myfits[[fit.n]][[2]][-1]; # remove the base group (doesn't count towards HRs)
            gr.base <- myfits[[fit.n]][[2]][1]    # get the size of the base group
            gr.sig <- as.character(paste(c(paste0("[", gr.base, "]"), gr.sizes[coef.sel]), collapse=', ' ));
            gr.ave <- round(mean(gr.sizes[coef.sel]), digit=0) # average size of the significant groups, without the base
            coefs.max <- NA
            if (length(fit$coef[coef.sel]) > 0) { coefs.max <- exp(max(abs(fit$coef[coef.sel]))) };
            coefs.p.all <- as.character(paste(fit$prob[coef.sel], collapse=', ' ))
            coefs.all <- as.character(paste(round(log2(exp((fit$coef[coef.sel]))), digits=2), collapse=', ' ));
            ## O27: the N_eff bookkeeping -- the FULL-network stratum
            ## sizes, in the same (non-ref, factor-level) order as
            ## gr.sizes / facs
            baseLab <- names(myfits[[fit.n]][[2]])[1]
            gr.sigFull <- as.character(paste(fullTab[[cn]][
                names(gr.sizes)[coef.sel]], collapse=', ' ))
            my.stats <- c(model=     fn,
                          AIC=       extractAIC(fit)[2],
                          BIC=       extractAIC(fit,k=log(nevent))[2],
                          cn=        cn,
                          facs=      paste(names(fit$coefficients)[coef.sel], collapse=' '),
                          p=         pr[fit.n],
                          q=         ps[fit.n],
                          avgHR=     coefs,
                          meanLog2HR=log2(coefs),
                          maxHR=     coefs.max,
                          maxLog2HR= log2(coefs.max),
                          log2HRs=   coefs.all,
                          grSize=    gr.sig,
                          grAve=     gr.ave,
                          nSig=      sum(coef.sel),
                          pctSig=    sum(coef.sel)/(cn-1),
                          pFacs=     coefs.p.all,
                          fitSize=   fitN[[cn]],
                          refSizeFull= as.numeric(fullTab[[cn]][baseLab]),
                          grSizeFull= gr.sigFull
                          );
            cat(paste(my.stats, collapse="\t"), "\n");
            if (is.null(stats)) stats <- data.frame(t(my.stats), stringsAsFactors=FALSE) else stats <- rbind(stats, my.stats);
        }
    }
    ## a cohort with no significant model still gets a (0-row) stats
    ## table with the full schema, so downstream steps can rely on the
    ## file existing
    if (is.null(stats))
        stats <- data.frame(model=character(), AIC=character(),
                            BIC=character(), cn=character(),
                            facs=character(), p=character(),
                            q=character(), avgHR=character(),
                            meanLog2HR=character(), maxHR=character(),
                            maxLog2HR=character(), log2HRs=character(),
                            grSize=character(), grAve=character(),
                            nSig=character(), pctSig=character(),
                            pFacs=character(), fitSize=character(),
                            refSizeFull=character(), grSizeFull=character(),
                            stringsAsFactors=FALSE)
    ## 0-row-safe: a bare scalar into a 0-row data frame errors
    ## ("replacement has 1 row, data has 0")
    stats$fullSize <- rep(nPatients, nrow(stats)) # O8
    met <- 'ViLoN'
    stats$meth <- rep(met, nrow(stats))
    stats$met <- rep(met, nrow(stats)) # O5: step5 reads d$met
    ## O24 (interim): an explicit "not the final result" label in the
    ## stats table itself (0-row-safe, as the fullSize line above)
    if (interim)
        stats$runStatus <- rep(paste0("INTERIM: provisional on ", nPatients,
                                      " of ", nPatientsTotal, " patients"),
                               nrow(stats))

    dTypes <- paste(dataInt, collapse = ".")
    rdaNam <- paste0(can, "_", dTypes, "-int.", met)
    save(stats, file=file.path(rdaRoot, paste0(rdaNam, ".Rda")))
    if (interim)
        cat("Step 4 - ViLoN stratification - done (", nrow(stats),
            "model row(s) in ", file.path(resDir, rdaNam),
            ".Rda) [INTERIM: provisional]\n")
    else
        ## byte-identical to the FROZEN cat (single ".Rda)" argument --
        ## cat's separator is part of the golden stdout)
        cat("Step 4 - ViLoN stratification - done (", nrow(stats),
            "model row(s) in ", rdaNam, ".Rda)\n")
} else if (hasClinical) {
    cat("Step 4 - ViLoN stratification - done (no clustered patient has ",
        "usable survival data: cluster CSVs only, no stats table)\n")
} else {
    cat("Step 4 - ViLoN stratification - done (no clinical data:",
        "cluster CSVs only, no stats table)\n")
}
