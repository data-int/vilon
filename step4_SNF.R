##########################
## step4: SNF stratification (merged)
##
## Similarity Network Fusion over all data types (per-type
## standard normalization, euclidean distance, k-NN affinity, SNF
## fusion), spectral clustering of the fused network for every k in the
## configured range, and Firth cox survival tests of the groups.
##
## Artifacts (in the working root):
##     results/integrated_stratification_SNF.<k>.clusters.csv
##     snf.clusters.<k>.Rda              (clustered clinical data for
##                                        step5's KM curves; clinical only)
##     <can>_<dataTypes>-int.SNF.Rda     (stats table; clinical only)
##
## Usage:
##     Rscript step4_SNF.R
##
##   Run FROM the working root (the directory holding the single
##   meta.T.comPatients.<can>.rda and the combined rda).  Nothing is
##   hard-coded: the cancer type, the data types, the clustering range
##   (kmin/kmax, clamped to min(kmax, n-1)), the significance thresholds
##   (pmodel/ppairwise), the coxfor toggle and the SNF parameters
##   (snf.K / snf.alpha / snf.T, K clamped to n-1) all come from the
##   step1 meta rda.  The method is disabled with config key snf=none.
##   Clinical data is optional: without it the stratification still runs
##   (cluster CSVs), but no KM rdas / stats table are written.
##
##   The SNF network covers ALL data patients (O13 production semantics,
##   independent of clustfor); the survival analysis is restricted to
##   the network patients with usable survival data (an explicit NOTE is
##   printed when the fit set is a proper subset).
##
##   The code root is located via VILON_ROOT or the CWD, see
##   vilon_common.R.
##########################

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

if (vilon_check_choice("snf", cfgTable$snf, c("snf", "none")) != "snf") {
    cat("SNF disabled (config key snf=none); nothing to do.\n")
} else {

    library("SNFtool")
    library("edgeR")

    ## the frozen source hard-coded K=20, alpha=0.5, T=10; the merged
    ## version takes them from config (defaults 5 / 0.5 / 10)
    ## Perform the below analysis as suggested in the original SNF
    ## publication
    K <- as.numeric(cfgTable$snf.K)
    alpha <- as.numeric(cfgTable$snf.alpha)
    T <- as.numeric(cfgTable$snf.T)

    results <- "./results"
    dir.create(results, recursive = TRUE, showWarnings = FALSE)

    cachefile <- paste0(paste(dataTypes, collapse = "."),
                        ".T.comPatients.", can, ".rda")
    if (!file.exists(cachefile))
        stop("Combined data file not found: ", cachefile)
    cat("Loading", cachefile, "\n")
    Data <- mget(load(cachefile))

    ## -- patients, clinical alignment --
    ## (same convention as step4_ViLoN.R: the web-server production
    ## input used dot-separated sample names, so fall back to a
    ## dash<->dot re-keying when the direct match is empty)
    align_clinical <- function(clinical, samAll) {
        samC <- rownames(clinical)
        if (length(intersect(samC, samAll)) > 0) {
            ## O13: keep ALL clinical rows (production semantics: the
            ## per-k fit set is selected below by the network's patients,
            ## not by a clinical/omics intersection up front)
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
        ## O19: the web-server rda carries clinicalData as a character
        ## matrix; the standalone CSV path yields a data.frame.  Coerce so
        ## both input forms work (grab() below needs [[-style access).
        if (!is.data.frame(clinical))
            clinical <- as.data.frame(clinical)
        for (c in c("daystolastfollowup", "daystodeath", "vitalstatus"))
            if (!c %in% colnames(clinical))
                stop("clinical data is missing column '", c, "'")
        ## patients alive at last check carry daystolastfollowup, dead
        ## ones daystodeath; vitalstatus tells which is which
        clinical[is.na(clinical[,"daystolastfollowup"]),"daystolastfollowup"] <-
            clinical[is.na(clinical[,"daystolastfollowup"]),"daystodeath"]
        if ("gender" %in% colnames(clinical)) {
            clinical[clinical[,"gender"]=="male","gender"] <- 1
            clinical[clinical[,"gender"]=="female","gender"] <- 2
        }
        grab <- function(col) if (col %in% colnames(clinical))
            clinical[[col]] else rep(NA, nrow(clinical))
        clinical <- data.frame(sample = rownames(clinical),
                               time   = as.numeric(clinical[,"daystolastfollowup"]),
                               censor = as.numeric(clinical[,"vitalstatus"]),
                               status = as.numeric(clinical[,"vitalstatus"]) + 1, # 1=censored, 2=dead
                               sex    = as.numeric(grab("gender")),
                               age    = as.numeric(grab("yearstobirth")),
                               stage  = as.character(grab("pathologicstage")))
                        ## O13: production filters on !is.na(time) ONLY.
                        ## The extra !is.na(censor) / !time<=0 filters
                        ## dropped the time=0 censored patients (e.g.
                        ## TCGA-FY-A3NN), shrinking the fit set from 497
                        ## to 496 and shifting every SNF partition.
                        ## (step4_ViLoN keeps its own, correct, frozen
                        ## filters.)
        clinical <- clinical[!is.na(clinical$time), ]
        ## O26c (2026-12-10, epu25p389): a time=0 DEATH is infeasible for
        ## the Firth fit -- an event at the minimum time makes coxphf's
        ## penalized-likelihood update diverge ("NA/NaN/Inf in foreign
        ## function call"), aborting every k model, so the stage would
        ## end with zero stats rows (reproduced on epu25p389: the 2 t=0
        ## deaths make all 8 fits fail in 0.0 s; the same fit keeping
        ## the t=0 CENSORED patient works).  O13 deliberately keeps
        ## time=0 censored patients, and they stay here -- only the
        ## infeasible t=0 deaths are excluded from the fit set (the
        ## network and the cluster CSVs are untouched; ViLoN and LRA
        ## already drop time=0 via their own frozen filters).
        t0dead <- clinical$time == 0 & !is.na(clinical$censor) & clinical$censor == 1
        if (any(t0dead))
            cat("NOTE: SNF survival fit set excludes", sum(t0dead),
                "time=0 death(s) (infeasible for the Firth fit):",
                paste(clinical$sample[t0dead], collapse = ", "), "(O26c)\n")
        clinical <- clinical[!t0dead, ]
        rownames(clinical) <- clinical$sample
    }

    ## O13: production ran the network on the FULL data matrices (every
    ## column of the combined rda; all data types must share the exact
    ## same patient columns) and kept ALL clinical rows.  The per-k fit
    ## set is then clinTemplate[<network patients>,] below.
    samAll <- colnames(Data[[paste0(dataTypes[1], "T")]])
    for (type in dataTypes)
        if (!identical(colnames(Data[[paste0(type, "T")]]), samAll))
            stop("data type '", type, "' does not share the exact patient ",
                 "columns of '", dataTypes[1], "' (all data types must ",
                 "cover the same patients)")
    nPatients <- length(samAll)
    if (hasClinical) {
        clinical <- align_clinical(clinical, samAll)
        complete <- rownames(clinical)
        clinTemplate <- clinical[complete, ]
        ## fit set: the network patients with a usable survival row.
        ## The de-novo network covers all data patients (O13 production
        ## semantics); the survival analysis is restricted to this
        ## subset (the frozen behavior on complete-clinical cohorts).
        fitPats <- intersect(samAll, rownames(clinTemplate))
        if (length(fitPats) < nPatients)
            cat("NOTE: SNF survival analysis restricted to",
                length(fitPats), "of", nPatients, "network patient(s) ",
                "with usable survival data\n")
    } else {
        complete <- samAll
        fitPats <- character(0)
    }
    if (nPatients < 2)
        stop("SNF needs at least 2 patients (found ", nPatients, ")")
    cat("Patients in the data matrices:", nPatients,
        if (hasClinical) paste0(" (clinical rows kept: ", nrow(clinical), ")")
        else "", "\n")

    dataInt <- dataTypes

    ## Calculate distance matrices (euclidean; for continuous data
    ## standard normalization is recommended before SNF)
    normData <- lapply(Data[paste0(dataTypes, "T")], function(d) {
        standardNormalization(t(d))
    })

    ## pair-wise distance -> k-NN similarity graphs
    distData <- lapply(normData, function(nd) {
        dist <- dist2(as.matrix(nd), as.matrix(nd))
        ## O20: affinityMatrix needs K+1 <= n as well -- clamp to the
        ## same n-1 as the fusion call below (the frozen K=20 hard-code
        ## carries the same latent crash for cohorts with n < 21)
        W <- affinityMatrix(dist, min(K, nPatients - 1), alpha)
        return(W)
    })

    ## fuse all the graphs; then the overall matrix is computed by
    ## similarity network fusion (O10: K clamped to n-1 so that
    ## affinityMatrix's K+1 <= n holds)
    if (length(distData) > 1) {
        W <- SNF(distData, min(K, nPatients - 1), T)
    } else {
        ## O26 (2026-12-10, epu25p389): a SINGLE data type. SNFtool::SNF
        ## is undefined for one view: its fusion loop sums the OTHER
        ## views' matrices and divides by (LW - 1) = 0, so the "fused"
        ## matrix is 0/0 = NaN everywhere off the diagonal (reproduced:
        ## 389x389, 150932 = 389x388 NaNs, only the 0.5 diagonal finite;
        ## the NaN row sums then make spectralClustering's eigen() abort
        ## with "infinite or missing values in 'x'").  No multi-type
        ## output changes: this branch is taken only for LW == 1, which
        ## never ran before (every frozen cohort has >= 2 types).
        ## (t = 0 is no relief: the loop is `for (i in 1:t)` and
        ## 1:0 == c(1, 0) in R, so the division runs anyway.)
        ## The single-view network is the package's own per-view
        ## pipeline applied to the one view -- the exact steps SNF()
        ## performs on each view before the fusion iteration: row
        ## normalization (off-diagonal row sums scaled to 1/2, zero
        ## rows guarded to 1, diagonal set to 0.5), symmetrization,
        ## then the K-NN dominateset (keep the K largest entries per
        ## row, re-normalize the rows to sum 1), followed by the
        ## symmetrization the package applies to its final output.
        ## Only the view-mixing fusion is skipped, since it is
        ## undefined for one view.
        snfViewNorm <- function(X) {  # SNFtool::SNF's internal normalize
            row.sum.mdiag <- rowSums(X) - diag(X)
            row.sum.mdiag[row.sum.mdiag == 0] <- 1
            X <- X / (2 * row.sum.mdiag)
            diag(X) <- 0.5
            X
        }
        snfDominateset <- function(xx, KK) {  # SNFtool::.dominateset
            zero <- function(x) {
                s <- sort(x, index.return = TRUE)
                x[s$ix[1:(length(x) - KK)]] <- 0
                x
            }
            A <- matrix(0, nrow(xx), ncol(xx))
            for (i in seq_len(nrow(xx)))
                A[i, ] <- zero(xx[i, ])
            A / rowSums(A)
        }
        W <- snfViewNorm(distData[[1]])
        W <- (W + t(W)) / 2
        W <- snfDominateset(W, min(K, nPatients - 1))
        W <- (W + t(W)) / 2
        cat("NOTE: single data type ('", paste(dataTypes, collapse = "."),
            "'): SNF fusion needs >= 2 views (SNFtool::SNF divides by the ",
            "number of other views); using the view's own K-NN similarity ",
            "graph, processed by SNF's own per-view pipeline (row ",
            "normalization + symmetrization + dominateset) (O26)\n",
            sep = "")
    }

    ### --- survival analysis --- ###
    library("survival")
    library("coxphf")

    ## coxfor: all = fit cox for every k in the range (the frozen
    ## behavior), best = keep only the best-AIC k in the stats table,
    ## none = clustering only (no stats rows)
    coxfor <- vilon_check_choice("coxfor", cfgTable$coxfor,
                                 c("all", "best", "none"))

    ## don't trust Firth cox when there are warnings
    opt.prev <- options(warn=2)
    ## test for the optimal #C
    fits <- list(int=list())
    ## O27: per-cn full-network cluster tables + fit-set sizes (the fit
    ## set is a clinical-data subset of the network; step5 computes the
    ## N_eff survival-cohort variant from fitSize and the full-network
    ## variant from fullSize)
    fullTab <- list(); fitN <- list()
    kmin <- as.numeric(cfgTable$kmin)
    kmax <- as.numeric(cfgTable$kmax)
    ## O10: clamp the cluster range to the patient count
    topC <- min(kmax, max(kmin, nPatients - 1))
    cns <- if (kmin <= topC) kmin:topC else integer(0)
    for (cn in cns) {
        comm.SNF.int <- spectralClustering(W, cn)
        comm.SNF <- data.frame(sample = colnames(distData[[1]]), int = comm.SNF.int)
        rownames(comm.SNF) <- comm.SNF$sample
        write.table(comm.SNF, file=paste0(results, "/integrated_stratification_SNF.", cn, ".clusters.csv"), row.names=F, sep=",", dec=".", quote=F)

        if (hasClinical && length(fitPats) > 0) {
            ## make sure both objects have the same patient order; the
            ## fit set is the network patients with a usable survival
            ## row.  Patients without one stay in the network and in the
            ## cluster CSVs and are excluded from the survival fits
            ## (replaces the old hard stop on missing clinical rows).
            dat <- clinTemplate[fitPats, ]
            ## comm.SNF$int is a nameless vector: index via the row names
            dat$int <- comm.SNF$int[match(fitPats, rownames(comm.SNF))]
            ## refactor to the factor with most patients
            dat$intF <- as.factor(dat$int);
            maxSam <- which(table(dat$int) == max(table(dat$int)))
            dat$intF <- relevel(dat$intF, ref=maxSam[1])

            ## save clustered clinical data for KM curves in step5
            save(dat, file=paste0("./snf.clusters.", cn, ".Rda"))
            ## O27: the survival-cohort size (nrow of the fit set) and
            ## the FULL-network stratum table (the de-novo cohort)
            fitN[[cn]] <- nrow(dat)
            fullTab[[cn]] <- table(comm.SNF.int)

            ## zero-event (or single-patient) cohorts cannot fit a cox
            ## model; store an explicit try-error slot (O10)
            nevent.fit <- sum(dat$censor)
            if (coxfor != "none" && nevent.fit > 0 && nrow(dat) > 1) {
                rownames(dat) <- NULL # E1: keep barcode rownames out of coxphf
                fits[['int']][[cn]] <- list(try(coxphf(Surv(time, status)~intF, data=dat)));
            } else {
                fits[['int']][[cn]] <- list(try(stop("cox fit skipped: no survival events in the fit set")))
            }
            fits[['int']][[cn]][[2]] <- table(dat$intF)
        }
    }

    if (hasClinical && length(fitPats) > 0) {
        options(opt.prev);  ## revert to as before

        ## O13: the production BIC penalty uses the number of events in
        ## the FULL clinical template (all rows), not just the fit set
        nevent <- sum(clinTemplate$censor)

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
        ## a cohort with no significant model still gets a (0-row)
        ## stats table with the full schema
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
                                refSizeFull=character(),
                                grSizeFull=character(),
                                stringsAsFactors=FALSE)
        ## 0-row-safe: a bare scalar into a 0-row data frame errors
        stats$fullSize <- rep(nPatients, nrow(stats)) # O8
        met <- 'SNF'
        stats$meth <- rep(met, nrow(stats))
        stats$met <- rep(met, nrow(stats)) # O5: step5 reads d$met

        dTypes <- paste(dataInt, collapse = ".")
        rdaNam <- paste0(can, "_", dTypes, "-int.", met)
        save(stats, file=paste0(rdaNam, ".Rda"))
        cat("Step 4 - SNF stratification - done (", nrow(stats),
            "model row(s) in ", rdaNam, ".Rda)\n")
    } else if (hasClinical) {
        cat("Step 4 - SNF stratification - done (no network patient has ",
            "usable survival data: cluster CSVs only, no stats table)\n")
    } else {
        cat("Step 4 - SNF stratification - done (no clinical data:",
            "cluster CSVs only, no stats table)\n")
    }
}
