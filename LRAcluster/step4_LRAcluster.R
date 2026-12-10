##########################
## step4: LRAcluster stratification (merged)
##
## Low-rank approximation clustering (LRAcluster) over all data types
## (rnaseq as poisson view after TMM/voom, every other type as a
## gaussian view after scaling), k-means clustering of the latent
## coordinates for every k in the configured range, and Firth cox
## survival tests of the groups.
##
## Artifacts (in the working root):
##     results/integrated_stratification_LRA.<k>.clusters.csv
##     lra.clusters.<k>.Rda              (clustered clinical data for
##                                        step5's KM curves; clinical only)
##     <can>_<dataTypes>-int.LRAcluster.Rda (stats table; clinical only)
##
## Usage:
##     Rscript LRAcluster/step4_LRAcluster.R
##
##   Run FROM the working root (the directory holding the single
##   meta.T.comPatients.<can>.rda and the combined rda) -- the frozen
##   version only worked from inside the LRAcluster/ folder; the merged
##   one sources the LRA functions from the code root (VILON_ROOT or
##   the CWD, see vilon_common.R).  Nothing is hard-coded: the cancer
##   type, the data types, the clustering range (kmin/kmax, clamped to
##   min(kmax, n-1)), the significance thresholds (pmodel/ppairwise),
##   the coxfor toggle and the method toggle (lra) all come from the
##   step1 meta rda.  Clinical data is optional: without it the
##   stratification still runs (cluster CSVs), but no KM rdas / stats
##   table are written.
##
##   clustfor selects the patients entering the de-novo clustering:
##   clinical (default) = the pre-filtered clinical subset (the frozen
##   behavior; bit-identical on complete-clinical cohorts), full = every
##   data patient (the survival analysis is then restricted to the
##   clustered patients with usable survival data, with an explicit
##   NOTE).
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

if (vilon_check_choice("lra", cfgTable$lra, c("lra", "none")) != "lra") {
    cat("LRAcluster disabled (config key lra=none); nothing to do.\n")
} else {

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
        clinical <- clinical[!is.na(clinical$time), ]
        clinical <- clinical[!is.na(clinical$censor), ]
        clinical <- clinical[!clinical$time <= 0, ]
        rownames(clinical) <- clinical$sample
    }

    ## common patients: clinical (when present) intersected with the
    ## columns of EVERY data type (LRA fuses all of them)
    samAll <- colnames(Data[[paste0(dataTypes[1], "T")]])
    for (type in dataTypes)
        samAll <- intersect(samAll, colnames(Data[[paste0(type, "T")]]))
    ## clustfor (frozen in the meta by step1): which patients enter the
    ## de-novo clustering.  clinical = the pre-filtered clinical subset
    ## (the frozen behavior, bit-identical on complete-clinical
    ## cohorts); full = every data patient.
    clustfor <- vilon_check_choice("clustfor", cfgTable$clustfor,
                                   c("clinical", "full"))
    if (hasClinical) {
        clinical <- align_clinical(clinical, samAll)
        clinTemplate <- clinical[intersect(rownames(clinical), samAll), ]
        complete <- if (clustfor == "full") samAll
                    else intersect(rownames(clinTemplate), samAll)
    } else {
        complete <- samAll
    }
    nPatients <- length(complete)
    if (nPatients < 2)
        stop("LRAcluster needs at least 2 patients (found ", nPatients, ")")
    cat("Common patients across", length(dataTypes), "data types:",
        nPatients, "\n")

    ## fit set: the clustered patients with a usable survival row.  In
    ## clinical mode this is the whole network (the frozen behavior); in
    ## full mode it is the intersection with the pre-filtered clinical
    ## rows.
    fitPats <- if (hasClinical) intersect(complete, rownames(clinTemplate))
               else complete
    if (hasClinical && length(fitPats) < nPatients)
        cat("NOTE: LRAcluster survival analysis restricted to",
            length(fitPats), "of", nPatients, "clustered patient(s) ",
            "with usable survival data\n")

    dataInt <- dataTypes

    ### --- Preprocess the data
    library("SNFtool")
    library("edgeR")

    ## as for VLN: rnaseq goes through TMM/voom (poisson view), every
    ## other type is z-score scaled (gaussian view).  lapply (O9):
    ## sapply collapsed identically-shaped type matrices into a 3-D
    ## array and LRAcluster() stopped with "the input data must be a
    ## list!"
    library("preprocessCore")
    data <- lapply(dataTypes, function(d) {
        if (d == "rnaseq") {
            m <- DGEList(counts = Data[[paste0(d, "T")]][, complete])
            m <- calcNormFactors(m)
            v <- voom(m, design = NULL, plot = FALSE)
            2^v$E # positives
        } else {
            scale(Data[[paste0(d, "T")]][, complete])  # log2 values, negatives included
        }
    })
    names(data) <- dataTypes

    ### --- Run LRAcluster (functions sourced from the code root)
    for (f in c("LRAcluster.R", "poisson.R", "gaussian.R", "binary.R", "na.R"))
        source(file.path(vilon_lra_dir(), "R", f))

    ### --- survival analysis
    library("survival")
    library("coxphf")

    ## coxfor: all = fit cox for every k in the range (the frozen
    ## behavior), best = keep only the best-AIC k in the stats table,
    ## none = clustering only (no stats rows)
    coxfor <- vilon_check_choice("coxfor", cfgTable$coxfor,
                                 c("all", "best", "none"))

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

    ## run LRAcluster
    ## O26 (2026-12-10, epu25p389): the preprocess above already fixes
    ## the view contract -- rnaseq goes through TMM/voom (poisson view),
    ## EVERY other type is z-score scaled (gaussian view).  The frozen
    ## map only named rnaseq/meth/cnvsnp, so any other type name (e.g.
    ## humannrelab, the first single-type cohort to reach this stage)
    ## fell to NA and LRAcluster() stopped with "unknown type NA".
    ## Derive the view from the same rule as the preprocess (identical
    ## for the frozen trio: rnaseq -> poisson, meth/cnvsnp -> gaussian).
    types <- ifelse(dataTypes == "rnaseq", "poisson", "gaussian")
    if (!all(dataTypes %in% c("rnaseq", "meth", "cnvsnp")))
        cat("NOTE: LRAcluster view for type(s) '",
            paste(setdiff(dataTypes, c("rnaseq", "meth", "cnvsnp")),
                  collapse = ","), "' = gaussian (the non-rnaseq ",
            "preprocess rule; the frozen map only named rnaseq/meth/",
            "cnvsnp, O26)\n", sep = "")
    ## deterministic: LRAcluster()'s iterations consume RNG (runif jitter
    ## in LRAcluster.func.R), so without a seed the latent coordinates
    ## differ between fresh R processes.  Same seed as step4_ViLoN /
    ## step4_SNF.
    set.seed(19340314)
    rlist <- LRAcluster(data = data, types = types, names = names(data),
                        dimension = 2)

    ## test multiple cluster numbers
    for (cn in cns) {
        ## deterministic kmeans initialization: kmeans() draws a random
        ## start from the global RNG stream, so seed per cn (same seed
        ## for every cn, mirroring step4_ViLoN / step4_SNF)
        set.seed(19340314)
        ## cluster patients based on the LRAcluster results
        rclust <- kmeans(t(rlist$coordinate), cn)
        outClusters <- data.frame(sample = names(rclust$cluster),
                                  int = unname(rclust$cluster))
        write.table(outClusters, file=paste0(results, "/integrated_stratification_LRA.", cn, ".clusters.csv"), row.names=F, sep=",", dec=".", quote=F)
        if (hasClinical && length(fitPats) > 0) {
            if (clustfor == "full") {
                ## fit set: the clustered patients with a usable survival
                ## row.  Patients without one stay in the network and in
                ## the cluster CSVs and are excluded from the survival fits.
                dat <- clinTemplate[fitPats, ]
                dat$int <- as.numeric(rclust$cluster[fitPats])
            } else {
                dat <- clinTemplate[names(rclust$cluster), ] # make sure both objects have the same patient order
                dat$int <- as.numeric(rclust$cluster)
            }

            ## refactor to the factor with most patients
            dat$intF <- as.factor(dat$int);
            maxSam <- which(table(dat$int) == max(table(dat$int)))
            dat$intF <- relevel(dat$intF, ref=maxSam[1])

            ## save clustered clinical data for KM curves in step5
            save(dat, file=paste0("./lra.clusters.", cn, ".Rda"))
            ## O27: the survival-cohort size (nrow of the fit set) and
            ## the FULL-network stratum table (the de-novo cohort)
            fitN[[cn]] <- nrow(dat)
            fullTab[[cn]] <- table(rclust$cluster)

            ## zero-event (or single-patient) cohorts cannot fit a cox
            ## model; store an explicit try-error slot (O10)
            nevent.cn <- sum(dat$censor)
            if (coxfor != "none" && nevent.cn > 0 && nrow(dat) > 1) {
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
        met <- 'LRAcluster'
        stats$meth <- rep(met, nrow(stats))
        stats$met <- rep(met, nrow(stats)) # O5: step5 reads d$met

        dTypes <- paste(dataInt, collapse = ".")
        rdaNam <- paste0(can, "_", dTypes, "-int.", met)
        save(stats, file=paste0("./", rdaNam, ".Rda"))
        cat("Step 4 - LRAcluster stratification - done (", nrow(stats),
            "model row(s) in ", rdaNam, ".Rda)\n")
    } else if (hasClinical) {
        cat("Step 4 - LRAcluster stratification - done (no clustered ",
            "patient has usable survival data: cluster CSVs only, no ",
            "stats table)\n")
    } else {
        cat("Step 4 - LRAcluster stratification - done (no clinical data:",
            "cluster CSVs only, no stats table)\n")
    }
}
