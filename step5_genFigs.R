##########################
## step5: significant-model summary + figures (merged)
##
## Binds the step4 stats tables, expands them to one row per significant
## facet, BH-adjusts the facet p-values per method, applies the
## configured significance filter, and writes the summary table, the
## Kaplan-Meier curves and the trade-off figure.
##
## Artifacts (in the working root):
##     results/significant_model_results.csv   -- when a model clears
##                                                the filter: the
##                                                survival cohort (fit
##                                                set) -- the original
##                                                12 column names + the
##                                                facet/stratum name in
##                                                column 1
##     results/significant_model_results_full.csv -- the same schema on
##                                                the full de-novo
##                                                network, only when the
##                                                fit set is a proper
##                                                subset of the network
##     results/nonesig.txt                     -- no-op marker, otherwise
##     results/km_best_<met>.png               -- kmfor = best (default)
##     results/km_all_<met>.<cn>.png           -- kmfor = all
##     results/comparison.png                  -- trade-off figure
##     results/comparison_full.png             -- full-network version,
##                                                same trigger as the
##                                                _full table
##
## Usage:
##     Rscript step5_genFigs.R
##
##   Run FROM the working root (the directory holding the single
##   meta.T.comPatients.<can>.rda).  The cancer type, the KM toggle
##   (kmfor) and the cluster range (kmin/kmax) come from the step1 meta
##   rda; the summary-table significance filter is the frozen main's
##   hard-coded q.model < 0.05 (O14; pmodel only governs step4's model
##   selection into the stats tables).  Clinical data is optional:
##   without it step4 writes no stats tables and this step is a clean
##   no-op.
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
can <- sub("^meta[.]T[.]comPatients[.]", "", sub("[.]rda$", "", metas[1]))
e.meta <- new.env()
load(metas[1], e.meta)
cfgTable <- e.meta$cfgTable

results <- "./results"
dir.create(results, recursive = TRUE, showWarnings = FALSE)

## No-op marker: the frozen scripts reach this state only through an
## accidental rbind error that discards real results (O1-O3); here it is
## the explicit, first-line outcome of every "nothing to summarize" world.
## Line 1 keeps the frozen marker text; line 2 records the reason.
nonesig <- function(reason) {
    fileConn <- file(file.path(results, "nonesig.txt"))
    writeLines(c("No significant model found.", reason), fileConn)
    close(fileConn)
    cat("Step 5 - done (no significant model:", reason, ")\n")
}

step5 <- function() {
    ## -- step4 stats tables: <can>_<dataTypes>-int.<met>.Rda --
    ## (step4 writes them only when clinical data is present)
    statsFiles <- list.files(".",
                             pattern = "^.*-int[.][A-Za-z0-9]+[.]Rda$")
    if (length(statsFiles) == 0)
        return(nonesig(paste0("no stats tables present (step4 writes them ",
                              "only with clinical data)")))

    bindStats <- list()
    for (f in statsFiles) {
        e <- new.env(); load(f, envir = e)
        st <- get("stats", envir = e)
        if (is.data.frame(st)) bindStats[[f]] <- st
    }
    d <- tryCatch(
        if (length(bindStats) > 1) do.call(rbind, bindStats) else bindStats[[1]],
        error = function(cond) {
            cat("Binding the stats tables failed:\n")
            message(cond)
            NULL
        })
    ## O2: the frozen `d$id<-seq(NROW(d))` crashed when d was the scalar
    ## NA from the rbind tryCatch ($ on an atomic); a 0-row frame (a
    ## zero-event cohort) hits the seq(NROW()) = seq(0) = c(1,0) trap.
    ## Both worlds are explicit no-ops here.
    if (!is.data.frame(d) || nrow(d) == 0)
        return(nonesig(paste0("the stats tables contain no model rows ",
                              "(zero-event or no cox fit)")))

    d$id <- seq_len(nrow(d))

    ## -- expand to one row per significant facet (frozen math) --
    ## rows with an empty log2HRs (nSig = 0) expand to zero rows
    ## (strsplit("") is zero-length, so every per-facet vector below
    ## stays aligned with the log2HR column)
    nFacets <- sapply(strsplit(as.character(d$log2HRs), ", "), length)
    dd <- data.frame(log2HR = as.numeric(unlist(strsplit(as.character(d$log2HRs), ", "))))
    ## O27: the facet name (the stats' space-separated facs field, same
    ## order as log2HRs) -- previously the rows were only identifiable
    ## by matching grSize against the stratum table
    dd$facet <- unlist(strsplit(as.character(d$facs), " "))
    dd$grSize <- as.numeric(unlist(sapply(strsplit(d$grSize, ", "), function(r) r[-1])))
    dd$fullSize <- rep(d$fullSize, nFacets)
    dd$met <- rep(d$met, nFacets)
    dd$model <- rep(d$model, nFacets)
    dd$cn <- rep(d$cn, nFacets)
    dd$AIC <- rep(d$AIC, nFacets)
    dd$id <- rep(d$id, nFacets)
    ## O27: the two N_eff populations.  fitSize = the patients entering
    ## the survival analysis (the fit set -- a clinical-data subset of
    ## the network since clustfor=full); fullSize = the whole de-novo
    ## network.  grSizeFull / refSizeFull are the same strata in the
    ## full network.  Stats tables written before O27 lack the columns:
    ## in the frozen world fit set == network, so fullSize is the exact
    ## fitSize fallback and the full-network strata ARE the fit-set
    ## strata (exact fallback, no value change).
    if ("fitSize" %in% names(d))
        dd$fitSize <- rep(as.numeric(d$fitSize), nFacets)
    else
        dd$fitSize <- as.numeric(dd$fullSize)
    if ("refSizeFull" %in% names(d))
        dd$refSizeFull <- rep(as.numeric(d$refSizeFull), nFacets)
    else
        dd$refSizeFull <- rep(NA_real_, sum(nFacets))
    if ("grSizeFull" %in% names(d))
        dd$grSizeFull <- as.numeric(unlist(strsplit(as.character(d$grSizeFull), ", ")))
    else
        dd$grSizeFull <- dd$grSize
    ## O27: the hazard-ratio math stays on the PAPER's rounded HR:
    ## absHR = round(2^|log2HR|, 2) from the stats table's 2-dp log2HRs
    ## is exactly the value Eq. 1 was fed when the paper's tables were
    ## generated (the frozen pipeline is the reproduction), so the
    ## frozen numbers are reproduced bit-exactly -- on pre-O27 tables
    ## AND on O27 tables.  Computing from the unrounded coefficients
    ## instead is NOT reproduction-preserving: for epu25p389 intF3 the
    ## full-network N_eff would move 95 -> 96 (0.79*47/388*1000 =
    ## 95.70 vs 0.79345*47/388*1000 = 96.11, exact log2HR -0.842703).
    dd$absHR <- round(2^abs(dd$log2HR), 2)
    hrE <- dd$absHR
    ## O27: prod = N_eff on the SURVIVAL cohort (Ng and N both from the
    ## fit set -- the frozen math mixed Ng from the fit set with N from
    ## the full network, which is invisible only when fit set ==
    ## network); prodFull = N_eff on the FULL de-novo network.
    dd$prod <- round((hrE - 1) * dd$grSize, 2) / dd$fitSize * 1000
    dd$prodFull <- if (is.null(dd$grSizeFull) ||
                       all(is.na(dd$grSizeFull)))
        rep(NA_real_, nrow(dd))
        else round((hrE - 1) * dd$grSizeFull, 2) / dd$fullSize * 1000
    dd$refSize <- as.numeric(unlist(sapply(strsplit(d$grSize, ", "),
        function(r) {
            len <- length(r)
            rep(gsub("]", "", gsub("\\[", "", r[1])), len - 1)
        })))
    dd$pctSig <- rep(d$pctSig, nFacets)
    dd$q.model <- rep(d$q, nFacets)
    ## we look at cn=kmin..kmax, integrated, adjusted p-value relevant
    dd$p <- as.numeric(unlist(strsplit(d$pFacs, ", ")))

    if (nrow(dd) == 0)
        return(nonesig("no model has a significant facet (all log2HRs empty)"))

    ## -- adjust the facet p-values per method --
    ## O3: the frozen code rbind'd the 15-col adjusted subsets back with
    ## the untouched 19/20-col full tables (column mismatch -> error ->
    ## "no significant model" with the real results thrown away).  Here
    ## only the per-method subsets (all the same columns) are rbind'd.
    adjusted.res <- list()
    for (met in unique(dd$met)) {
        dat <- dd[dd$met == met, ]
        dat$q <- p.adjust(as.numeric(dat$p), method = "BH")
        adjusted.res[[met]] <- dat
    }
    dd <- if (length(adjusted.res) > 1) do.call(rbind, adjusted.res)
          else adjusted.res[[1]]

    ## -- significance filter (frozen main hard-coded 0.05) --
    ## O14: the frozen web main filtered the summary table on
    ## q.model < 0.05 regardless of the configured pmodel (pmodel only
    ## governs step4's model selection into the stats tables).  The
    ## production THCA all.tab (13 rows) is exactly the 0.05-filtered
    ## view of the stats tables (e.g. the k=7/k=9 models with
    ## q.model > 0.05 stay in the stats Rda but not in the table).
    ## CMP_TEST_NONSIGNIF is a test backstop so the harness can execute
    ## the result block even when nothing clears the filter.
    dd <- dd[as.numeric(dd$q.model) < 0.05 |
             Sys.getenv("CMP_TEST_NONSIGNIF") == "1", ]
    if (nrow(dd) == 0)
        return(nonesig("no model clears the significance filter (q.model < 0.05)"))

    ## O1: the frozen `if (!is.na(dd))` tested is.na() on a data.frame
    ## (a logical matrix) and errored in EVERY world where models were
    ## found; the guard above makes this the explicit significant path.
    dd <- dd[order(-dd$prod), ]
    dd$AIC <- floor(as.numeric(dd$AIC))
    dd$q <- round(dd$q, 3)
    dd$q.model <- round(as.numeric(dd$q.model), 3)
    dd$prod <- floor(dd$prod)
    dd$prodFull <- floor(dd$prodFull)

    ## -- optional literature benchmark (OPT-IN) --
    ## Frozen main had this hard-wired ON (the TCGA ccRCC "Cell 2014"
    ## reference rows); the merged default is 'none'.  litbench names a
    ## table in the code root's literature/ dir; its q < 0.05 rows are
    ## appended to the summary table and plotted as 'clinical' reference
    ## points in the trade-off figure (frozen-main semantics: AIC NA,
    ## q.model <- q, ids extended beyond the facet rows).
    litProd <- NULL
    ## keys added to the contract after a meta rda was written are absent
    ## there; an absent opt-in key means the default ('none')
    litbench <- if ("litbench" %in% names(cfgTable))
        trimws(as.character(cfgTable$litbench)) else "none"
    if (litbench != "none") {
        litFile <- vilon_literature_file(litbench)
        if (!file.exists(litFile))
            stop("litbench table not found: ", litFile,
                 " (expected in the code root's literature/ directory)")
        litProd <- read.table(litFile, sep = "\t", header = TRUE,
                              stringsAsFactors = FALSE)
        litProd$id <- (max(dd$id) + 1):(max(dd$id) + nrow(litProd))
        litProd$AIC <- NA
        litProd$q.model <- litProd$q
        ## O27: the literature tables predate the N_eff columns; the
        ## reference rows carry NA (they are plotted with pch 0)
        for (cl in c("facet", "fitSize", "refSizeFull", "grSizeFull",
                     "prodFull"))
            if (!cl %in% names(litProd)) litProd[[cl]] <- NA
        litProd <- litProd[litProd$q < 0.05, ]
        cat("Literature benchmark:", nrow(litProd), "row(s) with q < 0.05",
            "from", litbench, "\n")
    }

    ## -- the summary tables (split by population) --
    ## O27c: each table keeps the ORIGINAL pipeline's 12 column names,
    ## with the facet/stratum name prepended as column 1 -- a frozen
    ## cohort (fit set == network) reproduces the frozen table exactly
    ## in columns 2-13.  The PRIMARY table carries the SURVIVAL-cohort
    ## values: grSize/refSize are the fit-set strata, fullSize is the
    ## fit-set size, prod = N_eff on the fit set (the primary score:
    ## table order + symbol size).  When the two populations differ
    ## (same trigger as comparison_full.png) the _full table mirrors
    ## the same schema on the FULL de-novo network: grSize/refSize are
    ## the full-network strata, fullSize is the network size, prod =
    ## N_eff on the full network.  absHR = round(2^|log2HR|, 2) on the
    ## stats table's 2-dp log2HRs in both (the paper's rounded math --
    ## see the N_eff block above; the log2HR column keeps the frozen
    ## 2-dp display).  The literature reference rows belong to the
    ## PRIMARY table only: their strata are relative to their own
    ## cohorts, not to this run's network (and they stay invisible in
    ## the figures in both versions -- frozen semantics, pch 0).
    tabSel <- c("facet", "met", "model", "cn", "q", "q.model", "AIC",
                "grSize", "refSize", "fullSize", "absHR", "log2HR",
                "prod")
    fitTab <- dd[, tabSel]
    fitTab$fullSize <- as.numeric(dd$fitSize)
    if (!is.null(litProd))
        fitTab <- rbind(fitTab, litProd[, tabSel])
    tabFile <- file.path(results, "significant_model_results.csv")
    write.table(fitTab[order(-fitTab$prod), ], tabFile,
                sep = ",", row.names = FALSE, quote = FALSE)
    cat("Saved", tabFile, "(", nrow(fitTab), "row(s))\n")
    ## the full-network mirror (facet rows only): written, like the
    ## full-network figure, only when the fit set is a proper subset
    ## of the network
    popFull <- any(!is.na(dd$fitSize) & dd$fitSize != dd$fullSize)
    if (popFull) {
        fullTab <- dd[, tabSel]
        fullTab$grSize <- as.numeric(dd$grSizeFull)
        fullTab$refSize <- as.numeric(dd$refSizeFull)
        fullTab$prod <- as.numeric(dd$prodFull)
        tabFullFile <- file.path(results,
                                 "significant_model_results_full.csv")
        write.table(fullTab[order(-fullTab$prod), ], tabFullFile,
                    sep = ",", row.names = FALSE, quote = FALSE)
        cat("Saved", tabFullFile, "(", nrow(fullTab), "row(s))\n")
    }

    ## -- Kaplan-Meier curves --
    kmfor <- vilon_check_choice("kmfor", cfgTable$kmfor,
                                c("all", "best", "none"))
    if (kmfor != "none") {
        library("survminer")
        library("survival")
        metTypes <- unique(dd$met)
        ## O6: step4 saves <vilon|snf|lra>.clusters.<cn>.Rda, but the
        ## frozen code loaded tolower(met) ("lracluster" != "lra")
        kmPrefix <- function(met)
            c(ViLoN = "vilon", SNF = "snf", LRAcluster = "lra")[met]
        cnsCfg <- as.numeric(cfgTable$kmin):as.numeric(cfgTable$kmax)
        ## step4 clamps the cluster range to the run's n-1, so iterate
        ## only over the cn whose cluster rda actually exists
        cnsOf <- function(met) {
            have <- as.numeric(sub(paste0("^", kmPrefix(met),
                                          ".clusters.([0-9]+)[.]Rda$"), "\\1",
                list.files(".", pattern = paste0("^", kmPrefix(met),
                                                 ".clusters.[0-9]+[.]Rda$"))))
            cns <- intersect(sort(cnsCfg), sort(have))
            if (length(cns) < length(cnsCfg))
                cat("NOTE: kmfor=all restricted to the run's clamped range ",
                    paste(cns, collapse = ","), "(config asks for ",
                    paste(cnsCfg, collapse = ","), ")\n")
            cns
        }
        plotKm <- function(met, cn, best) {
            f <- paste0("./", kmPrefix(met), ".clusters.", cn, ".Rda")
            if (!file.exists(f)) {
                cat("NOTE: no ", f, " -- skipping the KM curve for ",
                    met, " cn=", cn, "\n", sep = "")
                return(invisible(NULL))
            }
            kmData <- new.env(); load(f, kmData)
            ## ggsurvplot re-evaluates fit$call$data from OUTSIDE this
            ## function's frame (the frozen linear script hid this by
            ## having kmData as a top-level variable) -- expose it
            ## globally for the plot's lifetime
            assign("kmData", kmData, envir = globalenv())
            on.exit(rm("kmData", envir = globalenv()), add = TRUE)
            nam <- "int"
            sfit <- survfit(Surv(time, status) ~ intF, data = kmData$dat)
            nGroups <- max(as.numeric(kmData$dat$intF))
            colPalette <- rainbow(nGroups)
            X11.options(type = "dbcairo")
            widthInInch <- 3 * 230
            heightInInch <- 3 * 210
            fileName <- paste0(results, if (best)
                paste0("/km_best_", met, ".png")
                else paste0("/km_all_", met, ".", cn, ".png"))
            png(fileName, width = widthInInch, height = heightInInch,
                type = "cairo")
            on.exit(dev.off(), add = TRUE)
            print(ggsurvplot(sfit, conf.int = FALSE, pval = TRUE,
                             pval.method = TRUE, risk.table = FALSE,
                             palette = colPalette,
                             title = paste0("Kaplan-Meier Curve for ", met,
                                             ", nClusters: ", cn)))
        }
        if (kmfor == "all") {
            cat("Generating KM curves for all models.\n")
            for (met in metTypes) {
                bestCn <- dd[dd$met == met, ]$cn[1]
                for (cn in cnsOf(met))
                    plotKm(met, cn, best = (as.character(cn) == bestCn))
            }
        } else {
            cat("Generating KM curves for best models.\n")
            for (met in metTypes)
                plotKm(met, dd[dd$met == met, ]$cn[1], best = TRUE)
        }
    }

    ## -- the trade-off figure --
    ## O27: the figure is population-specific: x = the affected fraction
    ## of THAT population, symbol size = that population's N_eff, the
    ## colored best-model mark = the argmax of that N_eff.  Always the
    ## SURVIVAL-cohort version (the primary N_eff; the frozen
    ## comparison.png -- bit-identical in the frozen world where fit
    ## set == network).  When the fit set is a proper subset of the
    ## network (partial clinical data) the FULL-network version is
    ## drawn as well (comparison_full.png); when the two populations
    ## coincide the second figure would be a duplicate and is not
    ## written.
    sel <- c("met", "model", "cn", "q", "id", "absHR", "log2HR", "grSize",
             "prod", "refSize", "fullSize", "fitSize", "grSizeFull",
             "prodFull")
    ddd <- dd[, sel]
    if (!is.null(litProd))
        ddd <- rbind(ddd, litProd[, sel])
    ddd <- ddd[order(-ddd$prod), ]

    ## factor levels: the canonical methods first, then whatever the
    ## (optional) literature table contributes (frozen main hard-coded
    ## c('ViLoN','SNF','LRAcluster','clinical') / c('int','tcga14_*'))
    canMets <- c("ViLoN", "SNF", "LRAcluster")
    combs <- data.frame(
        met = factor(ddd$met,
                     levels = c(canMets, setdiff(unique(ddd$met), canMets))),
        mod = factor(ddd$model, levels = c("int",
                                           setdiff(unique(ddd$model), "int"))),
        cn = ddd$cn)
    my.order <- order(combs$met, combs$mod, -as.numeric(combs$cn))
    combs <- combs[my.order, ]
    ddd <- ddd[my.order, ]

    msel <- TRUE
    ## pch 0 (invisible) for the literature 'clinical' met (frozen main);
    ## any other non-canonical met gets NA (no symbol, no warning)
    pchMap <- c(ViLoN = 6, LRAcluster = 1, SNF = 2, clinical = 0)
    pchs <- pchMap[ddd$met]
    ## O4: max() on the empty frame warns (fatal under warn=2); ddd is
    ## non-empty here, but the guard costs nothing
    ymax <- 100 * max(c(0, ddd$absHR)) + 1

    X11.options(type = "dbcairo")
    widthInInch <- 3 * 210
    heightInInch <- 3 * 210

    drawComparison <- function(useFull) {
        popSize <- if (useFull) ddd$fullSize else ddd$fitSize
        popGr <- if (useFull) ddd$grSizeFull else ddd$grSize
        popProd <- if (useFull) ddd$prodFull else ddd$prod
        ## the affected fraction of this population; rows without it
        ## (pre-O27 literature rows lack fitSize/grSizeFull) keep the
        ## full-cohort fraction (frozen semantics)
        xPct <- ifelse(is.na(popSize) | popSize == 0,
                       ddd$grSize / ddd$fullSize * 100,
                       popGr / popSize * 100)
        cex <- sqrt(popProd / 100)
        ## literature rows have no N_eff in the full-network version:
        ## they are invisible anyway (pch 0, NA x) -- keep cex finite
        cex[is.na(cex)] <- 1
        subTxt <- if (useFull)
            "symbol size = N_eff (full network)"
            else "symbol size = N_eff (survival cohort)"
        fileName <- file.path(results, if (useFull)
                                "comparison_full.png" else "comparison.png")
        png(fileName, width = widthInInch, height = heightInInch,
            type = "cairo")
        on.exit(dev.off(), add = TRUE)
        par(mar = c(6, 5, 5, 1))
        plot(xPct[msel],
             (100 * (ddd$absHR - 1))[msel],
             ylim = c(0, ymax),
             xlim = c(0, 50),
             pch = pchs,
             cex = cex[msel],
             col = "black",
             main = "Patient-stratification trade offs\nPatient numbers vs Risk prediction",
             sub = subTxt,
             xlab = "affected patient numbers [%]",
             ylab = "relative risk change [%]",
             cex.axis = 1.3, cex.lab = 1.3, cex.sub = 1.2)
        mtext(" \n colours symbolize best models", 1, 5, cex = 1.2)

        ## mark the highest N_eff per method IN THIS population; a
        ## method with no N_eff here (literature rows in the
        ## full-network figure) contributes no mark
        d2 <- ddd
        d2$selProd <- popProd
        d2$xPct <- xPct
        ddd.best <- c()
        for (met in unique(d2$met)) {
            d <- d2[d2$met == met, ]
            have <- !is.na(d$selProd)
            if (any(have))
                ddd.best <- rbind(ddd.best,
                    d[have & (d$selProd == max(d$selProd, na.rm = TRUE)), ])
        }
        ## M2: points() on the empty best-set (ddd is non-empty here, but the
        ## guard is what the frozen code lacked)
        if (nrow(ddd.best) > 0)
            points(x = ddd.best$xPct,
                   y = (100 * (ddd.best$absHR - 1)),
                   cex = sqrt(ddd.best$selProd / 100),
                   pch = c(25, 24, 15, 21),
                   col = c("magenta", "darkorange1", "cyan", "black"),
                   bg = c("magenta", "darkorange1", "cyan", "black"))

        points(0, 0, col = "black", pch = 20)
        if (!is.null(litProd))
            legend("topright", c("ViLoN", "SNF", "LRAcluster", "reference",
                                 "best model"),
                   pch = c(6, 2, 1, 0, 20), col = c(rep("black", 4), "white"),
                   cex = 1.1)
        else
            legend("topright", c("ViLoN", "SNF", "LRAcluster"),
                   pch = c(6, 2, 1), col = c(rep("black", 3), "white"), cex = 1.1)
        abline(h = 0, lty = "dotted")
        ## dev.off() via on.exit: closes the device on the normal path AND if
        ## plotting errors midway (an explicit dev.off() here would run twice)
    }
    drawComparison(FALSE)
    ## the full-network version under the same trigger as the _full
    ## table (computed above, on dd): any significant facet row with
    ## the fit set a proper subset of the network; literature rows
    ## (fitSize NA) never trigger it
    if (popFull)
        drawComparison(TRUE)

    tabWord <- if (popFull)
        "tables (survival cohort + full network)" else "table"
    figWord <- if (popFull)
        "comparison figures (survival cohort + full network)"
        else "comparison figure"
    if (kmfor == "none")
        cat(paste0("Step 5 - done (", nrow(dd),
                   " significant facet row(s); ", tabWord, " + ", figWord,
                   " in ", results, ")\n"))
    else
        cat(paste0("Step 5 - done (", nrow(dd),
                   " significant facet row(s); ", tabWord,
                   " + KM curves + ", figWord, " in ", results, ")\n"))
}

step5()
