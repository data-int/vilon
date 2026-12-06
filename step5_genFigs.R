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
##                                                the filter
##     results/nonesig.txt                     -- no-op marker, otherwise
##     results/km_best_<met>.png               -- kmfor = best (default)
##     results/km_all_<met>.<cn>.png           -- kmfor = all
##     results/comparison.png                  -- trade-off figure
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
    dd <- data.frame(log2HR = as.numeric(unlist(strsplit(as.character(d$log2HRs), ", "))))
    dd$grSize <- as.numeric(unlist(sapply(strsplit(d$grSize, ", "), function(r) r[-1])))
    dd$fullSize <- rep(d$fullSize, sapply(strsplit(as.character(d$log2HRs), ", "), length))
    dd$met <- rep(d$met, sapply(strsplit(as.character(d$log2HRs), ", "), length))
    dd$model <- rep(d$model, sapply(strsplit(as.character(d$log2HRs), ", "), length))
    dd$cn <- rep(d$cn, sapply(strsplit(as.character(d$log2HRs), ", "), length))
    dd$AIC <- rep(d$AIC, sapply(strsplit(as.character(d$log2HRs), ", "), length))
    dd$id <- rep(d$id, sapply(strsplit(as.character(d$log2HRs), ", "), length))
    dd$absHR <- round(2^abs(dd$log2HR), 2)
    dd$prod <- round((dd$absHR - 1) * dd$grSize, 2) / dd$fullSize * 1000
    dd$refSize <- as.numeric(unlist(sapply(strsplit(d$grSize, ", "),
        function(r) {
            len <- length(r)
            rep(gsub("]", "", gsub("\\[", "", r[1])), len - 1)
        })))
    dd$pctSig <- rep(d$pctSig, sapply(strsplit(as.character(d$log2HRs), ", "), length))
    dd$q.model <- rep(d$q, sapply(strsplit(as.character(d$log2HRs), ", "), length))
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
        litProd <- litProd[litProd$q < 0.05, ]
        cat("Literature benchmark:", nrow(litProd), "row(s) with q < 0.05",
            "from", litbench, "\n")
    }

    ## -- the summary table --
    tabSel <- c("met", "model", "cn", "q", "q.model", "AIC", "grSize",
                "refSize", "fullSize", "absHR", "log2HR", "prod")
    tabSav <- dd[, tabSel]
    if (!is.null(litProd))
        tabSav <- rbind(tabSav, litProd[, tabSel])
    tabFile <- file.path(results, "significant_model_results.csv")
    write.table(tabSav[order(-tabSav$prod), ], tabFile,
                sep = ",", row.names = FALSE, quote = FALSE)
    cat("Saved", tabFile, "(", nrow(tabSav), "row(s))\n")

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
    sel <- c("met", "model", "cn", "q", "id", "absHR", "log2HR", "grSize",
             "prod", "refSize", "fullSize")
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
    fileName <- file.path(results, "comparison.png")
    png(fileName, width = widthInInch, height = heightInInch, type = "cairo")
    on.exit(dev.off(), add = TRUE)

    par(mar = c(6, 5, 5, 1))
    plot((ddd$grSize / ddd$fullSize * 100)[msel],
         (100 * (ddd$absHR - 1))[msel],
         ylim = c(0, ymax),
         xlim = c(0, 50),
         pch = pchs,
         cex = sqrt(ddd$prod / 100)[msel],
         col = "black",
         main = "Patient-stratification trade offs\nPatient numbers vs Risk prediction",
         sub = "symbol size = product-score",
         xlab = "affected patient numbers [%]",
         ylab = "relative risk change [%]",
         cex.axis = 1.3, cex.lab = 1.3, cex.sub = 1.2)
    mtext(" \n colours symbolize best models", 1, 5, cex = 1.2)

    ## mark the highest products per method
    ddd.best <- c()
    for (met in unique(ddd$met)) {
        d <- ddd[ddd$met == met, ]
        ddd.best <- rbind(ddd.best, d[d$prod == max(d$prod), ])
    }
    ## M2: points() on the empty best-set (ddd is non-empty here, but the
    ## guard is what the frozen code lacked)
    if (nrow(ddd.best) > 0)
        points(x = (ddd.best$grSize / ddd.best$fullSize * 100),
               y = (100 * (ddd.best$absHR - 1)),
               cex = sqrt(ddd.best$prod / 100),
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

    if (kmfor == "none")
        cat("Step 5 - done (", nrow(dd), "significant facet row(s); table + ",
            "comparison figure in ", results, ")\n")
    else
        cat("Step 5 - done (", nrow(dd), "significant facet row(s); table + ",
            "KM curves + comparison figure in ", results, ")\n")
}

step5()
