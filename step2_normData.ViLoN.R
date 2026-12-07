##########################
## step2: norm data (merged)
##
## Differential expression for every data type and every patient:
## one patient ("A") vs all other patients ("B1..Bn").  Data types whose
## name matches rna-?seq are treated as count data and go through
## voom/TMM (limma); every other type is z-score scaled and fit with
## limma.  Each patient gets a ranked list (feature ID, posterior P)
## sorted by P (ties by logFC, both decreasing), written to
## <outroot>/normalized/ as
##     <can>.<type>.<method>.<patient>.prior01.P.rnk
##
## Usage:
##     Rscript step2_normData.ViLoN.R [outroot]
##
##   outroot -- directory holding the step1 artifacts (the single
##              meta.T.comPatients.<can>.rda and the combined rda)
##              [default: .]
##
## Nothing is hard-coded: the cancer type, the data types, the voom
## flags and the core count all come from the step1 meta rda.  The code
## root is located via VILON_ROOT or the CWD, see vilon_common.R.
##########################

##########################
## -- load libraries -- ##

## differential expression
library("limma")
library("edgeR")

## parallel execution
library("foreach")
library("doMC")

## -- shared preamble: code root + config contract --
source(file.path(Sys.getenv("VILON_ROOT", unset = getwd()), "vilon_common.R"))

args <- commandArgs(trailingOnly = TRUE)
outroot <- if (length(args) >= 1) args[1] else "."
if (!dir.exists(outroot)) stop("outroot does not exist: ", outroot)

## -- find the step1 meta (one analysis per working dir) --
metas <- dir(outroot, pattern = "^meta[.]T[.]comPatients[.][^.]+[.]rda$")
if (length(metas) != 1)
    stop("Expected exactly one meta.T.comPatients.*.rda in ", outroot,
         " (found ", length(metas), ")",
         if (length(metas)) ": ", paste(metas, collapse = ", "), "")
metafile <- file.path(outroot, metas[1])
can <- sub("^meta[.]T[.]comPatients[.]", "", sub("[.]rda$", "", metas[1]))
cat("Loading", metafile, "\n")
load(metafile)

## cores come from the step1-validated config (carried in the meta)
ncores <- suppressWarnings(as.numeric(cfgTable[["cores"]]))
if (length(ncores) != 1 || is.na(ncores) || ncores < 1)
    stop("meta cfgTable has no usable 'cores' value.")
registerDoMC(ncores)
cat("Using", ncores, "cores\n")

###########################
## -- load functioons -- ##

## DE analysis, RNA-Seq
voomAvsB<-function(counts,adj.method='BY',proportion=0.01) {
    
    m <- counts
    m[is.na(m)] <- 0
    
    samples<-sub('[0-9]+','',colnames(m));
    design<-data.frame(As=ifelse(samples=='A',1,0), Bs=ifelse(samples=='B',1,0));
    rownames(design)<-colnames(m);
    design0<-design;
    use<-apply(design0!=0,1,any);
    design<-design0[use,];
    m<-m[,use];
    cm<-makeContrasts(AvsB=As-Bs, # disease-control
                      levels=design);
    m2 <- m

    dge <- DGEList(counts=m2)
    dge <- calcNormFactors(dge)
    v <- voom(dge,design,plot=FALSE)
    f <- lmFit(v,design, method='robust',maxit=99999); # increase until convergence
    if (!any(names(f)=='Amean')) {
        f$Amean<-rowMeans(m);
    }
    cf<-contrasts.fit(f,cm);
    
    fe <- eBayes(cf, proportion); # prior belief: what proportion of genes differential; default is 0.01
    tf.temp <- topTable(fe,number=Inf,adjust.method=adj.method,sort.by='none')
    ## O16: the old eB=FALSE branch called toptable(cf, ..., genelist=) --
    ## a helper that exists in NO limma release (checked 3.50.1 prod and
    ## 3.56.2 merged) and is unreachable from any call site (all callers
    ## use the default eB=TRUE).  A no-eBayes fit also carries no B
    ## (posterior), which the rank files require, so the branch could
    ## never have produced usable output.  Removed; the guard below now
    ## checks row ORDER, which is what the alignment actually relies on
    ## (topTable has no ID column in any limma version -- the old
    ## tf.temp$ID check was vacuous everywhere).

    len <- dim(m2)[1]
    tf <- data.frame(ID=rownames(m2),
                     logFC=    rep(NA,len),
                     AveExpr=  rep(NA,len),
                     t=        rep(NA,len),
                     P.Value=  rep(NA,len),
                     adj.P.Val=rep(NA,len),
                     B=        rep(NA,len),
                     P=        rep(NA,len));
    tf$logFC=    tf.temp$logFC;
    tf$AveExpr=  cf$Amean;
    tf$t=        tf.temp$t;
    tf$P.Value=  tf.temp$P.Value;
    tf$adj.P.Val=tf.temp$adj.P.Val;
    tf$B=        tf.temp$B;
    tf$P=        exp(tf.temp$B)/(1+exp(tf.temp$B)) # P is the posterior probability
    
    if (!identical(rownames(tf.temp), rownames(cf))) stop('Internal error: topTable row order changed.\n');
    return(tf);
}

### DE analysis, other data types
limmaAvsB<-function(log2_counts,adj.method='BY',proportion=0.01) {
  
  m <- log2_counts
  m[is.na(m)] <- 0

  samples<-sub('[0-9]+','',colnames(m));
  design<-data.frame(As=ifelse(samples=='A',1,0),
                     Bs=ifelse(samples=='B',1,0));
  rownames(design)<-colnames(m);
  design0<-design;
  use<-apply(design0!=0,1,any);
  design<-design0[use,];

  m<-m[,use];

  cm<-makeContrasts(AvsB=As-Bs,
                    levels=design);
  
  m2 <- m
  
  f<-lmFit(m2,design,
           method='robust',maxit=99999  # increase until convergence (no warnings)
           );
  
  if (!any(names(f)=='Amean')) {
    f$Amean<-rowMeans(m);
  }
  cf<-contrasts.fit(f,cm);
  
  fe<-eBayes(cf,
             proportion  # prior belief: what proportion of genes differential; default is 0.01
             );
  tf.temp<-topTable(fe,number=Inf,adjust.method=adj.method,sort.by='none')
  ## O16: see the note in voomAvsB above (dead toptable branch removed).
  
  len <- dim(m2)[1]
  tf <- data.frame(ID=rownames(m2),
                   logFC=    rep(NA,len),
                   AveExpr=  rep(NA,len),
                   t=        rep(NA,len),
                   P.Value=  rep(NA,len),
                   adj.P.Val=rep(NA,len),
                   B=        rep(NA,len),
                   P=        rep(NA,len));
  tf$logFC=    tf.temp$logFC;
  tf$AveExpr=  cf$Amean;
  tf$t=        tf.temp$t;
  tf$P.Value=  tf.temp$P.Value;
  tf$adj.P.Val=tf.temp$adj.P.Val;
  tf$B=        tf.temp$B;
  tf$P=        exp(tf.temp$B)/(1+exp(tf.temp$B)) # P is the posterior probability
  
  if (!identical(rownames(tf.temp), rownames(cf))) stop('Internal error: topTable row order changed.\n');
  return(tf);
}

#######################
## -- main script -- ##

## collect the combined data (name reconstructed from the meta's
## dataTypes; a *.T.comPatients.<can>.rda glob would also match the
## meta file)
cachefile <- file.path(outroot,
    paste0(paste(dataTypes, collapse = "."), ".T.comPatients.", can, ".rda"))
if (!file.exists(cachefile))
    stop("Combined data file not found: ", cachefile)
cat("Loading", cachefile, "\n")
Data <- lapply(cachefile, function(x) mget(load(x)))

## create output directory
outDir  <- file.path(outroot, 'normalized/')
dir.create(outDir, recursive = TRUE, showWarnings = FALSE)

## loop through all data types (NAME-based indexing: the combined rda
## carries one <type>T object per data type; the load order is
## irrelevant)
for (n in nData) {
    
    type <- dataTypes[n]
    useVoom <- dataTypesVoom[n]
    cat("Data type", type,
        ifelse(useVoom > 0,
               "count data for Voom/TMM\n",
               "for no extra normalization (used as loaded)\n"))

    datT     <- Data[[1]][[paste0(type, "T")]]
    datA.All <- datT   # cancer data
    datB.All <- datT   # control data [CANCER]
    
    ## remove duplicated names (unmappable to PWs); can happen for some data types
    datA.All <- datA.All[!duplicated(rownames(datA.All)), ]
    datB.All <- datB.All[!duplicated(rownames(datB.All)), ]

    ## loop through all the cancer donors each
    foreach (nam=colnames(datA.All)) %dopar% {
        
        Donors1 <- nam                                            # 1 cancer sample each, vs
        Donors2 <- colnames(datB.All)[colnames(datB.All) != nam]  # all controls [other CANCERs]

        ## controls data
        datB <- datB.All[, Donors2]
        a <- "B"; b <- 1:length(colnames(datB)); 
        colnames(datB) <- sprintf(paste0(a, "%d"), b)
        
        ## cancer data
        datA <- data.frame(A1=data.frame(datA.All[,Donors1]))
        colnames(datA) <- "A"
        
        ## merge the data
        merged <- cbind(datA, datB)

        ## perform de analysis
        if (useVoom == 1) {
            ## CHECK: input is unloged data!?
            ## set a prior for the calculations
#            testPrior <- voomAvsB(merged)
#            priorTested <- convest(testPrior$P.Val)
            priorTested <-  0.1 # use default, auto sometimes unexpectedly high
            ## calculate statistics
            stats <- voomAvsB(merged, proportion=priorTested)
            method <- "limmaTMMVoom"
        } else {
            ## CHECK: input is loged data!?
            merged <- scale(merged) # normalize
            method <- "scaleLimma"
            ## set a prior for the calculations
#            testPrior <- limmaAvsB(merged)
#            priorTested <- convest(testPrior$P.Val)
            priorTested <-  0.1 # use default, auto sometimes unexpectedly high
            ## calculate statistics
            stats <- limmaAvsB(merged, proportion=priorTested)
        }
        
        ## merge relevant data (if necessary)
        final <- stats

        ## rank the data for the next step
        # 'NA' in P come from high Bs - meaning that P would be very high: exp(B)/(1+exp(B))
        final$P[is.na(final$P)] <- 1
        final.rank <- data.frame(ID=final$ID, P=final$P, logFC=final$logFC)
        final.rank <- final.rank[order(final.rank$P, final.rank$logFC,
                                       decreasing = TRUE), ]
        final.rank <- final.rank[, c("ID", "P")]
        ## NOTE: no "1t_nt." token in the file name (the frozen versions
        ## carried it; it is a constant with no semantic value and it
        ## breaks patient-ID parsing by positional dot-tokens -- O7).
        fnam <- paste0(outDir, can, ".", type, ".", method, ".", nam,
                       ".prior01.P.rnk")
        cat("Writing", fnam, "\n")
        write.table(final.rank, file = fnam, quote = FALSE, sep = "\t",
                    row.names = FALSE, col.names = FALSE)
    }
}

cat("Step 2 - norm data - done.\n")
