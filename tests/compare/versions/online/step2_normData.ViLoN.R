##########################
## -- load libraries -- ##

## differential expression
library("limma")
library("edgeR")

## parallel execution
library("foreach")
library("doMC")

## ## set the main working directory
## md = 'tmp'
## ## can <- Sys.getpid();
can <- "vilon.online";
## wd <- file.path(md, can);
## dir.create(wd,recursive=T);
## setwd(wd)

## datDir <- 'intermediate_files/'
datDir <- './'

metafile <- paste0(datDir,"meta",".T.comPatients.",can,".rda");
cat("Loading",metafile,"\n");
load(metafile);

ncores <- as.numeric(cfgTable$online.cores);
if (length(ncores)!=1) 
    ncores <- 8 # choose the number of available threads
registerDoMC(ncores) # change to your number of CPU cores
cat("Using",ncores,"cores\n");


###########################
## -- load functioons -- ##

## DE analysis, RNA-Seq
voomAvsB<-function(counts,adj.method='BY',eB=TRUE,proportion=0.01) {
    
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
    
    if(eB) {    
        fe <- eBayes(cf, proportion); # prior belief: what proportion of genes differential; default is 0.01
        tf.temp <- topTable(fe,number=Inf,adjust.method=adj.method,sort.by='none')
    } else {
        tf.temp <- toptable(cf,number=Inf,adjust.method=adj.method,sort.by='none', genelist=cf$genes)
    }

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
    
    if (!all(tf.temp$ID==rownames(cf))) stop('Internal error.\n');
    return(tf);
}

### DE analysis, other data types
limmaAvsB<-function(log2_counts,adj.method='BY',eB=TRUE,proportion=0.01) {
  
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
  
  if(eB)
    {    
      
      fe<-eBayes(cf,
                 proportion  # prior belief: what proportion of genes differential; default is 0.01
                 );
      tf.temp<-topTable(fe,number=Inf,adjust.method=adj.method,sort.by='none')
      
    }else{
      tf.temp<-toptable(cf,number=Inf,adjust.method=adj.method,sort.by='none', genelist=cf$genes)
    }
  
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
  
  if (!all(tf.temp$ID==rownames(cf))) stop('Internal error.\n');
  return(tf);
}

#######################
## -- main script -- ##

## collect info
cachefile <- paste0(datDir, paste(dataTypes, collapse='.'),".T.comPatients.",
                    can,".rda");
cat("Loading",cachefile,"\n");
Data <- lapply(cachefile, function(x) mget(load(x)));

## create output directory
outDir  <- file.path(datDir, 'normalized/')
dir.create(outDir, showWarnings=TRUE)

## loop through all data types
for (n in nData) {
    
    i <- which(n==nData)
    type <- dataTypes[i]
    useVoom <- dataTypesVoom[i]
    cat("Data type",type,
        ifelse(useVoom>0,
               "count data for Voom/TMM\n",
               "for no extra normalization (used as loaded)\n"));

    n <- paste0(dataTypes[n],"T");
    datA.All <- Data[[1]][[n]]   # cancer data
    datB.All <- Data[[1]][[n]]   # control data [CANCER]
    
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
        final.rank <- final.rank[order(final.rank$P, final.rank$logFC,decreasing=TRUE),] #added sorting by logFC
        final.rank <- final.rank[,c("ID","P")]
        fnam <- paste0(outDir, can, ".", type, ".", method, ".1t_nt.", nam,
                       ".prior01.P.rnk");
        cat("Writing",fnam,"\n");
        write.table(final.rank, file = fnam, sep = "\t",
                    quote = FALSE, row.names = FALSE, col.names = FALSE)
    }
}

cat("Step 2 - norm data - done.\n");
