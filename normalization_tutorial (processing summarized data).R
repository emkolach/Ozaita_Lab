# load data in
library(SummarizedExperiment)
lclse <- readRDS("pickrell2010.rds")

### Process Data
# processing summarized RNA-seq data with edgeR package
# construct DGE list 
library(edgeR)
dge <- DGEList(counts=assays(lclse)$counts, genes=as.data.frame(rowData(lclse)))
names(dge)

# this website has info about what each column represents: 
# https://davetang.org/muse/2012/01/19/the-dgelist-object-in-r/
head(dge$samples)

### Quality Assessment 
# do quality assessment of RNASeq data --> what is it supposed to look like?
ord <- order(dge$sample$lib.size) # order by size
barplot(dge$sample$lib.size[ord]/1e6, las=1, ylab="Millions of reads",
        xlab="Samples", col=c("red", "blue")[lclse$sex[ord]])
legend("topleft", c("female", "male"), fill=c("red", "blue"), inset=0.01)

### Normalization
# make gene expression values comparable across samples
# consider within-sample vs between-sample
# practice with CPM scaling
CPM <- t(t(dge$counts) / (dge$samples$lib.size / 1e+06))
dim(CPM)

# index into CPM matrix
CPM[1:3, 1:7]

# add to SummarizedExperiment object
assays(lclse)$logCPM <- cpm(dge, log=TRUE, prior.count=0.25)
assays(lclse)$logCPM[1:3, 1:7]

## Plot Normalized data
library(geneplotter)
  
# comparison of log2CPM vs CPM data
par(mfrow=c(1, 2), mar=c(4, 5, 1, 1))
multidensity(as.list(as.data.frame(CPM)), xlab="CPM", legend=NULL,
             main=""
             , cex.axis=1.2, cex.lab=1.5, las=1)
multidensity(as.list(as.data.frame(assays(lclse)$logCPM)),
             xlab="log2 CPM", legend=NULL,
             main=""
             , cex.axis=1.2, cex.lab=1.5, las=1)

# distribution of expression levels across samples # enables identification of samples with distinctive RNA composition
par(mfrow=c(1, 2), mar=c(4, 5, 1, 1))
multidensity(as.list(as.data.frame(assays(lclse)$logCPM)),
             xlab="log2 CPM", legend=NULL,
             main=""
             , cex.axis=1.2, cex.lab=1.5, las=1)
boxplot(assays(lclse)$logCPM, col="gray", xlab="Samples",
        ylab=expression(log[2] * "CPM"),
        cex.axis=1.2, cex.lab=1.5, las=1)

# distribution of expression levels across genes
# this helps identify lowly expressed genes
avgexp <- rowMeans(assays(lclse)$logCPM)
hist(avgexp, xlab=expression(log[2] * "CPM"), main="",
     las=1, col="gray")
abline(v=0, col="red", lwd=2)

# this graph shows half expressed, half not
# from here, remove unexpressed genes, threshold is arbitrary

### Filtering lowly-expressed genes
# filter cutoff of min. average of 1 log2 CPM
mask <- rowMeans(assays(lclse)$logCPM) > 1
lclse.filt <- lclse[mask, ]
dge.filt <- dge[mask, ]
dim(lclse.filt)
# make sure to filter both Summarized Experiment object lclse and DGEList object dse

# if you want to calculate a min. CPM cutoff value of expression view Chen at al. (2016)
cpmcutoff <- round(10/min(dge$sample$lib.size/1e6), digits=1)
cpmcutoff

# this gave us the min. level of expression
# we only keep genes with this level in at least as many samples as the smallest group of comparison

# ex. compare sex
nsamplescutoff <- min(table(lclse$sex))
nsamplescutoff
mask <- rowSums(cpm(dge) > cpmcutoff) >= nsamplescutoff # this is the cutoff
lclse.filt <- lclse[mask, ]
dge.filt <- dge[mask, ]
dim(lclse.filt) # successfully filtered
# can use filterByExpr() to do this

# graph filtered vs. all data
# red bars show distribution of genes passing the filter
par(mar=c(4, 5, 1, 1))
h <- hist(avgexp, xlab=expression("Expression level (" * log[2] * "CPM)"),
          main=""
          , las=1, col="grey", cex.axis=1.2, cex.lab=1.5)
x <- cut(rowMeans(assays(lclse.filt)$logCPM), breaks=h$breaks)
lines(h$mids, table(x), type="h", lwd=10, lend=1, col="darkred") # add filter as red
legend("topright", c("All genes", "Filtered genes"), fill=c("grey", "darkred"))

### MA (M=log-ratio; A=mean average) Plots
# using plotSmear
# sex phenotype to define groups
dge$samples$group <- lclse$sex
table(dge$samples$group)
dge.filt$samples$group <- lclse$sex

# alternatively could have defined groups when DGEList object was created
dge <- DGEList(counts=assays(lclse)$counts, genes=as.data.frame(mcols(lclse)),
               group=lclse$sex)
head(dge$samples,n=4)

# generate MA plot with sex grouping
plotSmear(dge, lowess=TRUE, las=1, cex.lab=1.5, cex.axis=1.2)
abline(h=0, col="blue", lwd=2)
# this plot shows two artifacts
# large fold changes at low expression levels and many unexpectedly upregulated genes
# need to normalize and discard genes with average low expression values across samples

### Between-sample normalization TMM
# estimates scaling factor for each library
dge.filt <- calcNormFactors(dge.filt)
head(dge.filt$samples$norm.factors)

# these scaling factors adjust library sizes to their effective sizes
head(dge.filt$samples$lib.size * dge.filt$samples$norm.factors)

# now compare MA-plot of non-normalized (left) and normalized (right) data
par(mfrow=c(1, 2))
plotSmear(dge, lowess=TRUE, las=1, cex.lab=1.5, cex.axis=1.2,
          main="Un-normalized data")
abline(h=0, col="blue", lwd=2)
plotSmear(dge.filt, lowess=TRUE, las=1, cex.lab=1.5, cex.axis=1.2,
          main="Normalized data")
abline(h=0, col="blue", lwd=2)

# compare again boxplot of un-normalized log2CPM with normalized log2CPM
# non-normalized
par(mfrow=c(1, 2))
boxplot(cpm(dge,log=T,prior.count=0.25), col="gray", xlab="Samples",
        ylab=expression(log[2] * "CPM"), cex.axis=1.2, cex.lab=1.5, las=1)

# normalized
boxplot(cpm(dge.filt,log=T,prior.count=0.25), col="gray", xlab="Samples",
        ylab=expression(log[2] * "CPM"), cex.axis=1.2, cex.lab=1.5, las=1,
        main="filtered and normalized data")

# normalized graph shows smaller boxes (narrower distribution) and a higher median cause of filtering --> more homogeneous samples after normalization

# MA plot comparing one sample against the average of the rest of the samples, for the first two samples
par(mfrow=c(1, 2), mar=c(4, 5, 3, 1))
for (i in 1:2) {
  A <- rowMeans(assays(lclse.filt)$logCPM) ; M <- assays(lclse.filt)$logCPM[, i] - A
  smoothScatter(A, M, main=colnames(lclse.filt)[i], las=1, cex.axis=1.2,
                cex.lab=1.5, cex.main=2)
  abline(h=0, col="blue", lwd=2) ; lo <- lowess(M ~ A)
  lines(lo$x, lo$y, col="red", lwd=2)
}
# what do these graphs show us?

### Between-sample normalization: by quantiles
# practice, not using RNA-Seq data
nsamples <- 3 ; ngenes <- 4
set.seed(1234)
m <- matrix(sample(1:15, size=nsamples*ngenes, replace=TRUE), nrow=ngenes)
dimnames(m) <- list(paste0("g", 1:ngenes), paste0("s", 1:nsamples))
m
# sample have different empirical distributions
floor(colMeans(m))
apply(m, 2, sd)

# first, order values per sample, keeping track of the original order
originalOrder <- apply(m, 2, order)
m <- apply(m, 2, sort)
rownames(m) <- paste0("g", 1:ngenes)
m

# second, calculate arithmetic mean for each gene on the ordered matrix and assign this mean to every sample on the corresponding gene
m <- matrix(rep(floor(rowMeans(m)), nsamples), nrow=ngenes)
dimnames(m) <- list(paste0("g", 1:ngenes), paste0("s", 1:nsamples))
m

# third, pull the values of the previous matrix in the original order of the initial matrix
m <- sapply(1:ncol(m),
            function(x) m[order(originalOrder[, x]), x])
dimnames(m) <- list(paste0("g", 1:ngenes), paste0("s", 1:nsamples))
m

# verify that now samples have similar empirical distributions
floor(colMeans(m))
apply(m,2,sd) # same sd now


### Multidimensional plots
# we want to spot samples that have distinctive features from the rest --> may indicate potential problems with that sample
# generate multidimensional plot MDS
plotMDS(dge.filt, col=c("red", "blue")[as.integer(dge.filt$samples$group)], cex=0.7)
legend("topleft", c("female", "male"), fill=c("red", "blue"), inset=0.05, cex=0.7)

# MDS plot with dif RNA concentrations exercise
plotMDS(dge.filt, col=c("red", "blue", "pink")[as.integer(lclse$concentration)], cex=0.7)
legend("topleft", c("1.5", "2.5", "3.5"), fill=c("red", "blue", "pink"), inset=0.05, cex=0.7)
# samples with low concentration cluster separately --> they have similar expression because of concentration, not biological condition (male vs. female), can introduce bias

# investigate if RNA concentration affects library sizes (return to barplots showing the sequencing depths)
ord2 <- order(dge.filt$sample$lib.size)
barplot(dge.filt$sample$lib.size[ord2]/1e6, las=1, ylab="Millions of reads",
        xlab="Samples", col=c("red", "blue", "pink")[lclse$concentration[ord2]])
legend("topleft", c("1.5", "2.5", "3.5"), fill=c("red", "blue", "pink"), inset=0.01)
# normalization data is still affected by concentration (lower concentration --> lower sequencing depth)


### Filtering samples
# before DE analysis, filter out problematic samples or lowly expressed genes across samples
# can remove by subseting the column dimension of our objects, SummarizedExperiment and DGEList
maskbad <- colnames(lclse) %in% c("NA18856", "NA18501") # remove samples
dim(lclse)
dim(dge.filt)

# remove from objects
lclse.filt <- lclse.filt[, !maskbad] 
dge.filt <- dge.filt[, !maskbad]

# check it worked
dim(lclse.filt)
dim(dge.filt)

# conclusions
# apply normalization to remove systematic technical effects and enable comparison of genes across samples
# check normalizations and filtering --> if they don't succeed continue trying other procedures