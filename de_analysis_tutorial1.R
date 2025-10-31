# load in the data
library(SummarizedExperiment)
lclse <- readRDS("pickrell2010.rds")

# create a DGEList object, calculate normalization factors
library(edgeR)
dge <- DGEList(counts=assays(lclse)$counts, group=lclse$sex, genes=as.data.frame(rowData(lclse)))
dge <- calcNormFactors(dge)
logCPM <- cpm(dge, log=TRUE)
        
# phenotypic data
head(colData(lclse), n=4)

# individauls by sex
table(lclse$sex)

# sex and concentration balances, approximately balanced across sex
table(lclse$sex, lclse$concentration)

# sex balance across flow_cells
table(lclse$sex, sub("_HGAC_S1000","", lclse$flow_cell))

# sex balance across lane
table(lclse$sex, lclse$lane)
# not many 0s, no correlation between sex and lane, also not a confounding factor (there would be more 0s)

### Absolute vs. log-scale units
# absolute scale for RNA-seq expression profiles is non-negative integer counts

# can use log2 scale to stabilize variability across expression levels

# Calculate the mean of absolute values
meanUnloggedExp <- rowMeans(assays(lclse)$count)

# Calculate the SD of absolute values of expression
sdUnloggedExp <- apply(assays(lclse)$counts, 1, sd)

# Calculate the mean of log values
meanLoggedExp <- rowMeans(logCPM)

# Calculate SD of log values
sdLoggedExp <- apply(logCPM, 1, sd)

# plot data to compare transformed vs non-transformed values
par(mfrow=c(1, 2))
plot(meanUnloggedExp, sdUnloggedExp, pch=".", cex=4,
     xlab="Unlogged mean expression", ylab="SD")
lines(lowess(meanUnloggedExp, sdUnloggedExp), lwd=2, col="red")
plot(meanLoggedExp, sdLoggedExp, pch=".", cex=4,
     xlab="Logged mean expression", ylab="SD")
lines(lowess(meanLoggedExp, sdLoggedExp, f=0.25), lwd=2, col="red")

# genes with higher expression have a greater variability than genes with low expression

### Fold Change
# compare gene-by-gene changes in expression values between two groups of samples (ex. males and females)
head(lclse$sex,n=8) # view first 8 samples
logCPM[1:4, 1:6] # index in

#from the first gene (row) get the samples that are male and get the logCPM
maleExpFirstGene <- logCPM[1, lclse$sex == "male"] 

#the same but for females 
femaleExpFirstGene <- logCPM[1, lclse$sex == "female"] 

#mean logCPM first gene males
mean(maleExpFirstGene)

# mean logCPM first gene females
mean(femaleExpFirstGene)

# should divide mean expression levels to "eliminate biases"
# do this by calculating the ratio between mean expression values of the two conditions (fold-change) in log2 scale
# log2(x¯1/x¯2) = log2(x¯1) log2(x¯2)

# calculate fold-change
logFC <- mean(maleExpFirstGene) - mean(femaleExpFirstGene)
logFC
2**logFC
# if we want to know the ``x as much'' we have to do 2**logFC
# if there are no changes in expression, the log will be 0, fold-change is unitless.
# log scale is 0 --> +

# calculate log fold-changes between male and female samples for all genes using  rowMean and then  plot it
maleExp <- rowMeans(logCPM[, lclse$sex == "male"])
femaleExp <- rowMeans(logCPM[, lclse$sex == "female"])
# plot
par(mfrow=c(1, 2))

# mean of male against female, if no difference between means, line will be diagonal
plot(maleExp, femaleExp, xlab="Male", ylab="Female", pch=".", cex=4, las=1)
# can use this as a 'diagnostic plot' for looking at DE genes
# bioinformatics convention is plot 2

# x=average expression of the gene in all samples; y=fold-change
# y=0 represents genes equally expressed in both samples
# horizontal line should be straight if data is reliable
# presence of a slope means we could predict the fold change based on the average expression --> BAD --> fold-changes have something weird
plot((femaleExp+maleExp)/2, femaleExp-maleExp, pch=".", cex=4, las=1)

### Significance
# DE analysis can be as simple as ranking genes by decreasing absolute value of log2 fold changes, DE genes are those at the top (e.g. top 10) of the ranking

# example of that here
log2fc <- femaleExp - maleExp
ranking <- order(abs(log2fc), decreasing=TRUE)
head(data.frame(Log2FC=round(log2fc[ranking], digits=3),
                FC=round(2**log2fc[ranking], digits=3),
                "1/FC"=round(2**(-log2fc[ranking]), digits=3),
                row.names=rowData(lclse)$symbol[ranking],
                check.names=FALSE), n=10)

# useful to calculate log2FC, FC, and 1/FC
# usually have to confirm these results with qRT-PCR to see if genes are truly DE
# this assay can reveal a fraction of the genes that fail to reproduce the expression changes observed in the RNA-seq data. These are false positive calls but this can be costly to do for all genes

# If we have multiple replicates per condition, we can use statistical significance of the fold changes to try minimize the number of false positive calls.
