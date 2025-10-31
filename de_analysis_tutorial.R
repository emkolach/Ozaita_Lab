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

# similar fold changes can have different levels of statistical significance
# you want to make sure there isn't too much variability between individuals (expression levels are consistent)
# quantify this with statistical test w/null hypothesis + p-value
# Statistical significance of fold changes is derived from variability of expression values within each condition. low p-value --> unlikely result was a product of chance

### Multiple Testing
# to prevent false positives, need to find an experiment-wide (genomic-wide) significance level for DE
# bonferroni correction: controls false positive rate (FPR) --> FPR = genes called DE if null hypothesis true/all genes if null hypothesis true
# false discovery rate (FDR): controls rate at which significant genes are truly null (non-DE) --> FDR = genes called DE if null hypothesis true/all genes called DE if null is true or false

# coding for bonferroni w/significance cutoff 0.05
# this won't work to code b/c we don't have the tab variable, tis just an example
tab$BonfCutoff <- rep(0.05/nrow(tab), nrow(tab))
tab$BonfPvalue <- p.adjust(tab$Pvalue, method="bonferroni")
tab

# coding for FDR (FDR < 5%)
tab$FDRcutoff <- (1:nrow(tab)*0.05)/nrow(tab)
tab$FDRpvalue <- p.adjust(tab$Pvalue, method="fdr")
tab

# plot ordered raw p-values as a function of their ranking, draw a line through the origin with slope /m
# ^ geometric explantion for how FDR values are derived and why some of them are identical

# threshold of 0.01
alpha <- 0.01 ; plot(1:8, tab$Pvalue[1:8], pch=19, xlab="Ranking",
                     ylab="Raw p-value", las=1)
abline(a=0, b=alpha/nrow(tab)) ;
abline(v=sum(tab$Pvalue[1:8]-1:8*alpha/nrow(tab) < 0), lty=2)

# on the graph we see points intersecting the slope and above it, there is also a dashed line that intersects this slope
# for larger FDR cutofs, intersecting larger p-values, those p-values to the left of the new intersecting point (not yet adjusted), get the same FDR level

# threshold of 0.05
alpha <- 0.05 ; plot(1:8, tab$Pvalue[1:8], pch=19, xlab="Ranking",
                     ylab="Raw p-value", las=1)
abline(a=0, b=alpha/nrow(tab))
abline(v=sum(tab$Pvalue[1:8]-1:8*alpha/nrow(tab) < 0), lty=2)

### Non-specific Filtering
# alleviate multiple testing in DE analysis by discarding genes unlikely to be called DE or of little biological interest
# less likely to have false positives this way

# undergo non-specific filtering of genes with low expression levels (no likely to be DE), non-coding genes
# keep genes for well known proteins so studies can be followed up 


### Volcano Plot
# diagnostic plot in DE analysis to assess the extent of DE by plotting the raw p-values as a function of their fold changes (in log scale: log-fold change (x), raw p-value (y))
plot(tab$logFC, -log10(tab$Pvalue), pch=".", cex=3,
     xlab="Log fold-change", ylab="Raw p-value", las=1)
abline(h=-log10(max(tab$Pvalue[tab$FDRpvalue <= 0.05])), lty=2)

# want to work with genes that are high and on the sides (large fold-change)

### Concluding Remarks
# RNA-seq allows one to conduct a differential expression analysis at multiple levels of granularity, such as exon, junction, transcript or gene, level.
# Large sequence read counts have much larger variablity than small ones. Their logarithmic transformation stabilizes the variance only at high expression levels.
# Fold-changes give us the magnitude of the effect in differential expression in logarithmic (base2) scale.
# Statistical significance of fold-changes and multiple testing corrections are key to minimize false positive calls in DE analysis.
# The multiple testing correction by Bonferroni is overly conservative in a differential gene expression analysis and the FDR correction should be preferred for this kind of analysis.
