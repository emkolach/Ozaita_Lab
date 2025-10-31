######## Functional Enrichment ####################

# probability of observing k or more genes example
N <- 10
m <- 4
n <- 2
k <- 1
choose(m, 1) * choose(N-m, n-1) / choose(N, n) + choose(m, 2) * choose(N-m, n-2) / choose(N, n)

# could do the same think with phyper 
phyper(k-1, m, N-m, n, lower.tail=FALSE)

# significance level of test depends on the size N of the gene universe
N <- 11
phyper(k-1, m, N-m, n, lower.tail=FALSE)
N <- 12
phyper(k-1, m, N-m, n, lower.tail=FALSE)
N <- 13
phyper(k-1, m, N-m, n, lower.tail=FALSE)

# visualize probability of DE genes based on N
pn <- sapply(10:400, function(N) phyper(k-1, m, N-m, n, lower.tail=FALSE))
plot(10:400, pn, type="l", xlab="N", ylab="Pr(X >= k)", cex.axis=1.5, cex.lab=2)
abline(h=0.05, lty=3, lwd=2, col="red")

## Fisher test
N <- 10
t <- matrix(c(k, n-k, m-k, N+k-n-m), nrow=2, ncol=2,
            dimnames=list(GS=c("in","out"), DE=c("yes","no")))
t

fisher.test(t, alternative="greater")
# this group is not enriched in DE genes

### Gene Ontology Analysis
# typical one if Biological Process (gene set are connected in a parent-to-child level)
# top of the network contains all the genes

# bioconductor project helps with this type of analysis
library(org.Hs.eg.db)
allHumanGO <- select(org.Hs.eg.db, columns="GO", key=keys(org.Hs.eg.db, keytype="SYMBOL"), keytype="SYMBOL")
dim(allHumanGO)
head(allHumanGO)
sort(table(allHumanGO$EVIDENCE), decreasing=TRUE)

# load data and library
library(SummarizedExperiment)
lclse <- readRDS("pickrell2010.rds")
genesmd <- data.frame(chr=as.character(seqnames(rowRanges(lclse))),
                      symbol=rowData(lclse)[, 1],
                      stringsAsFactors=FALSE)

# create DGEList object and calculate normalization factors
library(edgeR)
dge <- DGEList(counts=assays(lclse)$counts, group=lclse$sex, genes=genesmd)
dge <- calcNormFactors(dge)

# calculate log2-CPM values and store them in SummarizedExperiment
assays(lclse)$logCPM <- cpm(dge, log=TRUE)

# store the gene universe (all genes measured)
# vector of genes
geneUniverse <- rownames(lclse)

# filter out lowly expressed genes, store identifiers of the original set of profiled genes
mask <- filterByExpr(dge)
dge <- dge[mask, ]
lclse <- lclse[mask, ]
dim(lclse)

# search for DE genes at 10% FDR between male and female samples using the limma-trend pipeline, adjusting for known and unknown covariates and for repeated measurements
library(limma)
library(sva)

# find significant variables
lclse$sex <- relevel(lclse$sex, ref="male")
mod <- model.matrix(~ sex + concentration, data=colData(lclse))
mod0 <- model.matrix(~ concentration, colData(lclse))
sv <- sva(assays(lclse)$logCPM, mod=mod, mod0=mod0)

# fit genes
mod <- cbind(mod, sv$sv)
colnames(mod) <- c(colnames(mod)[1:4], paste0("SV", 1:sv$n))
corfit <- duplicateCorrelation(assays(lclse)$logCPM, mod, block=lclse$cellline)
fit <- lmFit(assays(lclse)$logCPM, mod, block=lclse$cellline, correlation=corfit$consensus)
fit <- eBayes(fit, trend=TRUE)
tt <- topTable(fit, coef=2, n=Inf)
DEgenes <- rownames(tt)[tt$adj.P.Val < 0.1]
length(DEgenes)

# postive and negative gene analysis is usually done separately

### Analysis with GOstats
# build parameter object with information specifying the gene universe, the set of DE genes, the annotation package t use, etc.
# run the functional enrichment analysis
# store and visualize the results

# load library
library(GOstats)

# make object with specific info
params <- new("GOHyperGParams", geneIds=DEgenes,
              universeGeneIds=geneUniverse,
              annotation="org.Hs.eg.db", ontology="BP",
              pvalueCutoff=0.05, testDirection="over")

# run functional enrichment analysis
hgOver <- hyperGTest(params)
hgOver

# store and visualize these results
htmlReport(hgOver, file="gotests.html")
browseURL("gotests.html")
# this object from a call to hyperGTest() belongs to the class of objects GOHyperGResults

# this help page contains info on what methods are available to explore these results in detail
help("HyperGResult-accessors")

# summary() method returns a data.frame object with the results of the hypothesis test for each GO term satisfying the p-value cutoff
resHgOver <- summary(hgOver)
dim(resHgOver)
head(resHgOver)

# other accessor methods
head(geneCounts(hgOver))
head(universeCounts(hgOver))
head(pvalues(hgOver))
length(pvalues(hgOver))

# problem with GO analysis: hierarchy of GO terms and their overlap render the hypothesis tests highly dependent
# if parent and child GO term have the same genes and are both sig., the child node is more relevant (more specific)
# bottom-up remove all genes in a significant GO term from its parents --> conditional test
# this is to test gene sets independently to get an independent significance
# filter go terms (abstract like immunity), by size of gene set

# set conditional argument in params to true in order to use the conditional test
conditional(params) <- TRUE

# now do the same thing again
hgOverCond <- hyperGTest(params)
hgOverCond

htmlReport(hgOverCond, file="goconditionaltests.html")
browseURL("goconditionaltests.html")
# now the number of significant GO terms has decreased in comparison to the unconditional test
# table result of GOtest explained
# each row is a term, associated to a p-value, count is the number of DE genes within the gene set (k), size is the size of the gene set we are testing (n)

# store results in data frame to enable automatic processing and filtering of results
goresults <- summary(hgOverCond)
dim(goresults)

head(goresults)
# GO terms with few genes (usually <3) in size (m) and in their enrichment by DE genes (k) are likely to be less reliable than those that involve many genes
# large GO terms may provide little insight

# filter by min.value of count and size columns, max. count value, order by OddsRatio column
goresults <- goresults[goresults$Size >= 3 & goresults$Size <= 300 & goresults$Count >= 3, ]
goresults <- goresults[order(goresults$OddsRatio, decreasing=TRUE), ]
head(goresults)

# extract genes that enrich each GO term and paste it to the result
geneIDs <- geneIdsByCategory(hgOverCond)[goresults$GOBPID]
geneSYMs <- sapply(geneIDs, function(id) select(org.Hs.eg.db, columns="SYMBOL", key=id, keytype="ENTREZID"))

geneSYMs <- sapply(geneSYMs, paste, collapse=", ")
goresults <- cbind(goresults, Genes=geneSYMs)
rownames(goresults) <- 1:nrow(goresults)

# generate an HTML page from data.frame using kable() from knitr package and kable_styling and save_kable from kable Extra package
# just making a fancy table
library(kableExtra)
ktab <- kable(goresults, "html", caption="GO results.")
ktab <- kable_styling(ktab, bootstrap_options=c("stripped", "hover", "responsive"), fixed_thead=TRUE)
save_kable(ktab, file="goresults.html", self_contained=TRUE)

# see result of kable table at this URL
browseURL("goresults.html")

### Functional enrichment with curated gene sets
# i don't have access to this data but the code is just another example of what was done before
msyGenes <- readRDS("MSYgenes.rds")
xieGenes <- readRDS("XIEgenes.rds")
sexGenes <- intersect(union(msyGenes, xieGenes), geneUniverse)
N <- length(geneUniverse)
m <- length(sexGenes)
n <- length(DEgenes)
k <- length(intersect(DEgenes, sexGenes))
t <- matrix(c(k, n-k, m-k, N+k-n-m), nrow=2, ncol=2,
            dimnames=list(GS=c("in","out"), DE=c("yes","no")))
t

# another fisher test
fisher.test(t, alternative="greater")

### commercial and web-based functional analysis tools
# most popular are  Ingenuity Pathway Analysis (IPA) - DAVID - Babelomics
# make sure to look at assumptions made by these tools before using them
# can make a huge difference in aspects such as the size of the gene universe in the case of a functional enrichment analysis

### Conclusion
# A functional enrichment analysis constitutes a straightforward way to approach the question of what path-ways may be differentially expressed (DE) in our data.
# These type of techniques are limited by the amount of DE genes we have in our data.
# The total size of the genes involved in the calculation (the gene universe) is critical to the significance level of the results.
# In the case of a GO analysis is important to always perform a conditional test that takes into account the hierarchical structure of GO terms.
# Existing databases of gene sets may not contain those that are most relevant to our analyses.
#If we don’t have DE we cannot do GO. People make enrichment for up and down separately.