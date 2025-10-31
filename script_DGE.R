```{r include = FALSE}
# First we have to load the libraries. 

library(biomaRt)
library(tximport)
library(DESeq2)
library(edgeR)
library(ggplot2)
library(ggsci)
library(geneplotter)
library(reshape2)
library(pheatmap)
library(openxlsx)
library(clusterProfiler)
library(org.Mm.eg.db)
library(ggpubr)
library(ggbreak)
library(tools)
library(kableExtra)
```

```{r include = FALSE}

# Generate the tx2gene dataframe from Biomart with gene and transcript version

#Store Mart database for further use
mm39.biomart <- useMart("ensembl", "mmusculus_gene_ensembl") #database of mus musculus, version GRCm39

#Generate a dataframe with one column with transcript ID (with version if salmon output also have) and gene ID. The column name do not matter, but the order is important, first transcripts, then genes
#Only apply if transcripts need to be associates with genes for gene-level summarize. 
mm39.tx2gene <- getBM(attributes = c("ensembl_transcript_id_version", "ensembl_gene_id_version"), 
                      mart = mm39.biomart, 
                      useCache = FALSE)
length(unique(mm39.tx2gene$ensembl_transcript_id_version)) #There are 278375 unique transcripts in the database, now there are 278360 unique transcripts
length(unique(mm39.tx2gene$ensembl_gene_id_version)) #There are 78298 genes in the database, now there are 78317 genes

# ```

# ```{r include = FALSE}
# Importing quantification files into R (tximport)

#Loading samples info
samples.info <- read.csv("~/Documents/AO_Lab/Laura_Project/DGE_Files/samples_info_aging.csv")
#previously generated the file.

# Define the base path
# base_path <- "/scratch/lab_neurophar/shared_data/Macrogen_Jan25/Salmon_quant/nopseudogene_salmon"
base_path <- "~/Documents/AO_Lab/Laura_Project/DGE_Files/nopseudogene_salmon"


# Construct the full paths to each file
files <- file.path(base_path, samples.info$sample_id, "quant.sf")

all(file.exists(files)) #check that all files exist

#Import transcript-level information summarized to the gene-level.
txi.genes <- tximport(files, 
                      type = "salmon", #where the counts came
                      tx2gene = mm39.tx2gene) #the dataframe to summarize transcripts into genes


names(txi.genes)

colnames(txi.genes$counts) <- samples.info$sample_id

#write.table(txi.genes$counts, file="/scratch/lab_neurophar/shared_data/Macrogen_Jan25/DGE_analysis/counts.txt")

```
