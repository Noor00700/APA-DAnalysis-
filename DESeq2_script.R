library(DESeq2)
library(tidyverse)
library(airway)

# Step 1: preparing count data ----------------

# read in counts data
counts_data1 <- read.csv('file1.csv' , row.names = 1)
head(counts_data)


# read in sample info
colData <- read.csv('file2.csv' , row.names = 1)
head(colData)


# making sure the row names in colData matches to column names in counts_data
all(colnames(counts_data1) %in% rownames(colData))

# are they in the same order?
all(colnames(counts_data1) == rownames(colData))


# Step 2: construct a DESeqDataSet object ----------

dds <- DESeqDataSetFromMatrix(countData = counts_data1,
                              colData = colData,
                              design = ~ pac)

dds

# pre-filtering: removing rows with low gene counts
# keeping rows that have at least 10 reads total
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep,]

dds

# set the factor level
dds$pac <- relevel(dds$pac, ref = "Proximal")

# NOTE: collapse technical replicates


# Step 3: Run DESeq ----------------------
dds <- DESeq(dds)
res <- results(dds)
res
# Explore Results ----------------
summary(res)

res0.1 <- results(dds, alpha = 0.1)
plotMA(res0.1)
write.csv(res0.1, "DESeq2 Result.csv")

Result<-res0.1
#summary(res0.1)
upregulateddeseq <- subset(res0.05, res0.05$log2FoldChange > 0 & res0.05$padj < 0.1)
print(upregulateddeseq)
write.csv(upregulateddeseq, "upregulateddeseqfinal.csv")
downregulateddeseq <- subset(res0.05, res0.05$log2FoldChange < 0 & res0.05$padj < 0.1)
#print(downregulateddeseq)
write.csv(downregulateddeseq, "downregulateddeseqfinal.csv")

# contrasts
resultsNames(dds)
#write.csv(res0.1, "DESEQ")


results(dds, contrast = c("pac", "Distal", "Proximal"))

