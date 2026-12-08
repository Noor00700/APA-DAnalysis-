rawcounts<- read.csv("countsdata_final.csv", row.names=1)
#### We need to tell R the overall experimental design, i.e what treatments are there in which column/s, how many total treatments are there and their replicates etc. This experimental design is simple, we tell R as:
head(rawcounts)
expt<-rep(c("P","D"),each=8)
expt
expt<- factor(expt)  # ensure the order
expt


expt<-factor(expt, levels=c("P", "D"))
expt
library(edgeR)
library(limma)
library(affy)
install.packages("AffyCoreTools")

##########################Data Exploration############################
#### Because RNA-Seq count data is so very different from continuous microarray data, it's a good idea to do some basic exploration of the data. Let's start by looking at the range of counts per sample:
summary(rawcounts)       # function from affy package

summary(rawcounts)   
boxplot(rawcounts) # from graphics package, boxplots here are weird because of much variation in the data. We might transform data
boxplot(log2(rawcounts)) # Give warnings as log0 is -Infboxplot(log2(rawcounts+0.01)) # small constant added to avoid 0s, lets make it colorful
boxplot(log2(rawcounts+0.01), col=rep(c("green","pink"), each=8), xlab= "Samples", ylab="Raw Expression in log2 scale")
## Boxplot does not show means in R. We might ask R to show the means 
points(log2(colMeans(rawcounts+0.01)), col="blue", pch=18)
#### All 6 samples have some 0 counts, which is typical for RNA-Seq data. We can also examine the overall distributions of counts to see if any of the samples are different. Because of the extreme range in the data, converting to log2 scale helps in plotting; however, you can't take the log of 0, so we need to add a small constant before taking the logs and plotting the distributions. Since the smallest count value is 1, pick a constant smaller than that, like 0.01
##All graphics can be saved using the menu File -> Save as
plotDensities(log2(rawcounts)) # Warnings
plotDensities(log2(rawcounts+0.01), legend="topright") # add constant if don't like to be warned    
#### The shapes are similar, except mu3 is slightly different. It has many more low values (likely zeros), so maybe it has a smaller number of total counts. Let's check the library size for each sample by summing all the counts:
library.sizes <- colSums(rawcounts) # sum of the mapped reads
sort(library.sizes)
plot(library.sizes, col=rep(c("red", "blue"), each=3), xlab= "Samples", ylab="Totacl RNA/sample")
heatmap(as.matrix(rawcounts)) # Heat map of counts of first 10 genes
heatmap.as.matrix(rawcounts,col = cm.colors(256)) # better colors
########################Clustering and Separation######################
#### Do a quick-and-dirty cluster analysis to see how similar the samples are. We will use a fast hierarchical clustering from the WGCNA package, which is useful for seeing outliers and if there are any major groupings of samples. will use some of WGCNA functions must load the WGCNA package. We will do the clustering on the RPKM values, but again they need to have a small constant added and the log2 taken. Then, since we want to cluster the samples, the data matrix must be transposed so that the rows X column are samples X Genes. Finally, we calculate a distance metric between the samples and perform the 
#hierarchical cluster. All this can be done in:
hc.rpkm <- hclust(dist(t(log2(rawcounts))),method="average")
# Now plot it, and change the size of the graphing window:
#sizeGrWindow(10,6)
plot(hc.rpkm,hang = -1, main = "Hierarchical Clustering", sub = "", xlab = "",cex=0.9)
#### PCA plot. This will do a principle components analysis, which compresses the the information into just a few 'principle components', and plots the deg. The plot can either be a scree plot (which shows how much variation each principle component explains) or a plot of 2 PCs.First, check the screeplot to see how many of the PCs explain much variation. By definition, PC1 > PC2 > PC3, etc.
plotPCA(log2(rawcounts), screeplot=T) # Affycoretools
plotPCA(log2(rawcounts))
# Adding names on the sample
plotPCA(log2(rawcounts),addtext=colnames(rawcounts[,2:7]), legend=F)

#########Differential Gene Analyses using package edgeR ###############
####edgeR requires 3 pieces of data:
# "1. counts: a matrix of counts where each row represents a gene/exon (or whatever genomic feature is being tracked) and each column is a different sample. The row names are transcript IDs. We have these in rawcounts, but are the row names the gene IDs? Check the 1st few:
head(rawcounts)
# 2. group(expt) : a factor with length e qual to the number of columns denoting the experimental group. We have this in the expt object:
expt
# 3. lib.size: vector of the same length as group giving the total numberof reads aligned/mapped within each sample. Its library.sizes:
library.sizes
#### We need to put this information into an object of a specific class,DGEList. There is a special function to create this object; accessthe help file to see how to use it:
?DGEList
# put all 3 pieces into a DGEList object:
d<- DGEList(counts=as.matrix(rawcounts), lib.size=library.sizes, group=expt)
# What kind of object is it?
class(d)
# Since it's a list, we can find out the names of the items in it
names(d)
# The counts are stored in the $counts:
d$counts[1:5,]
# The group info and library sizes are in:
d$samples
# Notice that the norm.factors column are all 1s. In addition to library size,
# read counts can be affected by a few genes with very high expression. For example, here are the proportions of total counts for the top 10 genes inthe mu1 sample:
sort(d$counts[,1]/library.sizes[1],decreasing=T)[1:10]
# The top 2 genes each make up ~15% of the total reads! You can imagine that any changes in these high abundance genes could affect the total pool of RNAs and hence the counts of other genes. edgeR suggest an additional normalization factor using a TMM method; see ?calcNormFactors for details:
d<- calcNormFactors(d)
d$samples
#### edgeR has a function to cluster the samples based on multidimensional scaling,
#### which is sort of like PCA, but has a distance measure appropriate for count data:
plotMDS.DGEList(d,main="MDS plot",col=rep(1:2,each=8))
# In contrast to the PCA on RPKM values, using tools appropriate for count datamakes it so the mu3 sample is no longer an outlier!
save.image("Edge-ex.RData")  #don't forget to save often!!
savehistory("Edge-ex.Rhistory")
########## Now do DE testing using edgeR #############.
#Accounting for the variance among replicates is termed "estimating dispersions" in edgeR. You can read about the different options in the edgeR vignette, but as this experiment has a single factor, we will use the qCML method, common dispersion estimate.
d<- estimateCommonDisp(d)
#### Expression differences can be tested using an exact test with a negativebinomial distribution:
nbt<- exactTest(d,pair=c("P","D"))
# See what is in the de.com object:
names(nbt)
#the deg we want are in the $table
nbt$table[1:6,]
# The p.values have not been adjusted for multiple hypothesis testing; This can be done with the topTags function, similar to the topTable limma function. It will perform FDR (False Discovery Rate correction)
nbt.corrected<- topTags(nbt,n=Inf)
nbt.corrected[1:5,] #see deg for top 5 genes
nbt.corrected$table
fc <- nbt.corrected$logFC
FDRval <- nbt.corrected$FDRValue

# Extract the upregulated and downregulated genes
upregulated<- nbt.corrected[nbt.corrected, nbt.corrected$logFC > 0 & nbt.corrected$PValue < 0.05]
downregulatedfive <- nbt.corrected[nbt.corrected, nbt.corrected$logFC < 0 & nbt.corrected$FDR < 0.05]
names(nbt.corrected)
# Print the upregulated and downregulated genes
print(upregulated)
print(downregulated)
#### This result can be output by
write.csv(nbt.corrected$table,file="NBT1.csv")
regulatedfivefinER <- subset(nbt.corrected, nbt.corrected$logFC < 0 & nbt.corrected$FDR < 0.05)
downregulatedsec <- nbt.corrected[nbt.corrected, nbt.corrected$logFC < 0 & nbt.corrected$PValue < 0.1]
# How many genes are significant at FDR p < 0.05?
sum(nbt.corrected$table$FDR<0.05)
sum(nbt.corrected$table$FDR<0.1)# check at 0.06, 0.07, upto 0.1 level too
nbttable<- nbt.corrected$table
deg<- nbttable

head(deg)
dim(deg)   
deg$ID<-rownames(deg)
head(deg)
# combine deg with raw counts
rawcounts$ID<-rownames(rawcounts)
head(rawcounts)
combined<-merge(rawcounts, deg, by='ID', all.ID=T)
head(combined)
deg_up<- deg_up[order(deg_up$logFC, decreasing=T),]
combined<-combined[order(combined$logFC, decreasing=T),]
head(combined)
write.csv(combined, "DEG1.csv")
upregulated <- subset(nbt.corrected$table, logFC > 0 & PValue < 0.05)
downregulated <- subset(nbt.corrected$table, logFC < 0 & PValue < 0.05)
dim(downregulated)
