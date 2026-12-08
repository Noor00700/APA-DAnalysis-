import os
import streamlit as st
import rpy2.robjects as robjects
from rpy2.robjects import pandas2ri
import pandas as pd
from rpy2.robjects import pandas2ri

pandas2ri.activate()

st.set_page_config(page_title='AADA', layout='centered')
def home():
    st.write("""**Hello Stranger, Welcome to AADA**
          """)
    st.title("A-A-D-A Resource For Differential Analysis of Poly(A) Sites")

    st.markdown('<h1 style="font-size:20px;"><b>Analyze APA Pattern With Just One click</b></h1>',
                unsafe_allow_html=True)
    st.write("""**Welcome to AADA-Resource for Differential Analysis of Poly(A) Sites in APA, your one-stop shop for all your poly(A) site analysis needs!**

Here, we provide a comprehensive and user-friendly platform for the differential analysis of poly(A) sites, a critical tool in understanding gene expression and regulation. Our aim is to make this complex subject accessible to researchers and scientists at all levels, from beginner to expert.

Our platform features a number of packages and tools, all designed to help you find differentially expressed genes and understand the regulation of poly(A) sites. Whether you're studying the regulation of gene expression in disease or exploring the genetic basis of phenotypic differences, we have everything you need to succeed.

So start exploring today and discover the power of differential analysis of poly(A) sites in APA!


Our site features multiple packages at one place, that will help you save time and understand gene expression data with confidence. Whether you're studying the regulation of gene expression in disease or exploring the genetic basis of phenotypic differences, we have everything you need to succeed.

So start exploring today, and discover the power of differential gene expression analysis!
**
          """)


    st.markdown('<link rel="stylesheet" type="text/css" href="path/to/your/styles.css">', unsafe_allow_html=True)


def documentation():
    st.write("""

**Introduction:** AADA is a resource which allows user to perform differential analysis of poly(A) sites in APA using variety of packages at one place.

**Getting Started:** For using this package you need to have two types of file,
                1. Counts data file: your raw counts file which has gene ID and corresponding counts data.
                2. Meta Data file: Depending on yor Design type your meta data file which will have your design type, according to that differential analysis will be done.

**Packages:** For now AADA only provides two packages for differential analysis i.e., DESeq2 and EdgeR only for one type of experimental design i.e., Proximal vs Distal comparison.
**Input and Output:** Output will be a downloadable CSV file with plots of results!

**Troubleshooting:** Because of size of plots it might troubleshoot incase of troubleshoot just skip the download plot option and take screenshot instead.


**Support:** For any query and FAQs you can contact us on github or LinkedIn.

Adios, Take Care!
              """)


def upload_files():
    st.markdown('<h1 style="font-size:35px;"><b>1.Upload your counts data file</b></h1>', unsafe_allow_html=True)
    counts_data = st.file_uploader("", type=["csv"], key='counts_data')

    if counts_data is not None:
        counts_data_path = os.path.join(os.getcwd(), counts_data.name)
        df = pd.read_csv(counts_data_path)
        df['occurrences'] = df.groupby('geneID')['geneID'].transform('count')
        filtered_df = df.loc[df['occurrences'] <= 2]
        sorted_df = filtered_df.sort_values(by='geneID')
        first_df = sorted_df.drop_duplicates(subset='geneID', keep='first')
        last_df = sorted_df.drop_duplicates(subset='geneID', keep='last')
        combined_df = pd.concat([first_df, last_df], axis=1)
        combined_df.to_csv('Counts_final.csv', index=False)
    else:
        combined_df = None
    st.markdown('<h1 style="font-size:35px;"><b>2.Upload your metadata file</b></h1>', unsafe_allow_html=True)

    sample_info = st.file_uploader("", type=["csv"], key='sample_info')
    st.markdown('<h1 style="font-size:35px;"><b>3.Select a package</b></h1>', unsafe_allow_html=True)

    return combined_df, sample_info


def analysis():
    counts_data, sample_info = upload_files()
    if st.button("Run DESeq2 Analysis"):
        deseq2_output = display_results()
        st.write(deseq2_output)
    if st.button("Run EdgeR Analysis"):
        another_output = display_resultsEdgeR()
        st.write(another_output)


def run_DESeq2(counts_data, sample_info):
    robjects.globalenv['df1'] = counts_data
    robjects.globalenv['df2'] = sample_info

    # R code to run DESeq2 analysis
    r_script = '''
    library(DESeq2)
    library(tidyverse)
    library(airway)

    # read in counts data
    counts_data1 <- read.csv('df1' , row.names = 1)

    # read in sample info
    colData <- read.csv('df2' , row.names = 1)

    # construct a DESeqDataSet object
    dds <- DESeqDataSetFromMatrix(countData = counts_data1,
                                  colData = colData,
                                  design = ~ condition)

    # pre-filtering
    keep <- rowSums(counts(dds)) >= 10
    dds <- dds[keep,]

    # run DESeq
    dds <- DESeq(dds)
    res <- results(dds)
    res
    '''

    robjects.r(r_script)


def display_results():
    # Read the upregulateddeseqfinal.csv file into a DataFrame
    upregulated_df = pd.read_csv('upregulateddeseqfinal.csv')

    # Read the downregulateddeseqfinal.csv file into a DataFrame
    downregulated_df = pd.read_csv('downregulateddeseqfinal.csv')

    # Display the results
    st.header("DESeq2 Results")
    st.write("Upregulated Genes:")
    st.write(upregulated_df)
    st.write("Downregulated Genes:")
    st.write(downregulated_df)

    # Give the user the option to download the csv files
    if st.button('Download Upregulated Genes CSV'):
        upregulated_df.to_csv('upregulateddeseqfinal.csv', index=False)
        st.success('File downloaded!')

    if st.button('Download Downregulated Genes CSV'):
        downregulated_df.to_csv('downregulateddeseqfinal.csv', index=False)
        st.success('File downloaded!')
def run_EdgeR(counts_data):
    robjects.globalenv['df1'] = counts_data

    # R code to run DESeq2 analysis
    r_script = '''
    rawcounts < - read.csv("countsdata_final.csv", row.names = 1)
    #### We need to tell R the overall experimental design, i.e what treatments are there in which column/s, how many total treatments are there and their replicates etc. This experimental design is simple, we tell R as:
    head(rawcounts)
    expt < -rep(c("P", "D"), each=8)
    expt
    expt < - factor(expt)  # ensure the order
    expt

    expt < -factor(expt, levels=c("P", "D"))
    expt
    library(edgeR)
    library(limma)
    library(affy)
    install.packages("AffyCoreTools")

    ##########################Data Exploration############################
    #### Because RNA-Seq count data is so very different from continuous microarray data, it's a good idea to do some basic exploration of the data. Let's start by looking at the range of counts per sample:
    summary(rawcounts)  # function from affy package

    summary(rawcounts)
    boxplot(
        rawcounts)  # from graphics package, boxplots here are weird because of much variation in the data. We might transform data
    boxplot(log2(
        rawcounts))  # Give warnings as log0 is -Infboxplot(log2(rawcounts+0.01)) # small constant added to avoid 0s, lets make it colorful
    boxplot(log2(rawcounts + 0.01), col=rep(c("green", "pink"), each=8), xlab="Samples",
            ylab="Raw Expression in log2 scale")
    ## Boxplot does not show means in R. We might ask R to show the means 
    points(log2(colMeans(rawcounts + 0.01)), col="blue", pch=18)
    #### All 6 samples have some 0 counts, which is typical for RNA-Seq data. We can also examine the overall distributions of counts to see if any of the samples are different. Because of the extreme range in the data, converting to log2 scale helps in plotting; however, you can't take the log of 0, so we need to add a small constant before taking the logs and plotting the distributions. Since the smallest count value is 1, pick a constant smaller than that, like 0.01
    ##All graphics can be saved using the menu File -> Save as
    plotDensities(log2(rawcounts[1:16]))  # Warnings
    plotDensities(log2(rawcounts + 0.01), legend="topright")  # add constant if don't like to be warned    
    #### The shapes are similar, except mu3 is slightly different. It has many more low values (likely zeros), so maybe it has a smaller number of total counts. Let's check the library size for each sample by summing all the counts:
    library.sizes < - colSums(rawcounts)  # sum of the mapped reads
    sort(library.sizes)

    plot(library.sizes, col=rep(c("red", "blue"), each=3), xlab="Samples", ylab="Totacl RNA/sample")
    heatmap( as.matrix(rawcounts))  # Heat map of counts of first 10 genes
    heatmap. as.matrix(rawcounts, col=cm.colors(256))  # better colors
    ########################Clustering and Separation######################
    #### Do a quick-and-dirty cluster analysis to see how similar the samples are. We will use a fast hierarchical clustering from the WGCNA package, which is useful for seeing outliers and if there are any major groupings of samples. will use some of WGCNA functions must load the WGCNA package. We will do the clustering on the RPKM values, but again they need to have a small constant added and the log2 taken. Then, since we want to cluster the samples, the data matrix must be transposed so that the rows X column are samples X Genes. Finally, we calculate a distance metric between the samples and perform the 
    # hierarchical cluster. All this can be done in:
    hc.rpkm < - hclust(dist(t(log2(rawcounts))), method="average")
    # Now plot it, and change the size of the graphing window:
    # sizeGrWindow(10,6)
    plot(hc.rpkm, hang=-1, main="Hierarchical Clustering", sub="", xlab="", cex=0.9)
    #### PCA plot. This will do a principle components analysis, which compresses the the information into just a few 'principle components', and plots the deg. The plot can either be a scree plot (which shows how much variation each principle component explains) or a plot of 2 PCs.First, check the screeplot to see how many of the PCs explain much variation. By definition, PC1 > PC2 > PC3, etc.
    plotPCA(log2(rawcounts), screeplot=T)  # Affycoretools
    plotPCA(log2(rawcounts))
    # Adding names on the sample
    plotPCA(log2(rawcounts), addtext=colnames(rawcounts[, 2:7]), legend=F)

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
    d < - DGEList(counts= as.matrix(rawcounts), lib.size = library.sizes, group = expt)

    # What kind of object is it?
    class(d)

    # Since it's a list, we can find out the names of the items in it
    names(d)
    # The counts are stored in the $counts:
    d$counts[1:5, ]
    # The group info and library sizes are in:
    d$samples
    # Notice that the norm.factors column are all 1s. In addition to library size,
    # read counts can be affected by a few genes with very high expression. For example, here are the proportions of total counts for the top 10 genes inthe mu1 sample:
    sort(d$counts[, 1] / library.sizes[1], decreasing = T)[1: 10]
    # The top 2 genes each make up ~15% of the total reads! You can imagine that any changes in these high abundance genes could affect the total pool of RNAs and hence the counts of other genes. edgeR suggest an additional normalization factor using a TMM method; see ?calcNormFactors for details:
    d < - calcNormFactors(d)
    d$samples
    #### edgeR has a function to cluster the samples based on multidimensional scaling,
    #### which is sort of like PCA, but has a distance measure appropriate for count data:
    plotMDS.DGEList(d, main="MDS plot", col=rep(1: 2, each = 8))
    # In contrast to the PCA on RPKM values, using tools appropriate for count datamakes it so the mu3 sample is no longer an outlier!
    save.image("Edge-ex.RData")  # don't forget to save often!!
    savehistory("Edge-ex.Rhistory")
    ########## Now do DE testing using edgeR #############.
    # Accounting for the variance among replicates is termed "estimating dispersions" in edgeR. You can read about the different options in the edgeR vignette, but as this experiment has a single factor, we will use the qCML method, common dispersion estimate.
    d < - estimateCommonDisp(d)
    #### Expression differences can be tested using an exact test with a negativebinomial distribution:
    nbt < - exactTest(d, pair=c("P", "D"))
    # See what is in the de.com object:
    names(nbt)
    # the deg we want are in the $table
    nbt$table[1:6, ]
    # The p.values have not been adjusted for multiple hypothesis testing; This can be done with the topTags function, similar to the topTable limma function. It will perform FDR (False Discovery Rate correction )
    nbt.corrected < - topTags(nbt, n=Inf)
    nbt.corrected[1:5, ]  # see deg for top 5 genes
    nbt.corrected$table
    fc < - nbt.corrected$logFC
    FDRval < - nbt.corrected$FDRValue
    dim(nbt.corrected)
    nbt.corrected$table
    ames(nbt.corrected)
    # Extract the upregulated and downregulated genes at FDR 0.05
    upregulatedfin < - subset(nbt.corrected$table, logFC > 0 & FDR < 0.1)
    dim(upregulatedfin)
    print(upregulatedfin)
    write.csv(upregulatedfin, "upregulatedfin1.csv")
    downregulatedfin1 < - subset(nbt.corrected$table, logFC < 0 & FDR < 0.1)
    dim(downregulatedfin1)
    print(downregulatedfin1)
    write.csv(downregulatedfin1, "downregulatedfin1.csv")

    #### This result can be output by
    write.csv(nbt.corrected$table, file = "NBTfinal.csv")
    upregulatedonefinER1 < - nbt.corrected[nbt.corrected, nbt.corrected$logFC > 0 & nbt.corrected$FDR < 0.1,]
    write.csv(upregulatedonefinER1, "upregulatedonefinER1.csv")

    downregulatedonefinER1 < - nbt.corrected[nbt.corrected$logFC < 0 & nbt.corrected$FDR < 0.1,]
    # How many genes are significant at FDR p < 0.05?
    sum(nbt.corrected$table$FDR < 0.05)
    sum(nbt.corrected$table$FDR < 0.1)  # check at 0.06, 0.07, upto 0.1 level too
    nbttable < - nbt.corrected$table
    deg < - nbttable

    head(deg)
    dim(deg)
    deg$ID < -rownames(deg)
    head(deg)
    # combine deg with raw counts
    rawcounts$ID < -rownames(rawcounts)
    head(rawcounts)
    combined < -merge(rawcounts, deg, by='ID', all.ID = T)
    head(combined)
    deg_up < - deg_up[order(deg_up$logFC, decreasing = T), ]
    combined < -combined[order(combined$logFC, decreasing = T), ]
    head(combined)
    write.csv(combined, "DEG1.csv")
    upregulatedfin < - subset(nbt.corrected$table, logFC > 0 & FDR < 0.1)
    print(upregulatedfin)
    write.csv(upregulatedfin, "upregulatedfin1.csv")
    downregulatedfin1 < - subset(nbt.corrected$table, logFC < 0 & FDR < 0.1)
    dim(downregulatedfin)
    print(downregulatedfin1)
    write.csv(downregulatedfin1, "downregulatedfin1.csv")
    boxplot(upregulatedfin$FDR, downregulatedfin1$FDR)
    write.csv(nbt.corrected$table, "EdgeR_DEGs.csv")
    plotMA(nbttable)
    dim(nbttable)'''


def display_resultsEdgeR():
    DEG_df = pd.read_csv('EdgeR_DEGs.csv')

    # Read the upregulateddeseqfinal.csv file into a DataFrame
    upregulated_df = pd.read_csv('upregulatedfin1.csv')

    # Read the downregulateddeseqfinal.csv file into a DataFrame
    downregulated_df = pd.read_csv('downregulatedfin1.csv')

    # Display the results
    st.header("EdgeR Results")
    st.write("DEGs Genes:")
    st.write(DEG_df)
    st.write("upregulated Genes:")
    st.write(upregulated_df)
    st.write("Downregulated Genes:")
    st.write(downregulated_df)

    # Give the user the option to download the csv files
    if st.button('Download DEG CSV'):
        DEG_df.to_csv('DEG.csv', index=False)
        st.success('File downloaded!')

    if st.button('Download Dpregulated Genes CSV'):
        downregulated_df.to_csv('upregulateddeseqfinal.csv', index=False)
        st.success('File downloaded!')

    if st.button('Download Downregulated Genes CSV'):
        downregulated_df.to_csv('downregulateddeseqfinal.csv', index=False)
        st.success('File downloaded!')



def main():
    st.sidebar.title("Select a Page:")
    app_mode = st.sidebar.selectbox("", ["Home", "Documentation", "Analysis"])

    # Show the appropriate page based on the user's selection
    if app_mode == "Home":
        home()
    elif app_mode == "Documentation":
        documentation()
    elif app_mode == "Analysis":
        analysis()



if __name__ == "__main__":
    main()