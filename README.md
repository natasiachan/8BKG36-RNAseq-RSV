# 8BKG36-RNAseq-RSV
RNA-seq analysis of mock A549  cells vs RSV infected
#### Preprocessed in Galaxy
- Data is single end, Illumina Nextseq 500 with 6 samples in FASTQ format
- SRR11517750–52 (mock) and SRR11517753–55 (RSV-infected A549 cells).
- (Quality control) Base quality was high with mostly in the green zone with a small drop at the end of the reads
- Reads were aligned to human reference genome with HISATS and RNA STAR but HISATS show a better alignment.
- Feature counts counted the number of reads per gene and annotateMYIDs was used to convert Entrex ID to gene symbol
#### Downstream analysis
- Metadata, featurecounts files were merged and describe each sample
- Counts were normalized with TMM and corrected for RNA composition and log2
- CPM was calculated for comparison
- PCA to see how samples are goruped
- P values were adjusted with Benjamini-Hochberg
- LogFC using mean log2 expression in RSV - mean in mock
- Adjustingp < 0.05 and log2FC > 1.
- Pathway analysis, Kegg using limma library as clusterprofiler could not be installed in R so I reference to the user guide and Ritchie et al., 2015
## Plots
## CPM vs TMM
expression of each gene in sample 50 after CPM and TMM normalization. All points lie above the diagonal line. I used TMM as the sample needed extra RNA composition
## PCA
RSV and mock are seperated showing that infection changes gene expression and shows the outlier.
Chose it to see if samples cluster 
## Volcano plot
Plotted with log2FC and -log10 adjusted p vlaue. Shows that genes were more up regulated than down regulated
I chose it to show the size and significant changes for all genes
## Heatmap
10 most up and 10 most down regulated. Up regulayed genes were interferon stimulated antiviral genes. Chose it to show the changes are consistent
## Boxplots
Expression of the 3 most up and down regulated to look closely at the individual top genes and the spread of replicated
## KEGG
These are virus infection pathways that share interferons and antiviral signalling. The mose enriched pathway is Influenza A.
I chose it to interpret the biological functions and the pathways fall into virus infection and antivral signalling
## P value histogram
The distribution of p value below 0.05 from t test. The number of genes are higher for small P values and decrease towards 0.05
Chose it to check if these are more small p-values than expected by chance
