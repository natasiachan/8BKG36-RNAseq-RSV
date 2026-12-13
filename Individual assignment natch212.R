#organising
count.50mock<-read.delim("count.50")
count.51mock<-read.delim("count.51")
count.52mock<-read.delim("count.52")
count.53rsv<-read.delim("count.53")
count.54rsv<-read.delim("count.54")
count.55rsv<-read.delim("count.55")
feature.50mock<-read.delim("feature.50")
feature.51mock<-read.delim("feature.51")
feature.52mock<-read.delim("feature.52")
feature.53rsv<-read.delim("feature.53")
feature.54rsv<-read.delim("feature.54")
feature.55rsv<-read.delim("feature.55")
#Merging
count_table <- data.frame(mock_50 = feature.50mock[, 2],
                          mock_51 = feature.51mock[, 2],
                          mock_52 = feature.52mock[, 2],
                          rsv_53  = feature.53rsv[, 2],
                          rsv_54  = feature.54rsv[, 2],
                          rsv_55  = feature.55rsv[, 2])
count_table
rownames(count_table) <- feature.50mock$Geneid
# Metadata
# Creating a metadata file
md <- data.frame(colnames(count_table))
colnames(md) <- "SampleID"
md$group <- rep(c("mock", "RSV"), times = c(3,3))
md$Sampletype <- "A549"
md$Organism <- rep("Homo sapiens", times = 6)
md$Treatment <- rep(c("Mock", "RSV"), times = c(3,3))
md$Strain <- rep(c("NA", "A2"), times = c(3,3))
md$MOI <-rep(c("0", "2"), times = c(3,3))
md$Time <-"24 hrs"
md$instrument <- rep("NextSeq500", times = 6)
md
#####Normalization using counts per million########
sequencing_depth <- colSums(count_table)
count_subset_CPM <- count_table
for (n in 1:ncol(count_table)) {
  count_subset_CPM[, n] <- 1e6 * count_table[, n] / sequencing_depth[n]
}
#Avoiding log2 (0) for genes with very low counts
count_subset_logCPM <- log2(count_subset_CPM + 1)
head(count_subset_logCPM)
summary(count_subset_logCPM)
#featureCounts Summary and FastQC reports for sample 50
#sample 50 was much lower than samples 51 and 52
annotation <- read.delim("count.50") 
annotation[annotation$SYMBOL == "IFI30", ]
#Specific position
annotation[which(annotation$SYMBOL == "IFI30"), ]
count_subset_logCPM["10437", ]
annotation[which(annotation$SYMBOL == "WASH7P"), ]
count_subset_logCPM["653635", ]
#WASH7P is expressed in low levels
# Mean log2 expression per gene in each group
count_subset_logCPM$sens_mean <- rowMeans(count_subset_logCPM[, 1:3])
count_subset_logCPM$res_mean  <- rowMeans(count_subset_logCPM[, 4:6])
count_subset_logCPM$sens_mean
#Used claude because I could not find the code for mean
head(count_subset_logCPM[, c("sens_mean", "res_mean")])
#TMM to compare#
library(edgeR)
count_matrix <- as.matrix(count_table) 
1
dge <- DGEList(counts = count_matrix) 
dge <- calcNormFactors(dge, method = "TMM") 
count_subset_TMM_CPM <- cpm(dge) 
count_subset_TMM_logCPM <- log2(count_subset_TMM_CPM + 1) 
compare_sample <- colnames(count_table)[1]
plot(count_subset_logCPM[, compare_sample], 
     count_subset_TMM_logCPM[, compare_sample], 
     xlab = "log2(CPM + 1)", 
     ylab = "log2(TMM-normalized CPM + 1)", 
     main = paste("CPM vs TMM:",compare_sample), 
     pch = 16, 
     cex = 0.5)
abline(a = 0, b = 1, lty = 2, lwd = 2)
#TMM gives sens_50 higher values than CPM, sample needed to be adjusted upwards
pval_WASH7P <- t.test(as.numeric(count_subset_logCPM["653635", 1:3]),
                      as.numeric(count_subset_logCPM["653635", 4:6]),
                      alternative = "two.sided")
pval_WASH7P$p.value
#t-test and genes with no expression cannot be tested
p_value <- data.frame(p_value = rep(0, nrow(count_subset_TMM_logCPM)))
rownames(p_value) <- rownames(count_subset_TMM_logCPM)
#sd as previouslt tested it showed that data are essentially constant
#As there were many low count genes
for (i in 1:nrow(count_subset_TMM_logCPM)){
  p_value$p_value[i] <- t.test(count_subset_TMM_logCPM[i, 1:3],
                               count_subset_TMM_logCPM[i, 4:6],
                               alternative = "two.sided")$p.value}
p_value
head(p_value)
#Keep only significant genes
sig_pval <- p_value[p_value$p_value < 0.05, , drop = FALSE]
#Getting the expression of significant genes
names_sig_genes <-rownames(sig_pval)
sig_genes <-subset(count_subset_TMM_logCPM, rownames(count_subset_TMM_logCPM) %in% names_sig_genes)
gene_expression <-count_subset_TMM_logCPM
#Adjusting p-values for multiple analysis
pvalue_numeric <-as.numeric(p_value$p_value)
FDR_pvalue <- as.data.frame(p.adjust(pvalue_numeric, method = "BH"))
rownames(FDR_pvalue) <- rownames(p_value)
colnames(FDR_pvalue) <- "padjusted"
sum(FDR_pvalue$padjusted < 0.05)
#Calculating LOgFc.R
log2FC_mock <-rowMeans(gene_expression[,1:3])
log2FC_RSV  <-rowMeans(gene_expression[,4:6])
log2FC <-as.data.frame(log2FC_RSV - log2FC_mock)
colnames(log2FC) <-"log2FoldChange"
#results
head(log2FC)
#Volcano plot
library(ggplot2)
library(dplyr)
FDR_pvalue$log2FC <- log2FC$log2FoldChange 
p <-FDR_pvalue %>%
  ggplot(mapping = aes(x=log2FC, y=-log10(padjusted)))+
  geom_point()+
  theme_minimal()
p2 <-p +
  geom_hline(yintercept = -log10(0.05), col="red")
p2
FDR_pvalue$diffexpressed <- "NO"
FDR_pvalue$diffexpressed[which(FDR_pvalue$log2FC > 1 & FDR_pvalue$padjusted < 0.05)] <- "UP"
FDR_pvalue$diffexpressed[which(FDR_pvalue$log2FC < -1 & FDR_pvalue$padjusted < 0.05)] <- "DOWN"
p <-FDR_pvalue %>%
  ggplot(mapping=aes(x=log2FC, y=-log10(padjusted), col=diffexpressed))+
  geom_point()+
  theme_minimal()
p2 <-p +
  geom_hline(yintercept = -log10(0.05), col="red")+
  geom_vline(xintercept= c(-1,1), col="red") # add lines for log2FC -1 and 1
p2
mycolors <- c("blue", "red", "black")
names(mycolors) <- c("DOWN", "UP", "NO")
p3 <- p2+
  scale_color_manual(values=mycolors)
p3
############heatmap
significant_DEGs <-FDR_pvalue[which(FDR_pvalue$padjusted < 0.05), , drop = FALSE]
significant_DEGs <-significant_DEGs[order(significant_DEGs$log2FC, decreasing = TRUE),,drop=FALSE]
significant_DEGs_subset <-significant_DEGs[c(1:20),]
names_subset <-rownames(significant_DEGs_subset)
sig_DEGs <-gene_expression %>%
  subset(rownames(gene_expression) %in% names_subset) %>%
  as.data.frame()
sapply(sig_DEGs, class) 
matrix_sig_DEGs <-as.matrix(sig_DEGs)
heatmap(matrix_sig_DEGs, scale="none", Colv=T, Rowv = F)
############pheatmap showing the upregulated
install.packages("pheatmap")
library(pheatmap)
pheatmap(matrix_sig_DEGs)
pheatmap(matrix_sig_DEGs, scale= "column", color = colorRampPalette(c("navy", "white", "pink"))(50),
         cluster_rows = T, cluster_cols = T)
pheatmap(matrix_sig_DEGs, scale= "column", color = colorRampPalette(c("navy", "white", "pink"))(256),
         cluster_rows = T, cluster_cols = T, border_color="black", labels_col = md$group)
#####Top 10 up and down
significant_DEGs <- significant_DEGs[order(significant_DEGs$log2FC, decreasing = TRUE),,drop=FALSE]
top10_up   <- significant_DEGs[c(1:10),]
top10_down <- significant_DEGs[order(significant_DEGs$log2FC),,drop=FALSE][c(1:10),]
significant_DEGs_subset <- rbind(top10_up, top10_down)
names_subset <- rownames(significant_DEGs_subset) 
sig_DEGs <- gene_expression %>%
  subset(rownames(gene_expression) %in% names_subset) %>%
  as.data.frame()
matrix_sig_DEGs <- as.matrix(sig_DEGs)
gene_names <- annotation$SYMBOL[match(rownames(matrix_sig_DEGs), annotation$ENTREZID)]
library(pheatmap)
pheatmap(matrix_sig_DEGs, scale= "column", color = colorRampPalette(c("navy", "white", "red"))(256),
         cluster_rows = T, cluster_cols = T, border_color="black", labels_col = md$group,
         labels_row = gene_names)

#############Boxplot
merged_data <-cbind(gene_expression, FDR_pvalue)
head(merged_data)
significant_genes <- merged_data[which(merged_data$padjusted < 0.05),]
top_up <- significant_genes[order(significant_genes$log2FC, decreasing = TRUE), ][1:3, ]
top_down <- significant_genes[order(significant_genes$log2FC), ][1:3, ]
selected_genes <- rbind(top_up, top_down)
selected_genes$geneID <- rownames(selected_genes)
#Only keeping the columns with the logcpm values for each sample
top_genes <-selected_genes[, c(1:6)]
top_genes$geneID <-rownames(top_genes)
plot_data <- tidyr::pivot_longer(top_genes,
                                 cols = -geneID,
                                 names_to = "SampleID",
                                 values_to = "logCPM")
plot_data <- merge(plot_data, md, by = "SampleID")
ggplot(plot_data, aes(x = group, y = logCPM, fill = group)) +
  geom_boxplot() +
  geom_jitter(width = 0.15, size = 2) +
  facet_wrap(~geneID, scales = "free_y") +
  theme_bw() +
  labs(x = "Condition", y = "logCPM") +
  theme(legend.position = "none")
plot_data$pvalue <- selected_genes$padjusted[
  match(plot_data$geneID, selected_genes$geneID)
]
ggplot(plot_data, aes(x = group, y = logCPM, fill = group)) +
  geom_boxplot(colour = "black") +
  geom_jitter(width = 0.15, size = 2) +
  facet_wrap(~geneID, scales = "free_y") +
  geom_text(data = selected_genes,
            aes(x = 1.5, y = Inf,
                label = paste0("Adj. p = ", signif(padjusted, 2))),
            inherit.aes = FALSE,
            vjust = 1.5) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  theme_bw() +
  labs(x = "Condition", y = "logCPM") +
  theme(legend.position = "none")
##############PCA
pca <-prcomp(t(gene_expression))
pca_data <-as.data.frame(pca$x)
pca_data$SampleID <-rownames(pca_data)
pca_data <-merge(pca_data, md, by = "SampleID")
ggplot(pca_data, aes(x = PC1, y = PC2, color = group)) +
  geom_point(size = 4) +
  theme_classic() +
  ggtitle("PCA of mock and RSV A549 cells")
######Pathway analysis
######I had issues with clusterprofile
####Used Limma instead and refered to the users guide
####Reference (Ritchie et al., 2015)
?kegga
limmaUsersGuide()
library(limma)
library(ggplot2)
DEG_entrez <-rownames(significant_DEGs)
background <-rownames(gene_expression)
kegg_results <-kegga(DEG_entrez, universe = background, species = "Hs")
#Adjusted p-values with Benjamini-Hochberg and keeping significant pathways
kegg_results$p.adjust <-p.adjust(kegg_results$P.DE, method = "BH")
kegg_results <-kegg_results[order(kegg_results$p.adjust), ]
sig_kegg <-kegg_results[kegg_results$p.adjust < 0.05, ]
sig_kegg
#Ploted the significant pathways of max 20
ggplot(head(sig_kegg, 20), aes(x = DE, y = reorder(Pathway, DE), size = DE, color = p.adjust)) +
  geom_point() +
  theme_bw() +
  xlab("Count") + ylab("") +
  ggtitle("Pathway analysis")
#####p-values
p_value %>% # plot all p-values from the test
ggplot(mapping = aes(x=p_value))+
geom_histogram(binwidth = 0.05, color="black", fill="blue")+
theme_bw()+
theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
p_value %>%
filter(p_value < 0.05) %>%
ggplot(mapping= aes(x=p_value))+
geom_histogram(binwidth = 0.005, fill= "khaki", color= "black", alpha=0.9)+
theme_light()+
theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())