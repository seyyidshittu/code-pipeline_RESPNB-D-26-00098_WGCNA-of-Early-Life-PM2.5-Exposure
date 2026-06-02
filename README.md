# -----------------------------
# Step 1: Install & Load Packages
# -----------------------------

# Install BiocManager if not installed
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

# Bioconductor packages
bioc_packages <- c(
  "WGCNA",
  "mogene20sttranscriptcluster.db",
  "oligo",
  "pd.mogene.2.0.st",
  "annotate",
  "limma",
  "org.Mm.eg.db",
  "clusterProfiler"
)

for(pkg in bioc_packages){
  if(!requireNamespace(pkg, quietly = TRUE)){
    BiocManager::install(pkg, ask = FALSE)
  }
}

# CRAN packages
cran_packages <- c("ggplot2", "factoextra", "ggrepel", "dplyr")
for(pkg in cran_packages){
  if(!require(pkg, character.only = TRUE)){
    install.packages(pkg)
  }
}

# Load libraries
library(WGCNA)
library(mogene20sttranscriptcluster.db)
library(oligo)
library(pd.mogene.2.0.st)
library(annotate)
library(limma)
library(org.Mm.eg.db)
library(clusterProfiler)
library(ggplot2)
library(factoextra)
library(ggrepel)
library(dplyr)



# -----------------------------
# Step 2: Load CEL files & Normalize
# -----------------------------

# Set working directory to the folder with raw CEL files
setwd("/Users/halimaabdulsalam/My_files/Mouse_lung_gene_expression/GSE104656_RAW/")

# List all CEL files (compressed .CEL.gz)
cel_files <- list.files(pattern = "\\.CEL.gz$")
cel_files

# Extract sample names (remove platform suffix)
sample_names <- gsub("_MoGene-2_0-st_.*", "", cel_files)

# Read CEL files
raw_data <- read.celfiles(cel_files)
sampleNames(raw_data) <- sample_names
sampleNames(raw_data)

# RMA normalization
norm_data <- rma(raw_data)
expr_matrix <- exprs(norm_data)
dim(expr_matrix)  # genes x samples

result_folder <- "/Users/halimaabdulsalam/My_files/Mouse_lung_gene_expression/Deliverables"

write.csv(expr_matrix, file = file.path(result_folder, "GSE104656_RMA_normalised_expression_matrix.csv"))

# -----------------------------
# QC: Boxplots of raw & normalized data
# -----------------------------

# Boxplot of raw intensities (core probes)
par(mar = c(10, 4, 4, 2) + 0.1)
boxplot(raw_data,
        target = "core",
        col = rainbow(ncol(expr_matrix)),
        main = "Raw Intensities",
        outline = FALSE,
        las = 2)

# Boxplot of normalized expression
boxplot(expr_matrix,
        col = rainbow(ncol(expr_matrix)),
        main = "RMA Normalised Expression",
        outline = FALSE,
        las = 2)

# Density plot of normalized data
par(mar = c(2, 4, 4, 2) + 0.1)
plotDensities(expr_matrix,
              main = "Density Plot of RMA Normalised Data",
              col = rainbow(ncol(expr_matrix)),
              legend = FALSE)


# -----------------------------
# Step 3: Create Metadata Table
# -----------------------------

# Sample names
sample_names <- colnames(expr_matrix)

# Initialize metadata dataframe
metadata <- data.frame(SampleName = sample_names, stringsAsFactors = FALSE)

# Extract GEO accession (e.g., GSM numbers)
metadata$GEO <- sub("^(GSM[0-9]+)_.*", "\\1", metadata$SampleName)

# Extract Mouse ID / Number
metadata$MouseID <- sub("^GSM[0-9]+_([0-9]+)_.*", "\\1", metadata$SampleName)

# Extract TimepointSuffix
metadata$TimepointSuffix <- sub("^GSM[0-9]+_[0-9]+_(.*)$", "\\1", metadata$SampleName)

# Split TimepointSuffix into Timepoint and Group
metadata$Timepoint <- sub("(14|18|40).*", "\\1", metadata$TimepointSuffix)
metadata$Group <- sub(".*(AF|P)$", "\\1", metadata$TimepointSuffix)

# Map Group to descriptive names
metadata$Group <- ifelse(metadata$Group == "AF", "Control", "PM2.5")

# Map Timepoint to full developmental stage names
metadata$TimepointFull <- ifelse(metadata$Timepoint == "14", "E14.5",
                                 ifelse(metadata$Timepoint == "18", "E18.5", "P40"))

# Drop intermediate column if desired
metadata$TimepointSuffix <- NULL
write.csv(metadata, file = file.path(result_folder, "Metadata_GSE104656.csv"))


head(metadata)





# -----------------------------
# Step 3b: PCA & Outlier Detection
# -----------------------------

# Check sample order
stopifnot(all(colnames(expr_matrix) == metadata$SampleName))

# Transpose expression matrix for PCA (samples in rows)
pca_res <- prcomp(t(expr_matrix), scale. = TRUE)

# Variance explained
summary(pca_res)

# PCA dataframe
pca_df <- data.frame(pca_res$x[,1:2],  # First two PCs
                     Sample = metadata$SampleName,
                     Group = metadata$Group,
                     Timepoint = metadata$TimepointFull)

# Factor levels for plotting
pca_df$Group <- factor(pca_df$Group, levels = c("Control", "PM2.5"))
pca_df$Timepoint <- factor(pca_df$Timepoint, levels = c("E14.5", "E18.5", "P40"))

# PCA plot
library(ggrepel)
ggplot(pca_df, aes(x = PC1, y = PC2, color = Group, shape = Timepoint)) +
  geom_point(size = 4) +
  geom_text_repel(aes(label = Sample), size = 3) +
  labs(title = "PCA of RMA-normalised Mouse Lung Samples",
       x = paste0("PC1 (", round(100*summary(pca_res)$importance[2,1],1), "%)"),
       y = paste0("PC2 (", round(100*summary(pca_res)$importance[2,2],1), "%)")) +
  theme_bw()


# -----------------------------
# Step 3c: Identify Outliers (Optional)
# -----------------------------

# Compute Euclidean distance to PCA centroid
centroid <- colMeans(pca_df[,1:2])
pca_df$dist_to_center <- sqrt((pca_df$PC1 - centroid[1])^2 + (pca_df$PC2 - centroid[2])^2)

# Sort by distance
pca_df[order(-pca_df$dist_to_center), ]

# Example: remove most extreme outlier
outlier_sample <- "GSM2805128_34_14P"  # replace with your detected outlier
expr_matrix_filt <- expr_matrix[, colnames(expr_matrix) != outlier_sample]
metadata_filt <- metadata[metadata$SampleName != outlier_sample, ]

# Sanity check
stopifnot(ncol(expr_matrix_filt) == nrow(metadata_filt))

# -----------------------------
# Step 4: Variance Filtering
# -----------------------------

# Check dimensions of filtered expression matrix
dim(expr_matrix_filt)

# Compute gene-wise variance
gene_variance <- apply(expr_matrix_filt, 1, var)

# Choose top 25% most variable genes
variance_cutoff <- quantile(gene_variance, 0.75)

# Filter genes
expr_matrix_var <- expr_matrix_filt[gene_variance >= variance_cutoff, ]

# Check dimensions after filtering
dim(expr_matrix_var)


# -----------------------------
# Step 4b: Quick QC – Boxplot
# -----------------------------

par(mar = c(10, 4, 4, 2) + 0.1)
boxplot(expr_matrix_var,
        col = rainbow(ncol(expr_matrix_var)),
        main = "Variance-filtered Expression Matrix",
        outline = FALSE,
        las = 2)

write.csv(expr_matrix_var, file = file.path(result_folder, "GSE104656_RMA_varianceFiltered_expression_matrix.csv"))

# Save filtered data for reproducibility
save(expr_matrix_var,
     metadata_filt,
     file = "GSE104656_RMA_QC_varianceFiltered.RData")



# -----------------------------
# Step 5a: Enable multi-threading for WGCNA
# -----------------------------
library(WGCNA)
enableWGCNAThreads()  # allows parallel processing

# -----------------------------
# Step 5b: Prepare data
# -----------------------------
# WGCNA expects: rows = samples, columns = genes
datExpr <- t(expr_matrix_var)
dim(datExpr)  # should be n_samples x n_genes

# Check for missing values or bad genes/samples
gsg <- goodSamplesGenes(datExpr, verbose = 3)
gsg$allOK  # should return TRUE


# -----------------------------
# Step 5c: Sample clustering – final QC
# -----------------------------
sampleTree <- hclust(dist(datExpr), method = "average")

# Plot dendrogram to check for outliers
plot(sampleTree,
     main = "Sample Clustering to Detect Outliers",
     xlab = "",
     sub = "")


# -----------------------------
# Step 5d: Choose soft-thresholding power (β)
# -----------------------------
powers <- c(1:20)  # candidate powers
sft <- pickSoftThreshold(datExpr,
                         powerVector = powers,
                         verbose = 5)

# Plot scale-free topology fit
par(mfrow = c(1,2))
# Scale-free topology fit
plot(sft$fitIndices[,1],
     -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     type = "n",
     xlab = "Soft Threshold (power)",
     ylab = "Scale Free Topology Model Fit (R^2)",
     main = "Scale Independence")
text(sft$fitIndices[,1],
     -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels = powers, cex = 0.8, col = "red")
abline(h = 0.8, col = "red")

# Mean connectivity
plot(sft$fitIndices[,1],
     sft$fitIndices[,5],
     type = "n",
     xlab = "Soft Threshold (power)",
     ylab = "Mean Connectivity",
     main = "Mean Connectivity")
text(sft$fitIndices[,1],
     sft$fitIndices[,5],
     labels = powers, cex = 0.8, col = "red")


# -----------------------------
# Step 5e: Construct adjacency & TOM matrices
# -----------------------------
softPower <- 12  # choose based on scale-free plot

# Compute adjacency matrix (signed network)
adjacency <- adjacency(datExpr, power = softPower, type = "signed")

# Compute topological overlap matrix (TOM)
TOM <- TOMsimilarity(adjacency, TOMType = "signed")
dissTOM <- 1 - TOM

# -----------------------------
# Step 5f: Hierarchical clustering of genes
# -----------------------------
geneTree <- hclust(as.dist(dissTOM), method = "average")
plot(geneTree, main = "Gene Clustering Dendrogram", xlab = "", sub = "")

# -----------------------------
# Step 5g: Dynamic Tree Cut to detect modules
# -----------------------------
dynamicMods <- cutreeDynamic(
  dendro = geneTree,
  distM = dissTOM,
  deepSplit = 2,
  pamRespectsDendro = FALSE,
  minClusterSize = 30
)

# Convert numeric module labels to colors
dynamicColors <- labels2colors(dynamicMods)
table(dynamicColors)

# Visualize dendrogram with module colors
plotDendroAndColors(
  geneTree,
  dynamicColors,
  "Dynamic Tree Cut",
  dendroLabels = FALSE,
  hang = 0.03,
  addGuide = TRUE,
  guideHang = 0.05
)


# -----------------------------
# Step 5h: Calculate module eigengenes & merge similar modules
# -----------------------------
MEList <- moduleEigengenes(datExpr, colors = dynamicColors)
MEs <- MEList$eigengenes

# Compute dissimilarity of module eigengenes
MEDiss <- 1 - cor(MEs)
METree <- hclust(as.dist(MEDiss), method = "average")
plot(METree, main = "Clustering of Module Eigengenes")

# Merge modules with correlation > 0.75
mergeCutHeight <- 0.25
merge <- mergeCloseModules(datExpr, dynamicColors, cutHeight = mergeCutHeight, verbose = 3)
mergedColors <- merge$colors
mergedMEs <- merge$newMEs

# Visualize merged modules
plotDendroAndColors(
  geneTree,
  cbind(dynamicColors, mergedColors),
  c("Initial Modules", "Merged Modules"),
  dendroLabels = FALSE,
  hang = 0.03,
  addGuide = TRUE,
  guideHang = 0.05
)
table(mergedColors)

# export initial (dynamic) and merged module assignment
dynamic_module_assignments <- data.frame(Gene = colnames(datExpr),Module = dynamicColors)
write.csv(dynamic_module_assignments, file = file.path(result_folder, "WGCNA_initial_module_assignments.csv"),row.names = FALSE)

# export initial (dynamic) and merged module assignment
merged_module_assignments <- data.frame(Gene = colnames(datExpr),Module = mergedColors)
write.csv(merged_module_assignments, file = file.path(result_folder, "WGCNA_merged_module_assignments.csv"),row.names = FALSE)


# -----------------------------
# Step 6a: Create trait data
# -----------------------------
# Extract sample names
sampleNames <- rownames(datExpr)

# Build trait data frame
traitData <- data.frame(
  Exposure = ifelse(grepl("P$", sampleNames), 1, 0),  # PM2.5 = 1, Control = 0
  Timepoint = ifelse(grepl("_14", sampleNames), "E14.5",
                     ifelse(grepl("_18", sampleNames), "E18.5", "P40"))
)

rownames(traitData) <- sampleNames

# Convert timepoint to numeric for correlation
traitData$TimepointNum <- as.numeric(factor(
  traitData$Timepoint,
  levels = c("E14.5", "E18.5", "P40")
))

head(traitData)

# -----------------------------
# Step 6b: Correlate module eigengenes with traits
# -----------------------------
moduleTraitCor <- cor(mergedMEs, traitData[, c("Exposure", "TimepointNum")], use = "p")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nSamples = nrow(datExpr))

# Create text matrix for heatmap (correlation + p-value)
textMatrix <- paste0(
  signif(moduleTraitCor, 2), "\n(",
  signif(moduleTraitPvalue, 1), ")"
)
dim(textMatrix) <- dim(moduleTraitCor)

# save trait correlation matrix
write.csv(
  moduleTraitCor,
  file = file.path(result_folder, "WGCNA_module_trait_correlations.csv")
)


# -----------------------------
# Step 6c: Visualize module–trait relationships
# -----------------------------
# Clear any existing plots
dev.off()  

# Plot heatmap
par(mar = c(8, 8, 4, 2) + 0.1)  # adjust margins

labeledHeatmap(
  Matrix = moduleTraitCor,
  xLabels = c("PM2.5 Exposure", "Developmental Timepoint"),
  yLabels = names(mergedMEs),
  ySymbols = names(mergedMEs),
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = textMatrix,
  setStdMargins = FALSE,
  cex.text = 0.7,
  zlim = c(-1, 1),
  main = "Module–Trait Relationships"
)

# -----------------------------
# Step 7a: Extract genes from Blue and Black modules
# -----------------------------
blueGenes  <- colnames(datExpr)[mergedColors == "blue"]
blackGenes <- colnames(datExpr)[mergedColors == "black"]

length(blueGenes)  # Number of genes in Blue module
length(blackGenes) # Number of genes in Black module

# -----------------------------
# Step 7b: Map probe IDs to Entrez IDs
# -----------------------------
library(AnnotationDbi)
library(mogene20sttranscriptcluster.db)

# Blue module Entrez IDs
blue_entrez <- mapIds(
  mogene20sttranscriptcluster.db,
  keys = blueGenes,
  column = "ENTREZID",
  keytype = "PROBEID",
  multiVals = "first"
)

# Black module Entrez IDs
black_entrez <- mapIds(
  mogene20sttranscriptcluster.db,
  keys = blackGenes,
  column = "ENTREZID",
  keytype = "PROBEID",
  multiVals = "first"
)

# Remove NAs
blue_entrez  <- na.omit(blue_entrez)
black_entrez <- na.omit(black_entrez)

# -----------------------------
# Step 7c: Perform GO enrichment (Biological Process)
# -----------------------------
library(clusterProfiler)
library(org.Mm.eg.db)

# Blue module GO BP
ego_blue <- enrichGO(
  gene          = blue_entrez,
  OrgDb         = org.Mm.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  readable      = TRUE
)

# Black module GO BP
ego_black <- enrichGO(
  gene          = black_entrez,
  OrgDb         = org.Mm.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  readable      = TRUE
)

#export GO enrichment tables

write.csv(as.data.frame(ego_blue), file = file.path(result_folder, "GO_BP_blue_module.csv"), row.names = FALSE)

write.csv(as.data.frame(ego_black), file = file.path(result_folder, "GO_BP_black_module.csv"),row.names = FALSE)


# -----------------------------
# Step 7d: Visualize GO enrichment
# -----------------------------
library(ggplot2)
library(enrichplot)

# Dotplot for Blue module
dotplot(ego_blue, showCategory = 15, label_format = 40) +
  ggtitle("GO Biological Process – Blue Module") +
  theme(axis.text.y = element_text(size = 10))

# Dotplot for Black module
dotplot(ego_black, showCategory = 15, label_format = 40) +
  ggtitle("GO Biological Process – Black Module") +
  theme(axis.text.y = element_text(size = 10))



# -----------------------------
# Step 8a: Calculate Module Membership (MM) and Gene Significance (GS)
# -----------------------------
# Module Membership: correlation of each gene with its module eigengene
MM <- as.data.frame(cor(datExpr, mergedMEs, use = "p"))
MM_pvalue <- as.data.frame(corPvalueStudent(as.matrix(MM), nrow(datExpr)))

# Gene Significance: correlation with trait of interest (development / PM2.5)
GS_dev <- as.data.frame(cor(datExpr, traitData$TimepointNum, use = "p"))
colnames(GS_dev) <- "GS.Timepoint"
GS_pvalue <- as.data.frame(corPvalueStudent(as.matrix(GS_dev), nrow(datExpr)))


# -----------------------------
# Step 8b: Map probe IDs to gene symbols
# -----------------------------
all_genes <- colnames(datExpr)

gene_symbols <- mapIds(
  mogene20sttranscriptcluster.db,
  keys = all_genes,
  column = "SYMBOL",
  keytype = "PROBEID",
  multiVals = "first"
) %>% na.omit()

# Attach gene names to module colors
names(mergedColors) <- colnames(datExpr)

# Keep only probes with valid symbols
datExpr <- datExpr[, names(gene_symbols)]
MM <- MM[names(gene_symbols), ]
GS_dev <- GS_dev[names(gene_symbols), , drop = FALSE]
mergedColors <- mergedColors[names(gene_symbols)]

# Plot MM vs GS
module <- "blue" # change to black to plot black
moduleGenes <- mergedColors == module

# Calculate correlation and p-value
corr <- cor(MM[moduleGenes, paste0("ME", module)],
            GS_dev[moduleGenes, 1], use = "p")
nSamples <- nrow(datExpr)
pval <- corPvalueStudent(corr, nSamples)


plot(
  abs(MM[moduleGenes, paste0("ME", module)]),
  abs(GS_dev[moduleGenes, 1]),
  xlab = paste("Module Membership in", module, "module"),
  ylab = "Gene Significance (Timepoint)",
  col  = module,
  pch  = 16
)

abline(lm(
  abs(GS_dev[moduleGenes, 1]) ~ abs(MM[moduleGenes, paste0("ME", module)])
), col = "red", lwd = 2)

# Add correlation and p-value to the title
title(main = paste0("MM vs GS: ", module, " module\n",
                    "Corr = ", signif(corr, 2),
                    ", p = ", signif(pval, 2)))

# -----------------------------
# Step 8c: Identify hub genes for each module
# -----------------------------

library(dplyr)

# Function to identify top hub genes in a WGCNA module
getHubGenes <- function(moduleColor, n = 10) {
  
  moduleGenes <- mergedColors == moduleColor
  # Create data frame with Module Membership (MM) and Gene Significance (GS)
  data.frame(
    ProbeID = colnames(datExpr)[moduleGenes],
    MM = MM[moduleGenes, paste0("ME", moduleColor)],
    GS = GS_dev[moduleGenes, 1],
    stringsAsFactors = FALSE
  ) %>%
    # Calculate absolute values for ranking
    mutate(
      absMM = abs(MM),
      absGS = abs(GS),
      Module = moduleColor
    ) %>%
    arrange(desc(absMM), desc(absGS)) %>%
    slice_head(n = n)
}
# Get hub genes for blue and black modules
hub_blue  <- getHubGenes("blue",  10)
hub_black <- getHubGenes("black", 10)
# Combine hub gene lists
hub_genes_all <- bind_rows(hub_blue, hub_black)
# Export hub genes to CSV
write.csv(
  hub_genes_all,
  file.path(result_folder, "WGCNA_hub_genes.csv"),
  row.names = FALSE
)


# -----------------------------
# Step 9: DEG + WGCNA Integration (PM2.5-Focused)
# -----------------------------
# -----------------------------
# Step 9.1: Expression + metadata alignment
# -----------------------------
library(limma)

# Transpose expression matrix to genes × samples format
expr_matrix <- t(datExpr)   # genes × samples
metadata <- metadata_filt
rownames(metadata) <- metadata$SampleName
metadata <- metadata[colnames(expr_matrix), ] # Align metadata with expression data

# Verify alignment
stopifnot(all(colnames(expr_matrix) == rownames(metadata)))

# -----------------------------
# Step 9.2: Build a PM2.5-aware design matrix
# -----------------------------
metadata$Group <- factor(metadata$Group, levels = c("Control", "PM2.5"))
metadata$Timepoint <- factor(metadata$Timepoint)

# Design matrix includes both timepoint and treatment effects
design <- model.matrix(~ Timepoint + Group, data = metadata)

# -----------------------------
# Step 9.3 Differential expression (limma)
# -----------------------------
fit <- lmFit(expr_matrix, design) # Fit linear model
fit <- eBayes(fit) # Empirical Bayes moderation

# Extract DEGs for PM2.5 vs Control comparison
deg_PM25 <- topTable(
  fit,
  coef = "GroupPM2.5",
  number = Inf,
  adjust.method = "BH"
)

write.csv(
  deg_PM25,
  file.path(result_folder, "DEG_PM25_full.csv")
)

# -----------------------------
# Step 9.4 Define PM2.5-responsive genes (relaxed)
# -----------------------------
# Strict cutoff: FDR < 5% and |logFC| > 0.5
deg_PM25_strict <- subset(
  deg_PM25,
  adj.P.Val < 0.05 & abs(logFC) > 0.5
)

# Relaxed cutoff: nominal p-value < 1% and |logFC| > 0.5
deg_PM25_relaxed <- subset(
  deg_PM25,
  P.Value < 0.01 & abs(logFC) > 0.5
)

dim(deg_PM25_strict)
dim(deg_PM25_relaxed)

write.csv(
  deg_PM25_strict,
  file.path(result_folder, "DEG_PM25_strict.csv"),
  row.names = TRUE
)

write.csv(
  deg_PM25_relaxed,
  file.path(result_folder, "DEG_PM25_relaxed.csv"),
  row.names = TRUE
)

# Volcano plot visualization
plot(deg_PM25$logFC, -log10(deg_PM25$P.Value),
     pch=20, cex=0.5, col=ifelse(rownames(deg_PM25) %in% rownames(deg_PM25_relaxed), "red", "grey"))
abline(h=-log10(0.01), col="blue", lty=2)
abline(v=c(-0.5, 0.5), col="blue", lty=2)



# -----------------------------
# Step 9.5 Overlay PM2.5 DEGs onto WGCNA modules
# -----------------------------
names(mergedColors) <- colnames(datExpr)

# Extract PM2.5 DEGs that belong to blue and black modules
PM25_blue  <- rownames(deg_PM25_relaxed)[mergedColors[rownames(deg_PM25_relaxed)] == "blue"]
PM25_black <- rownames(deg_PM25_relaxed)[mergedColors[rownames(deg_PM25_relaxed)] == "black"]

PM25_blue
PM25_black


# Here

# -----------------------------
# STEP 10: Cytoscape Network Integration (PM2.5 Overlay on WGCNA Modules)
# -----------------------------
# 10.1 Extract PM2.5-centered subnetworks
# Compute TOM from expression data
TOM <- TOMsimilarityFromExpr(datExpr, power = 12, networkType = "signed")

# Assign dimnames to TOM
dimnames(TOM) <- list(colnames(datExpr), colnames(datExpr))

# Function to extract subnetwork around PM2.5-responsive genes
extract_pm25_subnetwork <- function(TOM, pm25_genes, module_genes, topN = 5) {
  
  seeds <- intersect(pm25_genes, module_genes)
  if (length(seeds) == 0) stop("No PM2.5 genes in module.")
 
  neighbors <- unique(unlist(lapply(seeds, function(g) {
    w <- TOM[g, module_genes]
    names(sort(w, decreasing = TRUE))[1:topN]
  })))
 
  nodes <- unique(c(seeds, neighbors))
  
  subTOM <- TOM[nodes, nodes, drop = FALSE]
  diag(subTOM) <- 0
  
  idx <- which(upper.tri(subTOM), arr.ind = TRUE)
  
  data.frame(
    from = rownames(subTOM)[idx[,1]],
    to = colnames(subTOM)[idx[,2]],
    weight = subTOM[idx],
    stringsAsFactors = FALSE
  )
}
# Get all genes in blue and black modules
blueGenes  <- colnames(datExpr)[mergedColors == "blue"]
blackGenes <- colnames(datExpr)[mergedColors == "black"]
# Extract PM2.5-focused subnetworks
edges_blue_PM25  <- extract_pm25_subnetwork(TOM, PM25_blue,  blueGenes)
edges_black_PM25 <- extract_pm25_subnetwork(TOM, PM25_black, blackGenes)

# -----------------------------
# STEP 10.2: Build gene annotation table
# -----------------------------
library(AnnotationDbi)
library(mogene20sttranscriptcluster.db)

# Map probe IDs to gene symbols
gene_annotation <- data.frame(
  ProbeID = colnames(datExpr),
  Symbol = mapIds(
    mogene20sttranscriptcluster.db,
    keys = colnames(datExpr),
    column = "SYMBOL",
    keytype = "PROBEID",
    multiVals = "first"
  ),
  stringsAsFactors = FALSE
)
# Use gene symbol if available, otherwise use probe ID
gene_annotation$Label <- ifelse(
  is.na(gene_annotation$Symbol),
  gene_annotation$ProbeID,
  gene_annotation$Symbol
)
# Add PM2.5 DEG information to annotation
pm25_annot <- deg_PM25 %>%
  tibble::rownames_to_column("ProbeID") %>%
  dplyr::select(ProbeID, logFC, P.Value) %>%
  mutate(
    PM25_DEG = ifelse(P.Value < 0.01 & abs(logFC) > 0.5, "Yes", "No")
  )

# -----------------------------
# STEP 10.3: Build Cytoscape Node Tables (Blue & Black)
# -----------------------------
build_node_table <- function(edges, module) {
  # Get unique nodes from edge list
  nodes <- unique(c(edges$from, edges$to))
  # Create node table with annotations
  data.frame(ProbeID = nodes) %>%
    left_join(gene_annotation, by = "ProbeID") %>%
    left_join(pm25_annot, by = "ProbeID") %>%
    mutate(
      PM25_DEG = ifelse(is.na(PM25_DEG), "No", PM25_DEG),
      Module = module,
      MM = MM[ProbeID, paste0("ME", module)]
    )
}
# Build node tables for both modules
nodes_blue_PM25  <- build_node_table(edges_blue_PM25,  "blue")
nodes_black_PM25 <- build_node_table(edges_black_PM25, "black")

# -----------------------------
# STEP 10.4: Annotate edges with SYMBOL labels
# -----------------------------
annotate_edges <- function(edges, nodes) {
  # Create mapping from ProbeID to Symbol
  map <- nodes %>% select(ProbeID, Label)
  # Replace ProbeIDs with gene symbols in edge list
  edges %>%
    left_join(map, by = c("from" = "ProbeID")) %>%
    rename(source = Label) %>%
    left_join(map, by = c("to" = "ProbeID")) %>%
    rename(target = Label) %>%
    select(source, target, weight)
}

edges_blue_PM25_sym  <- annotate_edges(edges_blue_PM25,  nodes_blue_PM25)
edges_black_PM25_sym <- annotate_edges(edges_black_PM25, nodes_black_PM25)

# -----------------------------
# Step 10.5: Add HubGene annotation for Cytoscape
# -----------------------------

# Make vectors of hub gene ProbeIDs
hub_genes_blue <- hub_blue$ProbeID
hub_genes_black <- hub_black$ProbeID

# Add HubGene column to Blue nodes
nodes_blue_PM25$HubGene <- ifelse(nodes_blue_PM25$ProbeID %in% hub_genes_blue, "Yes", "No")

# Add HubGene column to Black nodes
nodes_black_PM25$HubGene <- ifelse(nodes_black_PM25$ProbeID %in% hub_genes_black, "Yes", "No")

# -----------------------------
# Step 10.6: Export Cytoscape files
# -----------------------------
write.table(
  nodes_blue_PM25,
  file.path(result_folder, "Figure2_Blue_nodes_withHub.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

write.table(
  nodes_black_PM25,
  file.path(result_folder, "Figure2_Black_nodes_withHub.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

# Edge tables remain the same
write.table(
  edges_blue_PM25_sym,
  file.path(result_folder, "Figure2_Blue_edges.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

write.table(
  edges_black_PM25_sym,
  file.path(result_folder, "Figure2_Black_edges.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)























