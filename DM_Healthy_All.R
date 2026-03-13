# DM_Healthy dataset analysis all

setwd("/hpc/group/gerechtlab/Yaqing/Emily_DR_data")


###---------DM Dataset PreProcess-------
# libraries
library(Seurat)
library(dplyr)
library(SeuratObject)
#install.packages("R.utils")
library(R.utils)
library(ggplot2)

# Extract files
files <- list.files(pattern = "_matrix\\.tar")
for (f in files) {
  untar(f, exdir = gsub("_matrix\\.tar.*", "", f))
}


folders <- c(
  "./F20210805/F20210805_matrix_10X",
  "./JHB20210228/JHB20210228_matrix_10X",
  "./NAN20210317/NAN20210317_matrix_10X",
  "./NAN20210405/NAN20210405_matrix_10X",
  "./ZB20210429/ZB20210429_matrix_10X",
  "./ZB20210624/ZB20210624_matrix_10X"
)

for (f in folders) {
  files_to_compress <- list.files(f, pattern = "\\.mtx$", full.names = TRUE)
  for (file in files_to_compress) {
    R.utils::gzip(file, overwrite = TRUE)
  }
}


### Debug file path
for (f in folders) {
  cat("FOLDER:", f, "\n")
  cat("Normalized:", normalizePath(f, mustWork = FALSE), "\n")
  print(list.files(f))
  expected <- c("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz")
  paths <- file.path(f, expected)
  print(paths)
  print(file.exists(paths))
  cat("----\n")
}

# for (f in folders) {
#   # check for genes.tsv
#   genes_path <- file.path(f, "genes.tsv")
#   features_path <- file.path(f, "features.tsv")
#   
#   if (file.exists(genes_path) && !file.exists(features_path)) {
#     file.rename(genes_path, features_path)
#     message("Renamed genes.tsv → features.tsv in: ", f)
#   }
# }

for (f in folders) {
  print(list.files(f))
}

# sample_list <- list()
# 
# for (folder in folders) {
#   sample_name <- basename(folder)
#   data <- Read10X(folder)
#   sample_list[[sample_name]] <- CreateSeuratObject(counts = data, project = sample_name)
# }


# Example metadata table
metadata <- data.frame(
  SampleName = c("F20210805","JHB20210228","NAN20210317","NAN20210405","ZB20210429","ZB20210624"),
  Group = c("DM4","DM1","nDM1","DM2","DM3","nDM2"),
  Sex = c("Female","Male","Male","Male","Male","Male"),
  Age = c(73,50,66,72,36,56),
  PastHistory = c("Diabetes",
                  "Hypertension, diabetes, coronary heart disease",
                  "Lung cancer",
                  "Hypertension, diabetes",
                  "Diabetes",
                  "Unknown"),
  CauseOfDeath = c("Cardiovascular  events","Cerebral infarction","Lung cancer","Cerebral infarction","Cardiovascular events","Cardiovascular events")
)

for (folder in folders) {
  sample_name <- basename(folder)
  
  # Read data and create Seurat object
  data <- Read10X(folder)
  seurat_obj <- CreateSeuratObject(counts = data, project = sample_name)
  
  # Calculate mitochondrial percentage
  seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-")
  
  # Access counts using GetAssayData() (Seurat v5 syntax)
  counts <- GetAssayData(seurat_obj, assay = "RNA", layer = "counts")
  
  # Determine top 2% thresholds
  gene_counts <- Matrix::colSums(counts > 0)
  umi_counts <- Matrix::colSums(counts)
  gene_thresh <- quantile(gene_counts, 0.98)
  umi_thresh <- quantile(umi_counts, 0.98)
  
  # Filter cells
  seurat_obj <- subset(
    seurat_obj,
    subset = nFeature_RNA >= 200 &
      nFeature_RNA <= gene_thresh &
      nCount_RNA <= umi_thresh &
      percent.mt <= 50
  )
  
  # Filter genes expressed in >=5 cells
  counts_filtered <- counts[Matrix::rowSums(counts > 0) >= 5, ]
  seurat_obj <- seurat_obj[rownames(counts_filtered), ]
  
  # Add sample metadata
  meta_row <- metadata[metadata$SampleName == gsub("_matrix_10X","",sample_name), ]
  
  # Replicate metadata for each cell in the object
  meta_to_add <- meta_row[rep(1, ncol(seurat_obj)), ]
  rownames(meta_to_add) <- colnames(seurat_obj)
  
  seurat_obj <- AddMetaData(seurat_obj, meta_to_add)
  
  # Save filtered and annotated object
  sample_list[[sample_name]] <- seurat_obj
}

# Get the first object as the starting point
combined_seurat <- sample_list[[1]]

# Merge the remaining objects
if (length(sample_list) > 1) {
  for (i in 2:length(sample_list)) {
    # Merge all Seurat objects at once using merge()
    combined_seurat <- merge(
      x = sample_list[[1]],
      y = sample_list[-1],
      add.cell.ids = names(sample_list),
      project = "Combined_Retina"
    )
  }}
# Check the combined object
combined_seurat


# Check combined object
combined_seurat
# 23441 features across 43943 samples within 1 assay 
# in the paper: 43483 cells, this discrepency is likely due to the difference in the version of Seurat

# JoinLayer
combined_seurat[["RNA"]] <- JoinLayers(combined_seurat[["RNA"]])

### Normalization + scale + umap
#Gene expression matrix was normalized and scaled using functions NormalizeData and ScaleData. Top 2000 variable genes were selected by FindVariableFeatures for PCA analysis (Yu et al., 2024). Cells were separated into 24 clusters by FindClusters, using the top 20 principal components and resolution parameter at 1.0. Cell clusters were visualized using t-Distributed Stochastic Neighbor Embedding (t-SNE) or Uniform Manifold Approximation and Projection (UMAP) with Seurat functions RunTSNE and RunUMAP.


# 1. Normalize the data
combined_seurat <- NormalizeData(combined_seurat, normalization.method = "LogNormalize", scale.factor = 10000)

# 2. Identify highly variable features (top 2000 genes)
combined_seurat <- FindVariableFeatures(combined_seurat, selection.method = "vst", nfeatures = 2000)

# 3. Scale the data
# Scaling all genes by default
all_genes <- rownames(combined_seurat)
combined_seurat <- ScaleData(combined_seurat, features = all_genes)

# 4. Perform PCA
combined_seurat <- RunPCA(combined_seurat, features = VariableFeatures(object = combined_seurat))

# 5. Determine the PCs to use (you mentioned top 20 PCs)
# This is already selected in RunPCA for downstream clustering and visualization

# 6. Find neighbors and clusters
combined_seurat <- FindNeighbors(combined_seurat, dims = 1:20)
combined_seurat <- FindClusters(combined_seurat, resolution = 1.0)  # results in ~24 clusters (depending on data)

# 7. Run UMAP
combined_seurat <- RunUMAP(combined_seurat, dims = 1:20)

# 8. Run t-SNE
combined_seurat <- RunTSNE(combined_seurat, dims = 1:20)

# 9. Visualize clusters
DimPlot(combined_seurat, reduction = "umap", label = TRUE) + ggtitle("UMAP of retina cells")
DimPlot(combined_seurat, reduction = "tsne", label = TRUE) + ggtitle("t-SNE of retina cells")

## Save
# Save the combined Seurat object
saveRDS(combined_seurat, file = "combined_seurat_filtered.rds")

# Later, to load it back
combined_seurat <- readRDS("combined_seurat_filtered.rds")

### check lox and col1a1/2a

## Merge all DM and nDM
combined_seurat$condition <- ifelse(grepl("^DM", combined_seurat$Group), "DM", "nDM")
table(combined_seurat$condition)
# DM   nDM 
# 27287 16656 

###---------Healthy Retina Dataset PreProcess----------
setwd("/hpc/group/gerechtlab/Yaqing/Emily_DR_data/Healthy_retina")
library(Seurat)
library(SeuratDisk)  # for HDF5 conversions
# Install from CRAN
# Install devtools if you haven't already
library(devtools)

# Install schard from GitHub
devtools::install_github("cellgeni/schard")
library(schard)

# load h5ad as Seurat
sce <- schard::h5ad2seurat("adata_final_clean_fovea.h5ad")
sce_2 <- schard::h5ad2seurat("adata_final_clean_periphery.h5ad")

# merge

combined <- merge(
  x = sce, 
  y = sce_2, 
  add.cell.ids = c("F", "P"),  # optional: prefix cell IDs to track origin
  project = "Healthy_retina"
)

table(combined$cell_type)
# AC_B_01  AC_B_03  AC_B_07  AC_B_08  AC_B_09  AC_B_10  AC_B_11  AC_B_12  AC_B_14  AC_B_15  AC_B_16  AC_B_17  AC_B_18 
# 59       13       12       79       45       33       55       53       14       48       50       17      131 
# AC_Y_01  AC_Y_02  AC_Y_03      Ast    BCell  CdBC_01  CdBC_02  CdBC_03  CdBC_04  CdBC_05  ChBC_01  ChBC_02  ChBC_03 
# 130       44      279      321       37      509      888     2317      642      120      103      490       89 
# ChBC_04       CM   END_01   END_02   END_03    FB_01    FB_02    FB_03    GC_01    GC_02    GC_03    GC_04    GC_05 
# 898      157      306      134      136      130      831      646     4361     1268       97      244      151 
# HC_01    HC_02 L/M cone     MAST    MC_01    MC_02    MC_03    MO_01    MO_02    MO_03       NK      PER      RBC 
# 405     1476     2488       30    10422     1491      180      252       97       88      174      160     5207 
# rod      RPE   S cone    TCell       uG 
# 14923      270       89      459      343 

healthy_pericyte <- subset(combined, subset = cell_type == "PER")
saveRDS(combined, file = "healthy_retina.rds")
saveRDS(healthy_pericyte, file = "healthy_pericyte.rds")

###--------------DM and Healthy Integration----------------
# load two big objects
combined_seurat_filtered <- readRDS("/hpc/group/gerechtlab/Yaqing/Emily_DR_data/combined_seurat_filtered.rds")

healthy_retina <- readRDS("/hpc/group/gerechtlab/Yaqing/Emily_DR_data/Healthy_retina/healthy_retina.rds")

# new metadata
# Create a new metadata column called "Condition"
combined_seurat_filtered$Condition <- ifelse(grepl("^DM", combined_seurat_filtered$Group), "DM", "Healthy")
healthy_retina$Condition <- "Healthy"

# dataset_2
combined_seurat_filtered$dataset_2 <- 'DR_dataset'
healthy_retina$dataset_2 <- "Healthy_only"

# 
dataset_list <- list(combined_seurat_filtered, healthy_retina)
for (i in 1:length(dataset_list)) {
  dataset_list[[i]] <- NormalizeData(dataset_list[[i]])
  dataset_list[[i]] <- FindVariableFeatures(dataset_list[[i]], selection.method = "vst", nfeatures = 2000)
}

features <- SelectIntegrationFeatures(object.list = dataset_list, nfeatures = 1000)

dataset_list <- lapply(dataset_list, function(x) {
  x <- ScaleData(x, features = features)
  x <- RunPCA(x, features = features)
})
anchors <- FindIntegrationAnchors(
  object.list = dataset_list,
  anchor.features = features,
  reduction = "cca",
  k.filter = 200  # only consider nearest 200 cells for anchors
)

integrated <- IntegrateData(anchorset = anchors)

DefaultAssay(integrated) <- "integrated"

integrated <- ScaleData(integrated, features = VariableFeatures(integrated))

integrated <- RunPCA(integrated)
ElbowPlot(integrated)
integrated <- RunUMAP(integrated, dims = 1:10, n.neighbors = 30, min.dist = 0.3)
integrated <- FindNeighbors(integrated, dims = 1:10)
integrated <- FindClusters(integrated, resolution = 1)

DimPlot(integrated, group.by = "orig.ident", pt.size = 0.5) + ggtitle("Dataset mixing")# Main Fig5 A
DimPlot(integrated, group.by = "seurat_clusters", label = TRUE) # Supplementary Fig14A
DimPlot(integrated, group.by = "Condition", label = TRUE)
DimPlot(integrated, group.by = "cell_type", split.by = "dataset_2", label = TRUE)

Healthy_only <- subset(integrated, subset = dataset_2 == "Healthy_only")
DimPlot(Healthy_only, group.by = "cell_type",label = TRUE) # Supplementary Fig14D

Pericyte_markers <- c("PDGFRB", "RGS5", "GJA4")
FeaturePlot(integrated, Pericyte_markers, split.by = "dataset_2") # 25
Integrated_Pericyte <- subset(integrated, subset = seurat_clusters == "25")
table(Integrated_Pericyte$Condition)
# DM Healthy 
# 75     186 

DimPlot(integrated, group.by = "dataset_2", label = TRUE)

table(healthy_retina$cell_type)
# AC_B_01  AC_B_03  AC_B_07  AC_B_08  AC_B_09  AC_B_10  AC_B_11  AC_B_12  AC_B_14  AC_B_15  AC_B_16  AC_B_17  AC_B_18 
# 59       13       12       79       45       33       55       53       14       48       50       17      131 
# AC_Y_01  AC_Y_02  AC_Y_03      Ast    BCell  CdBC_01  CdBC_02  CdBC_03  CdBC_04  CdBC_05  ChBC_01  ChBC_02  ChBC_03 
# 130       44      279      321       37      509      888     2317      642      120      103      490       89 
# ChBC_04       CM   END_01   END_02   END_03    FB_01    FB_02    FB_03    GC_01    GC_02    GC_03    GC_04    GC_05 
# 898      157      306      134      136      130      831      646     4361     1268       97      244      151 
# HC_01    HC_02 L/M cone     MAST    MC_01    MC_02    MC_03    MO_01    MO_02    MO_03       NK      PER      RBC 
# 405     1476     2488       30    10422     1491      180      252       97       88      174      160     5207 
# rod      RPE   S cone    TCell       uG 
# 14923      270       89      459      343 


##Save all objects 
saveRDS(integrated, file = "integrated_all.rds")
saveRDS(Healthy_only, file = "Healthy_only.rds")
saveRDS(Integrated_Pericyte, file = "Integrated_Pericyte.rds")

## Marker expression in the whole project -> Supplementary Fig 14B & E
Pericyte_markers <- c("PDGFRB", "CSPG4", "RGS5", "GJA4")
SMC_markers <- c(
  "ACTA2",    # alpha-SMA
  "TAGLN",    # Transgelin
  "MYH11",    # Myosin heavy chain 11
  "CNN1"     # Calponin 1
)
tiff("Pericyte_markers.tiff", width = 3000, height = 1500, res = 300, compression = "lzw")

FeaturePlot(integrated_all, features = Pericyte_markers, ncol = 3) & 
  theme(
    text = element_text(size = 18),
    axis.text = element_text(size = 16),
    axis.title = element_text(size = 18),
    plot.title = element_text(size = 20, face = "bold"),
    legend.text = element_text(size = 16),
    legend.title = element_text(size = 18)
  )

dev.off()

tiff("SMC_markers.tiff", width = 2000, height = 850, res = 300, compression = "lzw")

FeaturePlot(integrated_all, features = SMC_markers, ncol = 2) & 
  theme(
    text = element_text(size = 18),
    axis.text = element_text(size = 16),
    axis.title = element_text(size = 18),
    plot.title = element_text(size = 20, face = "bold"),
    legend.text = element_text(size = 16),
    legend.title = element_text(size = 18)
  )

dev.off()


###-------Integrated Pericyte Analysis---------
library(devtools)
library(Seurat)
library(SeuratDisk) 
library(ggplot2)
library(Matrix)
library(ggrepel)
library(patchwork)
library(EnhancedVolcano)
library(dplyr)
library(tibble)
# load_object
Integrated_Pericyte <- readRDS("/hpc/group/gerechtlab/Yaqing/Emily_DR_data/Integrated_Pericyte.rds")
Integrated_Pericyte[['RNA']] <- JoinLayers(Integrated_Pericyte[['RNA']])
DefaultAssay(Integrated_Pericyte) <- "RNA"

# Cell numbers - Main Fig5C
tiff("pericyte_number.tiff", width = 2000, height = 2000, res = 300, compression = "lzw")

par(cex.main = 2.5,    # title font size
    cex.lab = 2.2,     # axis label font size
    cex.axis = 2.0,    # axis tick font size
    mar = c(6, 7, 5, 3))  # margins to prevent clipping

bp <- barplot(
  table(Integrated_Pericyte$Condition),
  col = c("steelblue", "firebrick"),
  ylab = "Number of Pericytes",
  main = "Pericyte Cell Counts by Condition",
  ylim = c(0, 250)
)
text(
  x = bp, 
  y = table(Integrated_Pericyte$Condition), 
  labels = table(Integrated_Pericyte$Condition), 
  pos = 3,
  cex = 2.0,     # bar label font size (increased from 1.2)
  col = "black",
  font = 6
)

dev.off()

# Pericyte marker expression - Main Fig5B
tiff("pericyte_violin.tiff", width = 2500, height = 1000, res = 300, compression = "lzw")

Pericyte_markers <- c("PDGFRB", "RGS5", "GJA4")

VlnPlot(
  Integrated_Pericyte,
  features = Pericyte_markers,
  group.by = "Condition",
  cols = c("Healthy" = "steelblue", "DM" = "firebrick"),
  combine = TRUE
) & theme(
  text = element_text(size = 18),          # base font size
  axis.text = element_text(size = 16),     # axis tick labels
  axis.title = element_text(size = 18),    # axis titles
  plot.title = element_text(size = 20, face = "bold"),  # per-panel titles
  legend.text = element_text(size = 16),   # legend text
  legend.title = element_text(size = 18)   # legend title
)

dev.off()

# Differential Analysis
# Differential comparison
Idents(Integrated_Pericyte) <- "Condition"
DM_vs_Healthy_new <- FindMarkers(
  Integrated_Pericyte,
  ident.1 = "DM",
  ident.2 = "Healthy",
  test.use = "wilcox",       # Wilcoxon rank-sum test (default)
  min.pct = 0.1,             # Gene expressed in ≥10% of cells in either group
  logfc.threshold = 0.25     # Filter out genes with very small fold changes
)

# Optional: add gene names as a column for easier handling
DM_vs_Healthy_new <- DM_vs_Healthy_new %>% rownames_to_column(var = "gene")

DM_vs_Healthy_new_sig <- DM_vs_Healthy_new %>% 
  filter(p_val_adj < 0.05) %>%  # filter significant genes
  arrange(p_val_adj)            # optional: sort by significance


# View top significant genes
head(DM_vs_Healthy_new_sig)
# (NOTCH3, HES1) HES4, JUN, JUNB, JUND

# Save results
write.csv(DM_vs_Healthy_new_sig, "DM_vs_Healthy_new_sig.csv", row.names = FALSE)
write.csv(DM_vs_Healthy_new, "DM_vs_Healthy_new.csv", row.names = FALSE)

# Enhanced Volcano Plot - Fig5D
# Save to PDF
DM_vs_Healthy_new$direction <- "NS"  # default non-significant

# Assign direction based on thresholds
DM_vs_Healthy_new$direction[DM_vs_Healthy_new$p_val < 0.05 & DM_vs_Healthy_new$avg_log2FC > 0.25] <- "Up in DM"
DM_vs_Healthy_new$direction[DM_vs_Healthy_new$p_val < 0.05 & DM_vs_Healthy_new$avg_log2FC < -0.25] <- "Up in Healthy"
myColors <- c("NS" = "grey70", "Up in DM" = "firebrick", "Up in Healthy" = "steelblue")


genes_of_interest <- c("NOTCH3", "HEY1", "HES4", "SPARCL1", "SPARC", "TMSB4X")

pdf("Volcano_DM_vs_Healthy_new_selected_genes.pdf", width = 10, height = 8)

EnhancedVolcano(
  DM_vs_Healthy_new,
  lab = DM_vs_Healthy_new$gene,
  x = 'avg_log2FC',
  y = 'p_val_adj',
  pCutoff = 0.05,
  FCcutoff = 0.5,
  pointSize = 3,
  labSize = 4,
  colAlpha = 0.8,
  drawConnectors = TRUE,
  widthConnectors = 0.5,
  arrowheads = FALSE,
  subtitle = "DM vs Healthy Pericytes",
  axisLabSize = 14,
  legendPosition = "right",
  legendLabSize = 12,
  legendIconSize = 4,
  colCustom = myColors[DM_vs_Healthy_new$direction],
  selectLab = genes_of_interest
)

dev.off()

# Notch and DM gene plot - Fig5F
DM_genes <- c("VEGFA", "TNF", "IL6", "CCL2", "THBS1")
Notch_genes <- c("NOTCH3", "HES4", "HEY1", "JAG1", "DLL4")

# Create the DotPlot
p <- DotPlot(
  Integrated_Pericyte, 
  features = c(DM_genes, Notch_genes), 
  group.by = "Condition"
) + 
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 16, face = "bold"),  # x tick labels
    axis.text.y = element_text(size = 16, face = "bold"),                         # y tick labels
    axis.title.x = element_text(size = 16, face = "bold"),         # x-axis title
    axis.title.y = element_text(size = 16, face = "bold")          # y-axis title
  )
# Save to PNG
ggsave(
  filename = "Pericyte_DotPlot.png",
  plot = p,
  width = 8, height = 4, dpi = 300
)




