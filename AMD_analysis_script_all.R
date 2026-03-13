# AMD_vs_Normal_All
library(Seurat)
library(data.table)   # fread handles .gz
library(dplyr)
library(stringr)
library(devtools)
library(SeuratDisk) 
library(ggplot2)
library(Matrix)
library(ggrepel)
library(patchwork)
library(tibble)


###---------Raw Data PreProcess--------------

data_dir <- "/hpc/group/gerechtlab/Yaqing/AMD_2/GSE135922_RAW"
output_dir <- file.path(data_dir, "seurat_output")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

file_pattern <- "GSM.*_donor_[1-3]_expression\\.tsv\\.gz$"
files <- list.files(data_dir, pattern = file_pattern, full.names = TRUE)
if(length(files) == 0) stop("No files found. Check data_dir and file_pattern.")
files

read_expression_matrix <- function(file) {
  # Read file without using first row as column names
  dt <- fread(file)
  
  # Expression columns start from column 5 onward
  expr_dt <- dt[, 5:ncol(dt), with = FALSE]
  
  # Convert to matrix
  expr_mat <- as.matrix(expr_dt)
  
  # Set rownames as cell barcodes
  rownames(expr_mat) <- dt$barcode
  
  # Transpose to be gene x cells
  expr_mat <- t(expr_mat) 
  
  # The rest are expression values or metadata rows
  # Find where actual gene expression starts (usually after "library")
  metadata <- dt[, .(barcode, final_cluster_labels, library)]
  rownames(metadata) <- metadata$barcode
  
  # Extract the part between the first underscore and the next "_<number>_expression"
  proj_name <- basename(file)
  
  # create Seurat object
  seu <- CreateSeuratObject(counts = expr_mat, meta.data = metadata, project = proj_name)
  return(seu)
}

# Read donors
seu <- read_expression_matrix(files[1])
seu2 <- read_expression_matrix(files[2])
seu3 <- read_expression_matrix(files[3])
seu4 <- read_expression_matrix(files[4])
seu5 <- read_expression_matrix(files[5])
seu6 <- read_expression_matrix(files[6])

table(seu$library)
table(seu2$library)
table(seu3$library)
table(seu4$library)
table(seu5$library)
table(seu6$library)


# Add metadata manually
seu$Location <- "Macula"
seu2$Location <- "Macula"
seu3$Location <- "Macula"
seu4$Location <- "Peripheral"
seu5$Location <- "Peripheral"
seu6$Location <- "Peripheral"

seu$Condition <- "Healthy"
seu2$Condition <- "Healthy"
seu3$Condition <- "AMD"
seu4$Condition <- "Healthy"
seu5$Condition <- "Healthy"
seu6$Condition <- "AMD"

# Merge all donors if needed
combined <- merge(seu, y = list(seu2, seu3, seu4, seu5, seu6))

# Join layer
combined[['RNA']] <- JoinLayers(combined[['RNA']])

# QC
# Calculate percentage of mitochondrial reads
combined[["percent.mt"]] <- PercentageFeatureSet(combined, pattern = "^MT-")  # for human use "^MT-"
# Violin plots
VlnPlot(combined, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

# Scatter plot: total counts vs detected features
FeatureScatter(combined, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") +
  geom_point(alpha = 0.5)

# Scatter plot: percent.mt vs detected features
FeatureScatter(combined, feature1 = "nFeature_RNA", feature2 = "percent.mt") +
  geom_point(alpha = 0.5)

# Filter
combined <- subset(combined,
                   subset = nFeature_RNA >= 300 &  # remove cells with < 300 genes
                     nFeature_RNA <= 6000) # remove potential doublets

# Log-normalization
combined <- NormalizeData(combined, 
                          normalization.method = "LogNormalize", 
                          scale.factor = 10000)

# Save
saveRDS(combined, file = "AMD_healthy_all.rds")

###------------- Isolate PERCYTE---------
# in the original paper, cluster 5 is Pericyte and SMC
table(combined$final_cluster_labels) # 5 
# 1    2    3    4    5    6    7    8    9   10   11 
# 33  491  881  174  180 1341  289  100  612  172   62 

Retina_mural <- subset(combined, subset = final_cluster_labels == "5")
# save
saveRDS(Retina_mural, file = "Retina_mural.rds")

# check
table(Retina_mural$Condition)
# AMD Healthy 
# 71     109 

###---------Specific Analysis--------------
# Only modify Healthy cells
Retina_mural$Condition <- ifelse(Retina_mural$Condition == "Healthy" & Retina_mural$library %in% c("macula_donor_1", "peripheral_donor_1"),
                                 "Normal",
                                 ifelse(Retina_mural$Condition == "Healthy" & Retina_mural$library %in% c("macula_donor_2", "peripheral_donor_2"),
                                        "Early AMD",
                                        Retina_mural$Condition))  # leave others unchanged

# Check result
table(Retina_mural$Condition)
# AMD Early AMD    Normal 
# 71        53        56 

# Exclude the early AMD
AMD_healthy_only_mural <- subset(Retina_mural, subset = Condition %in% c("AMD", "Normal"))
table(AMD_healthy_only_mural$Condition)

# Plot PC markers
Pericyte_markers <- c("PDGFRB", "RGS5", "GJA4")
AMD_healthy_only_mural$Condition <- factor(
  AMD_healthy_only_mural$Condition,
  levels = c("Normal", "AMD")
)

tiff("AMD.tiff", width = 1500, height = 800, res = 300, compression = "lzw")
VlnPlot(
  AMD_healthy_only_mural,
  features = Pericyte_markers,
  group.by = "Condition",
  cols = c("steelblue", "firebrick"),
  #pt.size = 0,       # remove points for cleaner look
  combine = TRUE     # combine all features into one plot
)

dev.off()

# Plot NOTCH genes 
Notch_genes <- c("NOTCH3", "NOTCH1", "HES1", "HES4", "HEY1", "HEY2", "JAG1", "DLL4")

# Create the DotPlot
p <- DotPlot(
  AMD_healthy_only_mural, 
  features = Notch_genes, 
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
  filename = "Two group.png",
  plot = p,
  width = 8, height = 4, dpi = 300
)

