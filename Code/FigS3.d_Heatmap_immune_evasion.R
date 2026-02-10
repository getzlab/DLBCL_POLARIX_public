# Load libraries
library(ComplexHeatmap)
library(circlize)
library(readxl)
library(tibble)
library(dplyr)
library(rlang)
library(grid)

# Load data - input is a GSM with values coded 0-7
data <- read.table("/Users/eleonoracalabretta/Partners HealthCare Dropbox/Eleonora Calabretta/Polarix/Organize_data_August_2025/DLBclass_407_GSM/dlbcl_polarix.immune.evasion.GSM.tsv", 
                   header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)

# Load annotation file
annotation <- read_excel("/Users/eleonoracalabretta/Partners HealthCare Dropbox/Eleonora Calabretta/Polarix/Organize_data_August_2025/DLBclass_407_GSM/GSM_transposed_with_clinical_data_102225.xlsx")
annotation <- column_to_rownames(annotation, var = "Sample_ID")

# Set cluster factor levels for ordering
annotation$PredictedCluster <- factor(annotation$PredictedCluster, levels = c("C1", "C2", "C3", "C4", "C5"))

# Reorder sample columns by cluster
annotation_ordered <- annotation[order(annotation$PredictedCluster), ]
data_matrix <- data[, rownames(annotation_ordered)]

# select DLBclass features
selected_features <- c("CD70", "X19P13.3.DEL", "B2M", "X15Q15.3.DEL", "HLA.A", "HLA.B", "HLA.C",
                       "X6P21.33.DEL", "CD58", "X1P13.1.DEL", "FAS", "X10Q23.31.DEL", "FADD", "CD274",
                       "X9P24.1.AMP", "EZH2")

# Subset matrix to selected rows
data_matrix_ordered <- data_matrix[selected_features, , drop = FALSE]
data_matrix_ordered <- as.matrix(data_matrix_ordered)

# Convert to numeric if necessary
data_matrix_ordered <- apply(data_matrix_ordered, 2, as.numeric)
rownames(data_matrix_ordered) <- selected_features

### Plot waterfall heatmap ###

# define row groups
row_groups <- c(rep("CD70", 2), rep("B2M", 2), rep("HLA", 4), rep("CD58", 2), 
                rep("FAS", 2),rep("FADD", 1), rep("PD-L1", 2), rep("EZH2", 1))
row_groups <- rep(row_groups, length.out = length(selected_features))
row_groups <- factor(row_groups, levels = unique(row_groups))
group_first_features <- tapply(selected_features, row_groups, function(x) x[1])

# add per-feature columns for sorting 
for (feat in selected_features) {
  annotation[[paste0("mut_", feat)]] <- as.numeric(data_matrix[feat, rownames(annotation)])
}

# order samples within clusters
mut_cols <- paste0("mut_", selected_features)

# descending sort so altered (non-zero) come first
desc_exprs <- lapply(mut_cols, function(col) expr(desc(!!sym(col))))

sort_order <- annotation %>%
  arrange(PredictedCluster, !!!desc_exprs) %>%
  rownames()

# apply sort order
annotation_ordered <- annotation[sort_order, ]
data_matrix_ordered <- data_matrix[, sort_order]
data_matrix_ordered <- apply(data_matrix_ordered, 2, as.numeric)
rownames(data_matrix_ordered) <- selected_features

# color map
heatmap_colors <- structure(
  c("white", "grey", "black", "#228B22", "lightblue", "darkblue", "pink", "red"),
  names = as.character(0:7)
)

# annotation colors
ann_colors <- list(
  PredictedCluster = c(
    "C1" = "#6F2DA8", "C2" = "#0096C7", "C3" = "#FFBF0D",
    "C4" = "#228B22", "C5" = "#FF0000"
  )
)

ha <- HeatmapAnnotation(
  df = annotation_ordered[, "PredictedCluster", drop = FALSE],
  col = ann_colors,
  annotation_name_gp = gpar(fontsize = 10),
  gp = gpar(fontsize = 10)
)

# draw heatmap
pdf("~/Desktop/complex_heatmap_clusterwise_sorted_waterfall.pdf", width = 10, height = 10)

draw(
  Heatmap(
    data_matrix_ordered,
    name = "Alteration",
    col = heatmap_colors,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_column_names = FALSE,
    show_row_names = TRUE,
    row_names_gp = gpar(fontsize = 8),
    column_names_gp = gpar(fontsize = 6),
    top_annotation = ha,
    border = TRUE,
    heatmap_height = unit(8, "cm"),
    heatmap_width = unit(15, "cm")
  )
)

dev.off()
