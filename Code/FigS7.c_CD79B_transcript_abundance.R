library(tidyverse)

# Load Data - input is TPM data from bulk RNA-seq annotated for DLBclass - see data tables
data <- read.delim("~/Desktop/Staudt_RNAseq_combine.txt", check.names = FALSE)

# Transpose and format the data
long_data <- data %>%
  column_to_rownames("Row.names") %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column("Sample")

# Extract cluster info and gene expression
long_data <- long_data %>%
  mutate(
    PredictedCluster = as.factor(PredictedCluster),
    CD79B = as.numeric(CD79B) # Change to gene of interest
  )

# Define custom colors for clusters
cluster_colors <- c(
  "1" = "purple",  
  "2" = "#1E90FF",  
  "3" = "#FFD700",  
  "4" = "#228B22",  
  "5" = "red"   )


# Plot gene expression by cluster 
p <- ggplot(long_data, aes(x = PredictedCluster, y = CD79B)) +
  geom_boxplot(outlier.shape = NA, fill = "lightgrey") +
  geom_jitter(width = 0.15, size = 1, aes(color = PredictedCluster)) +
  scale_color_manual(values = cluster_colors) +
  labs(
    title = "CD79B Expression by Predicted Cluster",
    x = "Predicted Cluster",
    y = "Transcript Abundance"
  ) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),       # remove all grid lines
    axis.line = element_line(color = "black"),  # show axes
    legend.position = "none"
  )

# Save as PDF
ggsave("~/Desktop/CD79B_expression_by_cluster_Schmitz.pdf", plot = p, width = 6, height = 4, units = "in")
