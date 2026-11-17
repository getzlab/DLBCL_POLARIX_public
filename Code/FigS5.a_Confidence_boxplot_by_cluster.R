library(readxl)
library(ggplot2)
library(dplyr)
library(scales)

# Load the Excel file
df <- read_excel("/Users/eleonoracalabretta/Partners HealthCare Dropbox/Eleonora Calabretta/Polarix/Organize_data_August_2025/Dataset/sample_info.xlsx", sheet = 1)
head(df)

# Custom colors for clusters
cluster_colors <- c(
  "C1" = "#833f99", 
  "C2" = "#01a5d1",  
  "C3" = "#f29024",  
  "C4" = "#4e883e",  
  "C5" = "#dd2a26"
)

## boxplot of confidence by cluster ##
p_box_jitter <- ggplot(df, aes(x = PredictedCluster, y = Confidence, fill = PredictedCluster)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.55, color = "black", width = 0.7) +
  geom_jitter(
    aes(color = PredictedCluster),
    width = 0.15, size = 2.3, alpha = 0.9, stroke = 0.3
  ) +
  
  # Horizontal dashed line at confidence = 0.7
  geom_hline(yintercept = 0.7, linetype = "dashed", color = "red", linewidth = 0.7) +
  
  # Median dot in white
  stat_summary(fun = median, geom = "point", shape = 23, size = 3, fill = "white") +
  
  # Apply custom colors
  scale_fill_manual(values = alpha(cluster_colors, 0.9)) +  
  scale_color_manual(values = cluster_colors) +              
  
  # Axes and labels
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Predicted Cluster", y = "Confidence") +
  
  # Clean theme
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 16)
  )

print(p_box_jitter)

