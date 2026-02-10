library(readxl)
library(ggplot2)
library(ggalluvial)
library(dplyr)

#Load data - excel with DLBclass and COO assignments
Data <- read_xlsx("/Users/eleonoracalabretta/Partners HealthCare Dropbox/Eleonora Calabretta/Polarix/Organize_data_August_2025/Dataset/Sample_info.xlsx")

#Prepare data
plot_data <- Data %>%
  select(Sample_ID, PredictedCluster, COO) %>%
  filter(COO != "UNKNOWN") %>%                   # Remove UNKNOWN
  mutate(
    PredictedCluster = gsub("C", "", PredictedCluster), # remove "C" prefix to match colors
    PredictedCluster = factor(PredictedCluster, levels = c("1", "2", "3", "4", "5")),
    COO = factor(COO, levels = c("ABC", "GCB", "UNCLASSIFIED")) # ABC at the top
  )

#Summarize counts for alluvial
alluvial_data <- plot_data %>%
  group_by(PredictedCluster, COO) %>%
  summarise(Freq = n(), .groups = "drop")

#Define cluster colors
cluster_colors <- c(
  "1" = "#6F2DA8",
  "2" = "#0096C7",
  "3" = "#FFBF0D",
  "4" = "#03AC13",
  "5" = "red"
)

#Plot
ggplot(alluvial_data,
       aes(axis1 = PredictedCluster, axis2 = COO, y = Freq)) +
  geom_alluvium(aes(fill = PredictedCluster),
                width = 0.35,       
                alpha = 0.8,
                color = NA) +      
  geom_stratum(aes(fill = PredictedCluster),
               width = 0.35,
               color = "black") +        
  geom_stratum(aes(fill = COO),
               width = 0.35,
               color = "black") +         
  geom_text(stat = "stratum",
            aes(label = after_stat(stratum)),
            size = 4) +
  scale_x_discrete(limits = c("DLBCL Cluster", "COO"), expand = c(0.05, 0.05)) +
  scale_fill_manual(values = c(cluster_colors,
                               "GCB" = "goldenrod1",
                               "ABC" = "deepskyblue3",
                               "UNCLASSIFIED" = "grey70")) +
  ggtitle("Alluvial Plot: DLBCL Cluster → COO") +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title = element_blank(),
    axis.text.y = element_blank(),
    axis.text.x = element_text(size = 12, face = "bold"),
    panel.grid = element_blank()
  )
