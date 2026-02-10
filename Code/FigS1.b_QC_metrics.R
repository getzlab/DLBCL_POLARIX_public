install.packages("forcats") 

# Load required libraries
library(ggplot2)
library(readr)  
library(dplyr)  
library(forcats) 
library(readxl)

# Read the excel file
df <- read_excel("/Users/eleonoracalabretta/Partners HealthCare Dropbox/Eleonora Calabretta/Polarix/Organize_data_August_2025/QC_407/Coverage_insert_size_407.xlsx")

# Define which columns to use
x_col <- "sample_id"  
y_col <- "mean_target_coverage"      

# Calculate median coverage
median_coverage <- median(df[[y_col]], na.rm = TRUE)

# Horizontal clean bar plot
ggplot(df, aes(x = .data[[y_col]])) +
  geom_histogram(
    binwidth = 15, 
    fill = "steelblue", 
    color = "black", 
    alpha = 0.5
  ) +
  labs(
    x = "Mean Target Coverage", 
    y = "Samples (n)"
  ) +
  theme_classic(base_size = 16) +   # minimal theme
  theme(
    axis.title   = element_text(face = "plain"),
    axis.text    = element_text(color = "black", size = 12),
    axis.line    = element_line(linewidth = 0.5),      
    axis.ticks   = element_line(linewidth = 0.5),  
    plot.title   = element_blank(),                   
    panel.grid   = element_blank()                     
  )
