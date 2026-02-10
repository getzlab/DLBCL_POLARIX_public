library(ggplot2)
library(ggrepel)
library(svglite)
library(data.table)
library(dplyr)
library(ggpubr)

plot_scatter_fisher <- function(data, name1, name2, outdir,
                                showall = TRUE, showsigcolor = TRUE,
                                showsigonly = FALSE, showcleansig = FALSE) {
  
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)
  
  df <- fread(data, data.table = FALSE)
  df$classifier_name <- as.character(df$classifier_name)
  
  # ---- Dynamically find the count columns for each cohort ----
  mt_col_1 <- grep(paste0("^num_mt_", name1, "$"), colnames(df), value = TRUE)
  wt_col_1 <- grep(paste0("^num_wt_", name1, "$"), colnames(df), value = TRUE)
  mt_col_2 <- grep(paste0("^num_mt_", name2, "$"), colnames(df), value = TRUE)
  wt_col_2 <- grep(paste0("^num_wt_", name2, "$"), colnames(df), value = TRUE)
  
  if (length(mt_col_1) == 0 | length(wt_col_1) == 0 | length(mt_col_2) == 0 | length(wt_col_2) == 0) {
    stop("Cannot find num_mt/num_wt columns for the given cohort names!")
  }
  
  # ---- Compute totals, frequencies, and binomial-style error bars ----
  df$numall_1 <- df[[mt_col_1]] + df[[wt_col_1]]
  df$numall_2 <- df[[mt_col_2]] + df[[wt_col_2]]
  
  df$freq_1 <- df[[mt_col_1]] / df$numall_1
  df$freq_2 <- df[[mt_col_2]] / df$numall_2
  
  df$cilo_1 <- pmax(df$freq_1 - sqrt(df$freq_1 * (1 - df$freq_1) / df$numall_1), 0)
  df$cihi_1 <- pmin(df$freq_1 + sqrt(df$freq_1 * (1 - df$freq_1) / df$numall_1), 1)
  df$cilo_2 <- pmax(df$freq_2 - sqrt(df$freq_2 * (1 - df$freq_2) / df$numall_2), 0)
  df$cihi_2 <- pmin(df$freq_2 + sqrt(df$freq_2 * (1 - df$freq_2) / df$numall_2), 1)
  
  # Significance flag
  df$sig <- ifelse(df$q < 0.1, "sig", "not")
  
  # ---- Label logic ----
  showlist <- c("MYD88","MYD88.L265P","MYD88.other",
                "CD70","B2M","BCL6","BCL10","DTX1","TNFAIP3",
                "TP53","X17P.DEL","X17P11.2.DEL",
                "BCL2","KMT2D",
                "CD79B","X18Q.AMP",
                "SV.BCL2","SV.BCL6","SV.MYC")
  
  sigevent <- (df %>% arrange(q))[1:20, "classifier_name"]
  df$top <- ifelse(df$classifier_name %in% sigevent, df$classifier_name, "nottop")
  df$show <- ifelse(df$classifier_name %in% showlist, df$classifier_name, "notshow")
  
  df$type <- ifelse(grepl("SV", df$classifier_name), "SV",
                    ifelse(grepl("AMP", df$classifier_name), "CNgain",
                           ifelse(grepl("DEL", df$classifier_name), "CNloss", "Mutations")))
  
  # ---- Plot 1: All events ----
  if (showall) {
    p1 <- ggplot(df, aes(x = freq_2, y = freq_1)) +
      geom_point(color = "blue") +
      geom_pointrange(aes(xmin = cilo_2, xmax = cihi_2), color = "grey") +
      geom_pointrange(aes(ymin = cilo_1, ymax = cihi_1), color = "grey") +
      ggpubr::stat_cor(aes(label = ..r.label..), method = 'pearson') +
      geom_smooth(color = "#233239", method = "lm") +
      geom_text_repel(aes(label = classifier_name, color = sig),
                      size = 3, max.time = 0.5, max.iter = 1e5,
                      max.overlaps = Inf, segment.color = NA, point.padding = NA) +
      geom_abline(slope = 1, intercept = 0) +
      xlab(paste0(name2, " (n=", unique(df$numall_2), ")")) +
      ylab(paste0(name1, " (n=", unique(df$numall_1), ")")) +
      scale_colour_manual(values = c("black", "red")) +
      scale_shape_manual(values = c(19, 4)) +
      theme_bw() +
      theme(legend.position = "none")
    
    ggsave(p1, file = paste0(outdir, "/freq_scatter_all_", name1, "_", name2, ".pdf"),
           width = 9, height = 9)
  }
  
  # ---- Plot 2: Top20 + selected events colored ----
  if (showsigcolor) {
    p2 <- ggplot(df, aes(x = freq_2, y = freq_1)) +
      ggpubr::stat_cor(aes(label = ..r.label..), method = 'pearson') +
      geom_smooth(color = "#233239", method = "lm") +
      geom_pointrange(aes(xmin = cilo_2, xmax = cihi_2), color = "grey", size = 0.2) +
      geom_pointrange(aes(ymin = cilo_1, ymax = cihi_1), color = "grey", size = 0.2) +
      geom_text_repel(aes(label = ifelse(show != "notshow" | top != "nottop", classifier_name, ""),
                          color = sig), size = 3,
                      max.time = 0.5, max.iter = 1e5, max.overlaps = 20,
                      segment.color = NA, point.padding = NA) +
      geom_abline(slope = 1, intercept = 0) +
      xlim(0, max(c(df$cihi_1, df$cihi_2))) +
      ylim(0, max(c(df$cihi_1, df$cihi_2))) +
      xlab(paste0(name2, " (n=", unique(df$numall_2), ")")) +
      ylab(paste0(name1, " (n=", unique(df$numall_1), ")")) +
      scale_colour_manual(values = c("black", "red")) +
      scale_shape_manual(values = c(19, 4)) +
      theme_bw() +
      theme(legend.position = "none")
    
    ggsave(p2, file = paste0(outdir, "/freq_scatter_ColorBySig_", name1, "_", name2, ".png"),
           width = 6, height = 6)
  }
  
  # ---- Plot 3: Sig only ----
  if (showsigonly) {
    p3 <- ggplot(df, aes(x = freq_2, y = freq_1)) +
      ggpubr::stat_cor(aes(label = ..r.label..), method = 'pearson') +
      geom_smooth(color = "#233239", method = "lm") +
      geom_pointrange(aes(xmin = cilo_2, xmax = cihi_2), color = "grey", size = 0.2) +
      geom_pointrange(aes(ymin = cilo_1, ymax = cihi_1), color = "grey", size = 0.2) +
      geom_label_repel(aes(label = ifelse(sig == "sig", classifier_name, ""),
                           color = sig), size = 4,
                       max.time = 0.5, max.iter = 1e5, max.overlaps = Inf,
                       segment.color = NA, point.padding = NA, min.segment.length = 1) +
      geom_abline(slope = 1, intercept = 0) +
      xlim(0, max(c(df$cihi_1, df$cihi_2))) +
      ylim(0, max(c(df$cihi_1, df$cihi_2))) +
      xlab(paste0(name2, " (n=", unique(df$numall_2), ")")) +
      ylab(paste0(name1, " (n=", unique(df$numall_1), ")")) +
      scale_colour_manual(values = c("black", "red")) +
      theme_bw() +
      theme(legend.position = "none")
    
    ggsave(p3, file = paste0(outdir, "/freq_scatter_SigOnly_", name1, "_", name2, ".png"),
           width = 5, height = 5)
  }
  
  # ---- Plot 4: Clean sig only ----
  if (showcleansig) {
    p4 <- ggplot(df, aes(x = freq_2, y = freq_1)) +
      geom_pointrange(aes(xmin = cilo_2, xmax = cihi_2), color = "grey") +
      geom_pointrange(aes(ymin = cilo_1, ymax = cihi_1), color = "grey") +
      ggpubr::stat_cor(aes(label = ..r.label..), method = 'pearson') +
      geom_smooth(color = "#233239", method = "lm") +
      geom_text_repel(aes(label = ifelse(sig == "sig", classifier_name, ""),
                          color = sig), size = 3,
                      max.time = 0.5, max.iter = 1e5, max.overlaps = Inf,
                      segment.color = NA, point.padding = NA) +
      geom_abline(slope = 1, intercept = 0) +
      xlim(0, max(c(df$cihi_1, df$cihi_2))) +
      ylim(0, max(c(df$cihi_1, df$cihi_2))) +
      xlab(paste0(name2, " (n=", unique(df$numall_2), ")")) +
      ylab(paste0(name1, " (n=", unique(df$numall_1), ")")) +
      scale_colour_manual(values = c("black", "red")) +
      scale_shape_manual(values = c(19, 4)) +
      theme_bw() +
      theme(legend.position = "none")
    
    ggsave(p4, file = paste0(outdir, "/freq_scatter_all_showcleansig_", name1, "_", name2, ".png"),
           width = 5, height = 5)
  }
  
}
