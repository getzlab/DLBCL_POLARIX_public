library(dplyr)
library(data.table)

calc_fisher <- function(gsm1, gsm2, name1, name2, outdir) {
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)
  
  # Load datasets
  df1 <- fread(gsm1, data.table = FALSE)
  df2 <- fread(gsm2, data.table = FALSE)
  
  # Melt to long format
  melt_fun <- function(df, name) {
    df_melt <- reshape2::melt(df %>% select(-matches("gene")),
                              id.vars = "classifier_name",
                              variable.name = "Sample",
                              value.name = "stat")
    df_melt$Sample <- gsub("_T.called|.called", "", df_melt$Sample)
    df_melt$cohort <- name
    df_melt
  }
  
  df1m <- melt_fun(df1, name1)
  df2m <- melt_fun(df2, name2)
  
  dfm <- rbind(df1m, df2m)
  
  # Calculate counts per driver
  counts <- dfm %>%
    group_by(classifier_name, cohort) %>%
    summarise(num_mt = sum(stat > 0),
              num_wt = sum(stat == 0),
              .groups = "drop")
  
  # Reshape counts for Fisher
  df_mt <- reshape2::dcast(counts, classifier_name ~ cohort, value.var = "num_mt")
  df_wt <- reshape2::dcast(counts, classifier_name ~ cohort, value.var = "num_wt")
  
  colnames(df_mt)[-1] <- paste0("num_mt_", colnames(df_mt)[-1])
  colnames(df_wt)[-1] <- paste0("num_wt_", colnames(df_wt)[-1])
  
  df_fish <- left_join(df_mt, df_wt, by = "classifier_name")
  
  # Calculate totals
  df_fish$numall_1 <- df_fish[[paste0("num_mt_", name1)]] + df_fish[[paste0("num_wt_", name1)]]
  df_fish$numall_2 <- df_fish[[paste0("num_mt_", name2)]] + df_fish[[paste0("num_wt_", name2)]]
  
  # Frequencies
  df_fish$freq_1 <- df_fish[[paste0("num_mt_", name1)]] / df_fish$numall_1
  df_fish$freq_2 <- df_fish[[paste0("num_mt_", name2)]] / df_fish$numall_2
  
  # Fisher's exact test per driver
  df_fish$pval <- apply(df_fish, 1, function(row) {
    mat <- matrix(c(as.numeric(row[[paste0("num_mt_", name1)]]),
                    as.numeric(row[[paste0("num_wt_", name1)]]),
                    as.numeric(row[[paste0("num_mt_", name2)]]),
                    as.numeric(row[[paste0("num_wt_", name2)]])),
                  nrow = 2, byrow = TRUE)
    fisher.test(mat)$p.value
  })
  
  # Adjust p-values
  df_fish$q <- p.adjust(df_fish$pval, method = "BH")
  
  # Save results
  fwrite(df_fish, file = paste0(outdir, "/fisher_results_", name1, "_", name2, ".txt"), sep = "\t")
  
  return(df_fish)
}
