# Run cal_fisher and plot freq comparisons ----
library(dplyr)
source("/Users/eleonoracalabretta/Partners HealthCare Dropbox/Eleonora Calabretta/Polarix/R scripts/scatterplot/cal_fisher.R")
source("/Users/eleonoracalabretta/Partners HealthCare Dropbox/Eleonora Calabretta/Polarix/R scripts/scatterplot/plot_scatter_fisher_v2.R")
# Specify your cohort name, as used in GSM table title ----
i="Systemic.relapses"
j="CNS.relapses"
# Specify your output dir ----
dire = "/Users/eleonoracalabretta/Partners HealthCare Dropbox/Eleonora Calabretta/IBM- Relapsed DLBCL Project (1)/Eleonora/Freeze January 2025/DLBclass_v4_no_FFPE_threshold_multi_tonly/First relapses/Scatter plots/CNS_systemic_fisher"
cal_fisher(
  gsm1=paste0("/Users/eleonoracalabretta/Partners HealthCare Dropbox/Eleonora Calabretta/IBM- Relapsed DLBCL Project (1)/Eleonora/Freeze January 2025/DLBclass_v4_no_FFPE_threshold_multi_tonly/First relapses/",i,".GSM.tsv"),
  gsm2=paste0("/Users/eleonoracalabretta/Partners HealthCare Dropbox/Eleonora Calabretta/IBM- Relapsed DLBCL Project (1)/Eleonora/Freeze January 2025/DLBclass_v4_no_FFPE_threshold_multi_tonly/First relapses/",j,".GSM.tsv"),
  name1=i,
  name2=j,
  outdir=paste0(dire,"/data/"))

plot_scatter_fisher(
  data=paste0(dire,"/data/fisher-res_",i,"_",j,".txt"),
  name1=i,
  name2=j,
  outdir=paste0(dire,"/fisher_plot/"),
  showall = T,
  showsigcolor = T,
  showsigonly = T,
  showcleansig = T)

