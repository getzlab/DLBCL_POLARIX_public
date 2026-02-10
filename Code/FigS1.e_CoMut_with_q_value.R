## Oncoplot for Polarix dataset using maf as input and restricted to Mutsig2CV sig genes

library(maftools)
library(data.table)

#Define non-synonymous mutations
vc_nonsyn = c("Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site", "Translation_Start_Site","Nonsense_Mutation", "Nonstop_Mutation", "In_Frame_Del","In_Frame_Ins", "Missense_Mutation")

#Add silent to the list 
vc_nonsyn = c(vc_nonsyn, "Silent")

#Read maf
maf_data <- read.maf(maf = "/Users/eleonoracalabretta/Partners HealthCare Dropbox/Eleonora Calabretta/Polarix/Organize_data_August_2025/MutSig/All/DLBCL_polarix_all_407.maf_pon_filter_passed_mutations.maf", vc_nonSyn = vc_nonsyn)

#Final gene list from Mutsig2CV
gene_list <- c(
  "IGLL5", "PIM1", "TP53", "BCL2", "BTG1", "CREBBP", "MYD88", "TNFRSF14",
  "CD79B", "B2M", "BCL7A", "CD70", "IRF8", "BCL10", "FAS", "TOX",
  "BTG2", "TMSB4X", "TNFAIP3", "CD58", "HIST1H1E", "EZH2", "STAT3", "DUSP2",
  "SOCS1", "KMT2D", "HIST1H1C", "UBE2A", "TMEM30A", "ZFP36L1", "ZC3H12A",
  "TBL1XR1", "HIST1H1B", "PRDM1", "SGK1", "GNA13", "CD83", "ETV6",
  "OSBPL10", "P2RY8", "GNAI2", "POU2F2", "C10orf12", "LTB", "STAT6", "HLA-A",
  "HIST1H1D", "CARD11", "PIM2", "ZNF428", "MYC", "HRCT1", "PRKCB",
  "TLR2", "KLHL6", "ARHGAP25", "CCND3", "NME8", "HIST1H2BC", "ZNF608", "VMP1",
  "HIST1H2AC", "FOXO1", "RRAGC", "GRHPR", "HIST1H2AM", "IRF1", "DTX1", "RBM12B",
  "POU2AF1", "JUNB", "HLA-B", "NOTCH2", "LYN", "HIST1H4E", "HIST4H4", "HOXB3",
  "SPRR4", "PTPN6", "VARS", "MEF2B", "TPRX1", "SDC3", "ZNF107",
  "TK2", "ETS1", "FNBP1", "DOCK2", "HDAC7", "SEL1L3", "HNRNPUL2", "TCL1A",
  "AADACL3", "IRF4", "NRAS", "TAS2R46", "DENND4C", "RHOA", "DAZAP1", "MAP3K4",
  "CD79A", "DSG3", "MAP2K1", "CCT8", "TAP1"
)

#Define color set 
vc_cols <- c(
  'Frame_Shift_Del' = '#FF6F61',      # Bright Coral
  'Missense_Mutation' = '#4682B4',    # Steel Blue
  'Nonsense_Mutation' = '#FFA500',    # Orange
  'Multi_Hit' = '#00BFFF',            # Deep Sky Blue
  'Frame_Shift_Ins' = '#F4A300',      # Vivid Yellow
  'In_Frame_Ins' = '#228B22',         # Forest Green
  'Splice_Site' = '#8A2BE2',          # Purple
  'In_Frame_Del' = '#FFD700',         # Gold
  'Silent' = "lightgrey"
)

## filter to only genes >3% ###
# Get gene summary
gene_summary <- getGeneSummary(maf_data)

# Total number of samples
total_samples <- length(getSampleSummary(maf_data)$Tumor_Sample_Barcode)

# Compute percentage
gene_summary$SamplesPercent <- (gene_summary$MutatedSamples / total_samples) * 100

# Apply cutoff
cutoff <- 3
gene_summary_filtered <- gene_summary[gene_summary$SamplesPercent >= cutoff, ]

# Intersect with your predefined list
gene_list_final <- intersect(gene_list, gene_summary_filtered$Hugo_Symbol)

# Debug output
cat("Total samples:", total_samples, "\n")
cat("Genes in original list:", length(gene_list), "\n")
cat("Genes above 3%:", length(gene_summary_filtered$Hugo_Symbol), "\n")
cat("Genes after intersection:", length(gene_list_final), "\n")

# Check
if (length(gene_list_final) == 0) {
  stop("No genes from your predefined list are above 3%.")
}



### Plot oncoplot with MutSig2CV sig genes >3% frequency

#Load MutSig results
mutsig_file <- "/Users/eleonoracalabretta/Partners HealthCare Dropbox/Eleonora Calabretta/Polarix/Organize_data_August_2025/MutSig/all/Polarix_all_407.sig_genes.txt"
mutsig_dt <- fread(mutsig_file)

# Compute -log10(q)
mutsig_dt[, logq := -log10(q)]

# Subset to your gene list
mutsig_subset <- mutsig_dt[gene %in% gene_list_final]

# Prepare left bar data
left_bar <- mutsig_subset[, .(gene, logq)]
setnames(left_bar, "logq", "q")  # maftools expects column named "q"

# Sort genes by significance (-log10(q))
gene_order <- left_bar[order(-q), gene]

# 3. Plot oncoplot with left bar
pdf("~/Desktop/oncoplot_geneSubset_qvalue_left.pdf", width = 13, height = 10)

oncoplot(
  maf = maf_data,
  genes = gene_order,                 
  fontSize = 0.4,
  colors = vc_cols,
  showTumorSampleBarcodes = FALSE,
  keepGeneOrder = TRUE,
  drawRowBar = TRUE,
  drawColBar = TRUE,
  leftBarData = left_bar,              
  leftBarLims = c(0, ceiling(max(left_bar$q))),
  legendFontSize = 0.7,
  titleFontSize = 0.5,
  annotationFontSize = 0.7,
  removeNonMutated = TRUE,
  sepwd_samples = 0.7,
  sepwd_genes = 1.6,
  legend_height = 4,
  annoBorderCol = "white",
  bgCol = "white"
)

dev.off()

