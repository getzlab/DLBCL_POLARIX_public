This repository contains de-identified and publicly shareable data, scripts, and figures used for the analysis of diffuse large B-cell lymphoma (DLBCL) samples from the POLARIX clinical trial.

## Data availability
Sequencing data is available on the dbGAP portal (accession number phs004516.v1.p1). 
Processed data files included in this repository:
- `Data/Polarix_all_407_Mutsig.sig_genes.tsv` --> List of significantly recurrent mutated genes.
- `Data/GISTIC_all_lesions.conf_99.tsv` --> GISTIC 2.0 output for copy number alterations.
- `Data/SVs_MYC_BCL2_BCL6_stick_plots.tsv`--> Structural variant annotations for MYC, BCL2, and BCL6.
- `Data/polarix_all_407_focal41.22Feb2026.GSM.tsv`--> Gene sample matrix for DLBclass

## Code used for figures
•	Figure 1A - 
Data is provided `Data/polarix_all_407_focal41.22Feb2026.GSM.tsv`. Metadata is provided in Supplemental Table 2 (Sample information).

•	Figure 1B - 
Code is `Code/Fig1.b_Alluvial_Cluster_COO.R`. Metadata information provided in Supplemental Table 2 (Sample information)

•	Figure 1C - 
Metadata information provided in Supplemental Table 2 (Sample information) and in Chapuy, B., Stewart, C., Dunford, A.J. et al. Molecular subtypes of diffuse large B cell lymphoma are associated with distinct pathogenic mechanisms and outcomes. Nat Med 24, 679–690 (2018). https://doi.org/10.1038/s41591-018-0016-8.

•	Figure 2A-B-C - 
Patient-related clinical trial data are accessible upon request to the POLARIX trial data access committee and cannot be redistributed.
