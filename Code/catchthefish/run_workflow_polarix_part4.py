import wolf
import pandas as pd
import dalmatian as dm

from wolF import *

#def terra_na(x):
 #   y = ( pd.isna(x) ) | ( x=="")
 #   return y

WORKSPACE = "broad-getzlab-polarix/Shipp_DLBCL_Polarix_PrAn"
PJID = "terra-626d3ef9"
# find the corresponding pairs
WIC = wolf.fc.WorkspaceInputConnector(WORKSPACE, PJID)
wm = dm.WorkspaceManager(WORKSPACE, user_project=PJID)

SS = wm.get_sample_sets()
sample_ids = SS.loc[SS.index == "DLBCL_polarix_all_tumor_samples_mar29_freeze","samples"].item()

P = wm.get_samples()
P = P[P.index.isin(sample_ids[291:409])].reset_index()
#P = P.loc[ P["sample_id"]== 'SM-NQP3Y' ]
#P = P[ P["sample_id"].isin(['SM-NQP44','SM-NQP4M','SM-NQP4Q','SM-NQP4S' ])]
#P = P[ P["sample_id"].isin(['SM-NQP55','SM-NQP5O','SM-NQK9Y','SM-NQKAO','SM-NQKB3','SM-NQKB8' ])]
#P = P[ P["sample_id"].isin(['SM-NQP3Y','SM-NQKO4','SM-NQKOD','SM-NQKOK','SM-NQKOY','SM-NQQ9S','SM-NQQA1','SM-NQQBH'])]
#P = P[ P["sample_id"].isin(['SM-NQQBI','SM-NQQBK','SM-NQQBT','SM-NQLOD','SM-NQLOG','SM-NQLOZ','SM-NQLPF','SM-NQLPG'])]
#############
##############

with wolf.Workflow(
  workflow = catchthefish,
  namespace='workspace2',
  storage_disk_size = 30,
  conf = { "clust_frac": 0.7 }, # if you want to use more machines in the elastic cluster
  common_task_opts = { "retry" : 3} # will retry every task up to 5 times
) as w:
    for pair,p in P.iterrows():
        print(pair)
        w.run(id=p['sample_id'],
                run_name=p['sample_id']+'_mapq30',
                gs_clean_bam=p["bam_file"],
                gs_clean_bai=p["bai_file"],
                workspace = WORKSPACE)
