import os
import scanpy as sc
import pandas as pd
import liana as li
import plotnine as p9

# Inputs
dea_inputdir = "data/res/"

os.listdir(dea_inputdir)


# Load
adata = sc.read_h5ad("/nfs/research/saezrodriguez/jlinares/metaLupus/data/pp/natimm_pp.h5ad")

# Merge DEA results
files = [
    entry.name for entry in os.scandir(dea_inputdir) 
    if entry.is_file() and "neighborhoods" not in entry.name
    if entry.is_file() and ".rds" not in entry.name
]

dea_df = {}
for file in files:
    print(file)
    dea_df[file] = pd.read_csv(f"{dea_inputdir}{file}", index_col=0)

dea_df = pd.concat(dea_df).reset_index()
dea_df = dea_df.set_index("name")
dea_df.rename(columns={"cell_type":"cg_cov"}, inplace=True)


# Subset single cell object
sle = adata[adata.obs["Condition"]=='SLE'].copy()
sc.pp.normalize_total(sle, target_sum=1e4)
sc.pp.log1p(sle)

# Run CCC
lr_res = li.multi.df_to_lr(sle,
                           dea_df=dea_df,
                           resource_name='consensus', # NOTE: uses HUMAN gene symbols!
                           expr_prop=0.1, # calculated for adata as passed - used to filter interactions
                           groupby="cg_cov",
                           stat_keys=["pval", "adj_pval", "t_statistic", "did_pval", 'did_adj_pval', 'did_lfc'],
                           use_raw=False,
                           complex_col='t_statistic', # NOTE: we use the Wald Stat to deal with complexes
                           verbose=True,
                           return_all_lrs=False,
                           )

lr_res.sort_values("interaction_did_adj_pval")[["ligand", "receptor", "source", "target", "interaction_adj_pval", "interaction_did_adj_pval"]]


# nn
dea_nn = pd.read_csv(f"{dea_inputdir}deg_neighborhoods_ncM.csv", index_col=0).reset_index()

dea_nn[dea_nn.gene.isin(["LILRB4"])]


sle.to_df()