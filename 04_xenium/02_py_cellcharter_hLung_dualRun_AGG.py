# 02. Spatial niches with CellCharter (scVI latent space, 3-layer neighbourhood aggregation, k = 5, 8, 11)
# Author: Max Schleck
# Run as a SLURM job
# Python environment: 02_py_cellcharter_hLung_dualRun_AGG_requirements.txt (Python 3.9.12)
# Output: cellcharter-niches_dualRun.h5ad (only obs['cellcharter_11'] is used downstream)
#
# Note: the 'condition' labels below are only used for bookkeeping in this script and are not
# carried downstream (step 04 takes only the cellcharter_* columns from this object).
import anndata as ad
import squidpy as sq
import cellcharter as cc
import pandas as pd
import scanpy as sc
import scvi
import numpy as np


ROOT = "../"

data_dir_list = [
    ROOT + "data/20240611__174607__20240611_X2_Misharin",
    ROOT + "data/20240711__183229__20240711_X1_Misharin"
]


region_dir = {
    "XEN0135": ["output-XETG00191__0006762__Misharin_hLung_1__20240611__174838","Donor",0],
    "XEN0136": ["output-XETG00191__0006762__Misharin_hLung_2__20240611__174838","Donor",0],
    "XEN0139": ["output-XETG00191__0006762__Misharin_hLung_5__20240611__174838","Donor",0],
    "XEN0140": ["output-XETG00191__0006777__Misharin_hLung_1__20240611__174838","Donor",0],
    "XEN0141": ["output-XETG00191__0006777__Misharin_hLung_2__20240611__174838","Donor",0],
    "XEN0142": ["output-XETG00191__0006777__Misharin_hLung_3__20240611__174838","Donor",0],
    "XEN0182": ["output-XETG00190__0043023__Misharin_hLung_1__20240711__183458","Donor",1],
    "XEN0184": ["output-XETG00190__0043023__Misharin_hLung_3__20240711__183459","Donor",1],
    "XEN0186": ["output-XETG00190__0043023__Misharin_hLung_5__20240711__183459","Donor",1],
    "XEN0188": ["output-XETG00190__0043030__Misharin_hLung_2__20240711__183459","Donor",1],
    "XEN0191": ["output-XETG00190__0043030__Misharin_hLung_5__20240711__183459","Donor",1],
    "XEN0192": ["output-XETG00190__0043030__Misharin_hLung_6__20240711__183459","Donor",1],
    "XEN0137": ["output-XETG00191__0006762__Misharin_hLung_3__20240611__174838","Ssc",0],
    "XEN0138": ["output-XETG00191__0006762__Misharin_hLung_4__20240611__174838","Ssc",0],
    "XEN0143": ["output-XETG00191__0006777__Misharin_hLung_4__20240611__174838","Ssc",0],
    "XEN0144": ["output-XETG00191__0006777__Misharin_hLung_5__20240611__174838","Ssc",0],
    "XEN0145": ["output-XETG00191__0006777__Misharin_hLung_6__20240611__174838","Ssc",0],
    "XEN0183": ["output-XETG00190__0043023__Misharin_hLung_2__20240711__183459","Ssc",1],
    "XEN0185": ["output-XETG00190__0043023__Misharin_hLung_4__20240711__183459","Ssc",1],
    "XEN0187": ["output-XETG00190__0043030__Misharin_hLung_1__20240711__183459","Ssc",1],
    "XEN0189": ["output-XETG00190__0043030__Misharin_hLung_3__20240711__183459","Ssc",1],
    "XEN0190": ["output-XETG00190__0043030__Misharin_hLung_4__20240711__183459","Ssc",1]
}


data_dict = {}

for key,val in region_dir.items():
    data_dir = data_dir_list[val[2]]
    adata = sc.read_10x_h5(f'{data_dir}/{val[0]}/cell_feature_matrix.h5')

    meta = pd.read_csv(f'{data_dir}/{val[0]}/cells.csv.gz', index_col = 0)

    adata.obs = adata.obs.merge(meta, right_index = True, left_index = True)
    adata.obs['condition'] = [val[1]] * len(adata.obs.index)
    adata.obs['sample'] = [key] * len(adata.obs.index)
    adata.obs.index = [key + "_" + i for i in adata.obs.index]


    data_dict[key] = adata

    print(f"Done {key}")

adata = ad.concat(data_dict)
adata.var['gene_name'] = adata.var.index
adata.var['gene_ids'] = adata.var.index
sc.pp.calculate_qc_metrics(adata, percent_top = [10,20], inplace=True)


# Place sections side by side in a common coordinate frame (gaps prevent cross-section neighbours)
counter_col = 0
counter_row = 0
x_max = 0
y_max = 0
y_pad = 0
x_pad = 0

adata.obs['spatial_pos_fix_x'] = adata.obs["x_centroid"].copy()
adata.obs['spatial_pos_fix_y'] = adata.obs["y_centroid"].copy()
for key in data_dict.keys():
    #Handle X coords
    x_max = 0
    centroid_x = adata.obs[adata.obs['sample'] == key]["x_centroid"]
    adata.obs.loc[centroid_x.index,"spatial_pos_fix_x"] = [i + x_pad for i in centroid_x]
    x_max = adata.obs[adata.obs['sample'] == key]["spatial_pos_fix_x"].max() + 10000
    x_pad = x_max

    #Handle Y Coords
    centroid_y = adata.obs[adata.obs['sample'] == key]["y_centroid"]
    adata.obs.loc[centroid_y.index,"spatial_pos_fix_y"] = [i + y_pad for i in centroid_y]
    if adata.obs["spatial_pos_fix_y"].max() > y_max:
        y_max = adata.obs[adata.obs['sample'] == key]["spatial_pos_fix_y"].max()
    counter_col = counter_col + 1

    # Reset column and row
    if counter_col == 2:
        x_pad = 0
        y_pad = y_max + 50000
        y_max = 0
        counter_col = 0


adata.obsm["spatial"] = adata.obs[["spatial_pos_fix_x", "spatial_pos_fix_y"]].copy().to_numpy()

adata.obs['sample'] = adata.obs['sample'].astype('category')

sc.pp.filter_genes(adata, min_counts=1)
sc.pp.filter_cells(adata, min_counts=1)

adata.layers["counts"] = adata.X.copy()

sc.pp.normalize_total(adata, target_sum=1e6)
sc.pp.log1p(adata)

scvi.settings.seed = 12345
scvi.model.SCVI.setup_anndata(
    adata,
    layer="counts",
    batch_key='sample'
)

model = scvi.model.SCVI(adata)

model.train(early_stopping=True, enable_progress_bar=True)
adata.obsm['X_scVI'] = model.get_latent_representation(adata).astype(np.float32)
sq.gr.spatial_neighbors(adata,library_key='sample', coord_type='generic', delaunay=True, spatial_key='spatial')
cc.gr.remove_long_links(adata)

cc.gr.aggregate_neighbors(adata, n_layers=3, use_rep='X_scVI', out_key='X_cellcharter', sample_key='sample')


autok = cc.tl.ClusterAutoK(
    n_clusters=(2,10),
    max_runs=10,
    model_params=dict(
        random_state=12345
    )
)
autok.fit(adata, use_rep='X_cellcharter')

cc.pl.autok_stability(autok, save = f'{data_dir}/niche_stability.png')


adata.obs['cellcharter_5'] = autok.predict(adata, use_rep='X_cellcharter', k=5)
adata.obs['cellcharter_8'] = autok.predict(adata, use_rep='X_cellcharter', k=8)
adata.obs['cellcharter_11'] = autok.predict(adata, use_rep='X_cellcharter', k=11)
adata.write_h5ad(ROOT + 'data/cellcharter-niches_dualRun.h5ad')
