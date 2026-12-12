# Xenium spatial transcriptomics of SSc-ILD and donor lungs: analysis code

This folder holds the code that takes the Xenium raw output to the figures and tables
for Figures 5–7, Figures S5–S7 and Table S10.

- **Steps 01–07**: Maxwell Schleck. Raw Xenium output → clustered, sub-clustered
  AnnData object with CellCharter niches.
- **Steps 08–11**: Nikolay Markov. Cell type annotation, figures and statistics.

## Data

- 22 Xenium sections (Xenium Onboard Analysis `xenium-2.0.0.10`, panel `hLung_94g`,
  383 genes) from 11 tissue blocks of 3 donor lungs and 4 SSc-ILD lungs. Each block was
  profiled in two runs:
  - Run 1, 2024-06-11: `XEN0135`–`XEN0145`
  - Run 2, 2024-07-11: `XEN0182`–`XEN0192`
- Final object (`32_xenium_v4.h5ad`): 1,635,869 cells.
  - `X` is `log1p` of counts normalized to 10^6 per cell.
  - `raw` holds the raw counts.
  - `obsm['X_umap']` is the Seurat SCT UMAP.

## Folder layout and paths

All scripts and notebooks set `ROOT = '../'` and expect to be run from this folder, with
the data in a sibling `data/` folder:

```
<project>/
├── code/                                     # this folder
│   ├── alveoli/                              # alveoli outlines exported from Xenium Explorer (step 11)
│   └── 00_figures/                           # figure and table output of steps 09–11
└── data/
    ├── 20240611__174607__20240611_X2_Misharin/   # Xenium output, run 1
    ├── 20240711__183229__20240711_X1_Misharin/   # Xenium output, run 2
    └── …                                     # intermediate files written by steps 01–08
```

Three inputs are included in this folder:
- `SSc-ILD Xenium analysis.csv`: annotation table (sub-cluster → cell type levels 1–4), used by step 08.
- `Table_S9_xenium_cell_types.csv`: Table S9, read by step 09 for the marker gene list in Figure S5B.
- `alveoli/`: alveoli outlines (1,157 polygons from 6 sections), read by step 11 through
  `utils.load_data()`. One folder per Xenium section, one `S<slide>_R<region>_A<alveolus>_coord*.csv`
  per alveolus (two header lines with the selection name and area, then the vertex `X,Y`
  coordinates in µm).

Steps 09–11 load the Arial font from a local folder (`FONT_DIR`); change it to a folder that
holds Arial `.ttf` files.

## Workflow

```
Xenium output (22 sections, cell_feature_matrix.h5 + cells.csv.gz)
 │
 ├─ 01_R_hLung_dualRun_AGG.R ─────────── Seurat: merge, filter, SCTransform, PCA/UMAP, clusters
 │     └─ 03_hLung_dualRun_AGG.rds
 │         └─ 03_R_hLung_AGG_viz.ipynb ── export clusters/UMAP, FindSubCluster on 13 clusters
 │               └─ 04_SCT_META.csv (sub.cluster.final), 03_SCT_AGG_UMAP.csv
 │
 ├─ 02_py_cellcharter_hLung_dualRun_AGG.py ── scVI + CellCharter spatial niches (k = 11)
 │     └─ cellcharter-niches_dualRun.h5ad
 │
 └─ 04_hLung_subclustering_CB.ipynb ──── assemble AnnData (counts + metadata + clusters + UMAP + niches)
       └─ 05_hLung_AGG_subcluster_annotated.h5ad
           ├─ 05_export_32c7_cells.ipynb ── export cells of sub-cluster 32.7
           │     └─ 06_R_32c7_subclustering.R ── re-cluster sub-cluster 32.7 (uses 03_hLung_dualRun_AGG.rds)
           │           └─ global_subclustering_SCT_32c7.csv
           └─ 07_Ssc_subclustering_labels_update.ipynb ── add 32.7.x labels ── 32_xenium_v3.h5ad
                 └─ 08_assign_cell_types.ipynb ── cell type levels 1–4
                       └─ 32_xenium_v4.h5ad ──► 09_figure_plots.ipynb    (Fig 5, S5, Table S10)
                                            ├─► 10_im_figure_plots.ipynb (Fig 7A–C, S7A)
                                            └─► 11_regions_plots.ipynb   (Fig 6, S6, 7E)
```

## Steps

| Step | File | Author | Inputs | Outputs (in `data/` unless noted) |
|---|---|---|---|---|
| 01 | `01_R_hLung_dualRun_AGG.R` | MS | Xenium output folders | `03_hLung_dualRun_AGG.rds` |
| 02 | `02_py_cellcharter_hLung_dualRun_AGG.py` | MS | Xenium output folders | `cellcharter-niches_dualRun.h5ad` |
| 03 | `03_R_hLung_AGG_viz.ipynb` | MS | step 01 | `03_SCT_AGG_cluster.csv`, `03_SCT_AGG_UMAP.csv`, `04_SCT_META.csv`, `04_subClustering_hLung.rds` |
| 04 | `04_hLung_subclustering_CB.ipynb` | MS | Xenium output, steps 02, 03 | `05_hLung_AGG_subcluster_annotated/05_hLung_AGG_subcluster_annotated.h5ad` |
| 05 | `05_export_32c7_cells.ipynb` | MS | step 04 | `human_peri_fibro_subcluster_index.csv` |
| 06 | `06_R_32c7_subclustering.R` | MS | steps 01, 05 | `global_subclustering_32c7.rds`, `global_subclustering_SCT_32c7.csv` |
| 07 | `07_Ssc_subclustering_labels_update.ipynb` | MS | steps 04, 06 | `32_xenium_v3.h5ad` |
| 08 | `08_assign_cell_types.ipynb` | NM | step 07, `SSc-ILD Xenium analysis.csv` | `32_xenium_v4.h5ad` |
| 09 | `09_figure_plots.ipynb` | NM | step 08, `Table_S9_xenium_cell_types.csv` | Figure 5, Figure S5, Table S10 (`00_figures/`) |
| 10 | `10_im_figure_plots.ipynb` | NM | step 08 | Figure 7A–C, Figure S7A (`00_figures/`) |
| 11 | `11_regions_plots.ipynb` | NM | step 08, `alveoli/` | Figure 6, Figure S6, Figure 7E (`00_figures/`) |
| – | `utils.py` | NM | | helper functions for steps 09–11 |
| – | `R_environment_4.2.3.csv` | MS | | R package versions for steps 01, 03, 06 |
| – | `02_py_cellcharter_hLung_dualRun_AGG_requirements.txt` | MS | | Python package versions for step 02 |

MS: Maxwell Schleck; NM: Nikolay Markov.

Steps 01, 02 and 06 were run as SLURM batch jobs, all other steps were run interactively in Jupyter.

### Main methods and parameters

- **Cell filtering (01)**: `nCount_RNA > 4` and `nFeature_RNA > 2`.
- **Clustering (01)**: `SCTransform(vst.flavor = "v2")`, 48 PCs, then UMAP and SNN graph on
  PCs 1–40. `FindClusters` uses the default resolution (0.8).
- **Sub-clustering (03)**: `FindSubCluster` on the SCT SNN graph, applied to clusters
  2, 5, 7, 9, 11, 12, 13, 14, 16, 18, 28, 32 and 33. This gives `sub.cluster.final`.
- **Sub-clustering (05–07)**: sub-cluster 32.7 ("Pericytes, adventitial fibroblasts,
  proliferating", 787 cells) was re-clustered with `FindClusters(resolution = 0.1)`. This gave
  32.7.0, 32.7.1 and 32.7.2.
- **Niches (02)**:
  - scVI latent space (`batch_key = sample`, seed 12345) on log-CPM data.
  - Squidpy Delaunay spatial graph per section, with long links removed.
  - CellCharter neighbourhood aggregation with 3 layers.
  - `ClusterAutoK` over k = 2–10, then predictions for k = 5, 8 and 11. `cellcharter_11` is used.
  - Steps 09–10 renumber the niches 1–11 (`adata.obs['niche']`).
- **Cell type labels (08)**: each `sub.cluster.final` value is mapped to levels 1–4
  through the annotation table.
- **Differential abundance (09, 10)**:
  - Two-sided Mann–Whitney U test between donor and SSc-ILD blocks, followed by
    Benjamini–Hochberg FDR.
  - The test unit is the per-block percentage of cells (or of niche).
  - Subject LT221 (block LTR722) is excluded.
- **Alveolar analysis (11)**:
  - Alveoli were outlined by hand in Xenium Explorer on the 6 donor sections of Run 2
    and exported as polygon coordinates. The notebook reads them from `alveoli/` in this folder.
  - A cell is assigned to an alveolus if its centroid lies inside the polygon.
  - Resident AMs and MoAMs (and AT1/AT2 cells in the CCL2 analysis) that lie within 10 µm
    of an outline are also assigned to the nearest alveolus.
  - Counts are normalized to alveolus area.
  - Comparisons are paired Wilcoxon tests on per-section means, with BH FDR.

## Figure → code map

| Output file (`00_figures/`) | Notebook |
|---|---|
| `Figure_5A_umap.pdf`, `Figure_5B_expr.pdf`, `Figure_5C_cell_types.pdf`, `Figure_5D_diff_abundance_hor.pdf`, `Figure_5E_niche_diff_abd.pdf` | 09 |
| `Figure_S5B_markers.pdf`, `Figure_S5C_replicas_corr.pdf`, `Figure_S5D_cell_type_abundance_lvl1.pdf`, `Figure_S5E_niche_composition_donor.pdf`, `Figure_S5F_niche_composition_ssc.pdf`, `Figure_S5G_niche_composition_donor_col.pdf`, `Figure_S5H_niche_composition_donor_col.pdf` (SSc-ILD, column-normalized), `Figure_S5I_cell_type_niche.pdf`, `Figure_S5J_cell_type_niche_col.pdf` | 09 |
| `Table_S10_niche_section_composition.xlsx` | 09 |
| `Figure_7A_im_umap.pdf`, `Figure_7B_im_markers_dotplot.pdf`, `Figure_7B_im_markers_heatmap.pdf`, `Figure_7C_im_diff_abundance.pdf`, `Figure_S7A_im_n_cells.pdf` | 10 |
| `Figure_6A_alveoli_ccl3.pdf`, `Figure_6B_ccl3_4_pct.pdf`, `Figure_6C_ccl3_alv_abundance.pdf`, `Figure_6D_moam_alv_abundance.pdf`, `Figure_6E_ccl2_alv_abundance.pdf`, `Figure_7E_im_alv_abundance.pdf` | 11 |
| `Figure_S6A_alveoli_stats.pdf`, `Figure_S6B_am_cnt_distr.pdf`, `Figure_S6D_alveoli_mt1h.pdf`, `Figure_S6E_mt1h_pct.pdf` | 11 |

Figures S5A, S6C and 7D are images and are not produced by this code.

## Software environment

- **Steps 01, 03, 06 (R)**: run with R version `4.2.3`, using the packages listed in
  `R_environment_4.2.3.csv`. Main versions: Seurat 5.0.1, SeuratObject 5.0.1,
  sctransform 0.4.1, glmGamPoi 1.10.2, future 1.33.1, Matrix 1.6-5.
- **Step 02 (Python)**: run in a separate virtualenv (Python 3.9.12). Its packages are listed
  in `02_py_cellcharter_hLung_dualRun_AGG_requirements.txt`. Main versions: cellcharter 0.2.0,
  scvi-tools 0.20.3, squidpy 1.4.1, scanpy 1.10.0, anndata 0.10.6, torch 1.12.1,
  pytorch-lightning 1.9.5, jax/jaxlib 0.4.25, numpy 1.23.4, pandas 2.2.1, scipy 1.12.0,
  scikit-learn 1.4.1.post1.
- **Steps 04, 05, 07–11**: Python 3.9.12, `scvi_requirements.txt` at the root of the repository.

## Notes

- **Table S9 naming.** `Table_S9_xenium_cell_types.csv` uses an earlier name for one cell
  type, "Endothelial cell capillary aerocyte", and still lists "Pericytes, adventitial
  fibroblasts" as a level-3 type. Step 09 renames the former to match the annotation in
  `32_xenium_v4.h5ad`. The latter matches no cell type there, but its marker genes are still
  included in the Figure S5B marker list.
