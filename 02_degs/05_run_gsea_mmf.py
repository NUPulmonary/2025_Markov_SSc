from unittest import result

import numpy as np
import pandas as pd
import gseapy as gp
from statsmodels.stats.multitest import multipletests
from pathlib import Path

INPUT_DIR = Path('data/05_degs_mmf_filtered/')
HALLMARK_PATH = Path('data/hallmark.csv')
OUTPUT_PATH = Path('data/06_gsea_mmf/')
PERMUTATIONS = 50000
SEED = 1066

hallmark = pd.read_csv(HALLMARK_PATH)
gene_sets = (hallmark
             .groupby('geneset')['genesymbol']
             .apply(list)
             .to_dict())


contrasts = ['mmf-nommf']
for contrast in contrasts:
    all_results = pd.DataFrame()
    contrast_dir = INPUT_DIR / contrast
    for celltype_file in sorted(contrast_dir.iterdir()):
        cell_type = celltype_file.name.split('.')[0]
        print(f"Running GSEA: {celltype_file}")
        df = pd.read_csv(celltype_file, index_col=0)
        ranked = (df.loc[:, 'stat']
                    .dropna()
                    .astype(float)
                    .sort_values(ascending=False))
        ranked.index = ranked.index.str.strip()
        try: 
            res = gp.prerank(
                rnk=ranked,
                gene_sets=gene_sets,
                seed=SEED,
                permutation_num=PERMUTATIONS,
                outdir=None,
                verbose=False
            )
        except Exception as e:
            print(f"Error occurred while running GSEA for {celltype_file}: {e}")
            continue
        result_df = res.res2d.copy()
        result_df['cell_type'] = cell_type
        all_results = pd.concat([all_results, result_df], ignore_index=True)
    _, all_results['padj'], _, _ = multipletests(all_results['NOM p-val'], method='fdr_bh')
    idx = all_results['padj'].eq(0)
    min_p_val = all_results['padj'][~idx].min()
    all_results.loc[idx, 'padj'] = min_p_val * 0.01
    all_results["padj"] = all_results["padj"].astype(float)
    all_results['-log10(padj)'] = -np.log10(all_results.padj)
    all_results = all_results.rename(columns={
        'Lead_genes': 'Leading edge',
    })
    all_results = all_results[['Term', 'NES', 'Leading edge', 'cell_type', 
                        'padj', '-log10(padj)']]
    all_results.to_csv(f'{OUTPUT_PATH}/{contrast}.csv', index=True)