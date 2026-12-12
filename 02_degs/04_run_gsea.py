import decoupler
import json
import numpy as np
import pandas as pd
import gseapy as gp
from statsmodels.stats.multitest import multipletests
from pathlib import Path

INPUT_DIR = Path('data/01_degs_3v3_noage_filtered/')
HALLMARK_PATH = Path('data/hallmark.csv')
OUTPUT_PATH = Path('data/03_gsea_3group/')
PERMUTATIONS = 50000
SEED = 1066
PF_GENESET_FILE = 'Harmonizome_PF_set.json'

hallmark = pd.read_csv(HALLMARK_PATH)


keggdb = decoupler.op.resource('KEGG-PC', organism='human')
purine_pathway = keggdb.loc[keggdb.pathway.str.contains('Purine')]
purine_pathway.rename(columns={'pathway': 'geneset'}, inplace=True)
purine_pathway['collection'] = 'KEGG'

hallmark = pd.concat([
            hallmark,
            purine_pathway
        ])

gene_sets = (hallmark
             .groupby('geneset')['genesymbol']
             .apply(list)
             .to_dict())

contrasts = ['sscild_vs_ssc', 'ssc_vs_control', 'sscild_vs_control', 'sex']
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
        cell_type_clean = cell_type.replace('_', ' ')
        result_df['cell_type'] = cell_type_clean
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