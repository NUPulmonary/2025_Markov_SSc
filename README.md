# Profibrotic monocyte-derived alveolar macrophages as a biomarker and therapeutic target in systemic sclerosis-associated interstitial lung disease
https://www.biorxiv.org/content/10.1101/2025.08.07.669006

This repository contains analysis code for this study. Please, direct any questions to the corresponding authors of the study, or feel free to open an issue in this repository.

The code was run in a few different environments, each of which is defined here:

- 00_clinical: (`clinical`), clinical data preprocessing, aggregation, plots & tables
- 01_ssc-bal: (`rsc` and `scvi`), scRNAseq sample integration and processing
- 02_degs: (`rsc` and `renv`), creating pseudobulk profiles, modeling DEGs with DESeq2, running GSEA, running GSVA, and interpeting results
- 03_trajectory: (`cellrank`), identifying MoAM -> TRAM trajectories using cellrank2
- 04_xenium: (see folder's README for environment details), processing xenium data
- 05_plots: (`rsc`) additional publication-ready plots
- 06_reanalysis: reanalysis of publicly available scRNA-seq data sets https://github.com/luisa-cusick/ssc_external_dataset

Conda environments (`rsc`, `scvi`, `cellrank`) requirements are written to 2 files -- the environment.yml files include conda history (a record of explicitly installed pacakges) and requirements.txt files include version/buidl info (a record of each package installed in the environment including version and build info and the version of python). `clinical` is a pip environment and its frozen state is recorded in clinical_frozen.txt. We used python==3.12.4 for this pip environment. `renv` is defined in renv.lock.