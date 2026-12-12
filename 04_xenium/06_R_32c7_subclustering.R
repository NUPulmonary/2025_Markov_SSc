# 06. Re-cluster the "Pericytes, adventitial fibroblasts, proliferating" cells (sub-cluster 32.7)
# Author: Max Schleck
# Run as a SLURM job with `Rscript` (module R/4.2.3)
# Run after 05_export_32c7_cells.ipynb and before 07_Ssc_subclustering_labels_update.ipynb
# Inputs: 03_hLung_dualRun_AGG.rds (step 01), human_peri_fibro_subcluster_index.csv (step 05)
# Output: global_subclustering_SCT_32c7.csv (used in step 07)
library(future)
library(sctransform)
library(Seurat)
options(future.globals.maxSize = 100000 * 1024^2)


# Loading
ROOT <- "../"
data.dir <- paste0(ROOT, "data/")
mLung <- readRDS(paste0(data.dir,'03_hLung_dualRun_AGG.rds'))


meta <- read.csv(paste0(data.dir,'human_peri_fibro_subcluster_index.csv'))

mLung[["CellName"]] <- colnames(mLung)
sub_obj <- subset(mLung, subset = CellName %in% meta$X )
label="32c7"


sub_reclustered <- FindClusters(sub_obj, verbose = FALSE, resolution = 0.1)
saveRDS(sub_reclustered, file = paste0(data.dir,"/global_subclustering_",label,".rds"))
write.csv(sub_reclustered@meta.data, file = paste0(data.dir,"/global_subclustering_SCT_",label,".csv"))
