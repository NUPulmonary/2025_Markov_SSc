# 01. Merge the 22 Xenium sections (2 runs), filter cells, SCTransform, PCA/UMAP and Seurat clustering
# Author: Max Schleck
# Run as a SLURM job with `Rscript` (module R/4.2.3)
# Output: 03_hLung_dualRun_AGG.rds
library(Seurat)
library(future)
library(sctransform)
options(future.globals.maxSize = 100000 * 1024^2)


# Loading

ROOT <- "../"

data.dir <- paste0(ROOT, "data/20240611__174607__20240611_X2_Misharin")

hLung.1 <- LoadXenium(paste(data.dir,"output-XETG00191__0006762__Misharin_hLung_1__20240611__174838",sep="/"),assay = "RNA")
hLung.2 <- LoadXenium(paste(data.dir,"output-XETG00191__0006762__Misharin_hLung_2__20240611__174838",sep="/"),assay = "RNA")
hLung.3 <- LoadXenium(paste(data.dir,"output-XETG00191__0006762__Misharin_hLung_3__20240611__174838",sep="/"),assay = "RNA")
hLung.4 <- LoadXenium(paste(data.dir,"output-XETG00191__0006762__Misharin_hLung_4__20240611__174838",sep="/"),assay = "RNA")
hLung.5 <- LoadXenium(paste(data.dir,"output-XETG00191__0006762__Misharin_hLung_5__20240611__174838",sep="/"),assay = "RNA")
hLung.6 <- LoadXenium(paste(data.dir,"output-XETG00191__0006777__Misharin_hLung_1__20240611__174838",sep="/"),assay = "RNA")
hLung.7 <- LoadXenium(paste(data.dir,"output-XETG00191__0006777__Misharin_hLung_2__20240611__174838",sep="/"),assay = "RNA")
hLung.8 <- LoadXenium(paste(data.dir,"output-XETG00191__0006777__Misharin_hLung_3__20240611__174838",sep="/"),assay = "RNA")
hLung.9 <- LoadXenium(paste(data.dir,"output-XETG00191__0006777__Misharin_hLung_4__20240611__174838",sep="/"),assay = "RNA")
hLung.10 <- LoadXenium(paste(data.dir,"output-XETG00191__0006777__Misharin_hLung_5__20240611__174838",sep="/"),assay = "RNA")
hLung.11 <- LoadXenium(paste(data.dir,"output-XETG00191__0006777__Misharin_hLung_6__20240611__174838",sep="/"),assay = "RNA")

data.dir <- paste0(ROOT, "data/20240711__183229__20240711_X1_Misharin")

hLung.12 <- LoadXenium(paste(data.dir,"output-XETG00190__0043023__Misharin_hLung_1__20240711__183458",sep="/"),assay = "RNA")
hLung.13 <- LoadXenium(paste(data.dir,"output-XETG00190__0043023__Misharin_hLung_2__20240711__183459",sep="/"),assay = "RNA")
hLung.14 <- LoadXenium(paste(data.dir,"output-XETG00190__0043023__Misharin_hLung_3__20240711__183459",sep="/"),assay = "RNA")
hLung.15 <- LoadXenium(paste(data.dir,"output-XETG00190__0043023__Misharin_hLung_4__20240711__183459",sep="/"),assay = "RNA")
hLung.16 <- LoadXenium(paste(data.dir,"output-XETG00190__0043023__Misharin_hLung_5__20240711__183459",sep="/"),assay = "RNA")
hLung.17 <- LoadXenium(paste(data.dir,"output-XETG00190__0043030__Misharin_hLung_1__20240711__183459",sep="/"),assay = "RNA")
hLung.18 <- LoadXenium(paste(data.dir,"output-XETG00190__0043030__Misharin_hLung_2__20240711__183459",sep="/"),assay = "RNA")
hLung.19 <- LoadXenium(paste(data.dir,"output-XETG00190__0043030__Misharin_hLung_3__20240711__183459",sep="/"),assay = "RNA")
hLung.20 <- LoadXenium(paste(data.dir,"output-XETG00190__0043030__Misharin_hLung_4__20240711__183459",sep="/"),assay = "RNA")
hLung.21 <- LoadXenium(paste(data.dir,"output-XETG00190__0043030__Misharin_hLung_5__20240711__183459",sep="/"),assay = "RNA")
hLung.22 <- LoadXenium(paste(data.dir,"output-XETG00190__0043030__Misharin_hLung_6__20240711__183459",sep="/"),assay = "RNA")


# Do hLung.1 Solo as the merge functionality wants it split out.

# Now loop over remaining
cell_ids <- c("XEN0135","XEN0136","XEN0137","XEN0138","XEN0139","XEN0140","XEN0141","XEN0142","XEN0143","XEN0144","XEN0145",
                "XEN0182","XEN0183","XEN0184","XEN0185","XEN0186","XEN0187","XEN0188","XEN0189","XEN0190","XEN0191","XEN0192")
samples <- list(hLung.2, hLung.3,hLung.4,hLung.5,hLung.6,hLung.7,hLung.8,hLung.9,hLung.10,hLung.11,hLung.12,
        hLung.13,hLung.14,hLung.15,hLung.16,hLung.17,hLung.18,hLung.19,hLung.20,hLung.21,hLung.22)


hLung.can <- merge(hLung.1, samples,add.cell.ids =  cell_ids)

# Filtering to force 1TPC minimums
hLung.can <- subset(hLung.can, subset = nCount_RNA > 4)
hLung.can <- subset(hLung.can, subset = nFeature_RNA > 2)

# Simple Clustering
hLung.can <- SCTransform(hLung.can, assay = "RNA", vst.flavor = "v2")
hLung.can <- RunPCA(hLung.can, npcs = 48, verbose = TRUE)
hLung.can <- RunUMAP(hLung.can, dims = 1:40, verbose = FALSE)
hLung.can <- FindNeighbors(hLung.can, dims = 1:40, verbose = TRUE)
hLung.can <- FindClusters(hLung.can, verbose = TRUE)
saveRDS(hLung.can, file = paste0(ROOT, 'data/03_hLung_dualRun_AGG.rds'))
