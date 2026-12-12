import scvi
import scanpy as sc

adata = sc.read_h5ad('./data/35_adata_hvgs.h5ad')

scvi.model.SCVI.setup_anndata(
    adata,
    layer="counts",
    batch_key="library"
)

model_adata = scvi.model.SCVI(adata, n_layers=2, dropout_rate=0.2, n_latent=10)
model_adata.train(max_epochs=400,
                 check_val_every_n_epoch=2,
                 early_stopping=True)

model_adata.save("./data/35_integration_whole")

del adata.obsm
adata.obsm['X_scvi'] = model_adata.get_latent_representation()
adata.write('./data/35_adata_integrated.h5ad')
