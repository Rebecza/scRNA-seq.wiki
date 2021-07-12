# Transfer Seurat object to Python

Explaining the transfer for different Seurat objects, to use in Python based tools (like [scvelo](https://scvelo.readthedocs.io/) or [SCEPIA](https://github.com/vanheeringen-lab/scepia)).

This page outlines two options for transferring your Seurat object:
- Obtain the matrices from the Seurat object, load into an AnnData object in Python.
- Transfer with SeuratDisk a .h5ad file (a HDF5-based AnnData containing file).

## Saving matrices from Seurat to build AnnData

The different analyses in Seurat result in Seurat objects with a different build-up!
For instance when processing for RNA velocity or performing an integrated Seurat object. 
Raw counts and normalized counts can be stored sparse, to save diskspace.

### Saving matrices from Seurat object

Steps in R to save important matrices: 

```
writeMM(seuset[["RNA"]]@counts, "seuset_counts.mtx")
write.csv(seuset@meta.data, "seuset_metadata.csv", quote = FALSE)
write.csv(seuset@reductions$umap@cell.embeddings, "seuset_umap_embedding.csv", quote = FALSE)

## For SCEPIA specifically
write.csv(seuset[["RNA"]]@scale.data, "seuset_scaled_counts.csv", quote = FALSE)
## HVG details needed for SCEPIA (as adata.var['dispersions_norm'] and adata.var["highly_variable"] respectively)
write.csv(seuset[["RNA"]]@meta.features[,c("vst.variance.standardized", "vst.variable")], "seuset_HVG.csv"), quote = FALSE)
```
Steps in Python to build AnnData:

```
## Load files:
raw_spliced = scipy.io.mmread("seuset_counts.csv")
scaled_spliced = np.asmatrix(pd.read_csv("seuset_scaled_counts.csv", index_col = 0))
metadata = pd.read_csv("seuset_metadata.csv", index_col = 0)
featuredata = pd.read_csv("seuset_HVG.csv", index_col = 0)
umap_embedding = np.asmatrix(pd.read_csv("seuset_umap_embedding.csv", index_col = 0))

## Built adata object:
## matrices from Seurat need Transposing before adding.
adata = ad.AnnData(X = scaled_spliced.T,
                   obs = metadata,
                   var = featuredata
                  )
adata.layers["spliced"] = scaled_spliced.T
adata.layers["unspliced"] = scaled_unspliced.T
adata.obsm["X_umap"] = umap_embedding

## additional steps for SCEPIA: 
```



### Saving matrices for RNA Velocity analysis

```
writeMM(seuset[["sf"]]@counts, "seuset_spliced_counts.mtx")
writeMM(seuset[["uf"]]@counts, "seuset_unspliced_counts.mtx")
write.csv(seuset@meta.data, "seuset_metadata.csv", quote = FALSE)
write.csv(seuset@reductions$umap@cell.embeddings, "seuset_umap_embedding.csv", quote = FALSE)

## For SCEPIA specifically
write.csv(seuset[["RNA"]]@scale.data, "seuset_scaled_counts.csv", quote = FALSE)
## HVG details needed for SCEPIA (as adata.var['dispersions_norm'] and adata.var["highly_variable"] respectively)
write.csv(seuset[["RNA"]]@meta.features[,c("vst.variance.standardized", "vst.variable")], "seuset_HVG.csv"), quote = FALSE)
```

