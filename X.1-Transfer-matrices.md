## Transfer Seurat object via matrices

A function to save the important matrices from a Seurat object, to build an AnnData object in Python.

```
seurat_to_matrices <- function(seurat_object, rds_path, output_folder, velocity_object, integration_object) {
  if(missing(seurat_object)) seurat_object <- NULL
  if(missing(rds_path)) rds_path <- NULL
  if(missing(velocity_object)) velocity_object <- FALSE
  if(missing(integration_object)) integration_object <- FALSE

  library(Matrix)
  library(Seurat)

  if(!is.null(rds_path)) {
    seuset <- readRDS(rds_path)
  } else if (!is.null(seurat_object)) {
    seuset <- seurat_object
  } else {
    print("Provide a Seurat object to the argument seurat_object or a path with rds_path.")
  }

  
  # Create output folder
  system(paste("mkdir -p ", output_folder))
  
  # Make meta.data characters:
  seuset@meta.data <- data.frame(lapply(seuset@meta.data, as.character), stringsAsFactors = FALSE)

  # Set assay names per Seurat object type
  if (velocity_object == TRUE) {
    assay_type <- c("sf", "uf")
  } else if (integration_object == TRUE) {
    assay_type <- c("sf", "integrated")
  } else {
    assay_type <- c("RNA")
  }

  ############################################################
  ## Saving the matrices needed for building a adata object ##
  ############################################################
  # Save sparse matri
  for(i in assay_type){
    print(paste0("Generating files at: ", output_folder," for assay: ",i, ", a counts.mtx and a scaled_counts.csv"))
    writeMM(seuset[[i]]@counts, paste0(output_folder, "/","seurat_",i,"_counts.mtx"))
    write.csv(seuset[[i]]@scale.data, paste0(output_folder,"/","seurat_",i,"_scaled_counts.csv"), quote = FALSE)
  }

  # Save metadata table, umap embeddings & HVG info
  write.csv(seuset@meta.data, paste0(output_folder, "/","seurat_metadata.csv"), quote = FALSE)
  write.csv(seuset@reductions$umap@cell.embeddings, paste0(output_folder,"/","seurat_umap_embedding.csv"), quote = FALSE)
  if(integration_object != TRUE){
    write.csv(seuset[[i[1]]]@meta.features[,c("vst.variance.standardized", "vst.variable")], paste0(output_folder,"/","seurat_HVG.csv"), quote = FALSE)
  }
}
```