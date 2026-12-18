#!/usr/bin/env nextflow

/*
* Combines upstream samples into one Seurat object and clusters
* If no combination is desired, a separate module should be written to normalize and cluster
*/


process seurat_combine {
    tag "all_samples"

    input: 
    // Combined channel of intermediate seurat objects
    path("rds_files/*") //staging folder for single_seurat objects
    val resolution
    val seed

    output:
    path("All_samples_clustered_seurat.rds"), emit: combined_seurat
    path("All_samples_umap.pdf"), emit: combined_umap
    path("All_samples_umap_split.pdf"), emit: split_umap
    path("All_samples_top_cluster_genes.xlsx"), emit: top_genes

    script:

    """
    #!/usr/bin/env Rscript

    library(Seurat)
    library(tidyverse)
    library(openxlsx)
    set.seed(${seed})

    # Combine intermediates
    rds_paths = list.files(path = 'rds_files', pattern = "\\\\.rds\$", full.names = TRUE)
    cat("Found", length(rds_paths), "objects to merge.\\n") # Verbose
    seurat_list = lapply(rds_paths, readRDS)

    if(length(seurat_list) ==1) {
        seurat_obj = seurat_list[[1]]
    } else {
        first_obj = seurat_list[[1]]
        rest_objs = seurat_list[-1]
        seurat_obj = merge(x= first_obj, y = rest_objs)
    }

    seurat_obj = NormalizeData(seurat_obj)
    seurat_obj = FindVariableFeatures(seurat_obj, selection.method = 'vst', nfeatures = 2000)
    seurat_obj = ScaleData(seurat_obj, features = rownames(seurat_obj))
    seurat_obj = RunPCA(seurat_obj)

    # Calculate ndims from explained variance, with some restrictions
    # Thresholds
    minpct = 0.1 # At least 0.1% explained by a PC
    csum_thresh = 90 # Up to 90% cumulative variance explained
    min_dims = 10 # could go lower but I have rarely done so
    max_dims = 30


    stdev = seurat_obj[["pca"]]@stdev
    pct = (stdev^2/sum(stdev^2))*100 # Percent explained per PC
    csum = cumsum(pct) # cumulative percent explained by PC
    drop_pc = which(abs(diff(pct)) < minpct)[1]
    cum_idx = which(csum > csum_thresh)[1]
    selected_pcs = min(drop_pc, cum_idx, na.rm = TRUE) # Which comes first
    if (is.na(selected_pcs) || is.infinite(selected_pcs)) {
        selected_pcs <- max_dims
    }

    use_dims = max(min_dims, min(selected_pcs, max_dims)) # Move within acceptable range

    seurat_obj = JoinLayers(seurat_obj, assay = 'RNA')
    seurat_obj = FindNeighbors(seurat_obj, dims = 1:use_dims)
    seurat_obj = FindClusters(seurat_obj, resolution= ${resolution})
    seurat_obj = RunUMAP(seurat_obj, dims = 1:use_dims)

    pdf("All_samples_umap.pdf")
    DimPlot(seurat_obj, reduction = 'umap')
    dev.off()

    pdf("All_samples_umap_split.pdf")
    DimPlot(seurat_obj, reduction = 'umap', split.by = 'orig.ident')
    dev.off()

    sample_markers = FindAllMarkers(seurat_obj, only.pos = TRUE)
    sample_markers %>%
        group_by(cluster) %>%
        dplyr::filter(avg_log2FC > 1) %>%
        slice_head(n=50) %>%
        ungroup() -> top50
    
    write.xlsx(top50, "All_samples_top_cluster_genes.xlsx")

    saveRDS(seurat_obj, file = "All_samples_clustered_seurat.rds")
    """

}