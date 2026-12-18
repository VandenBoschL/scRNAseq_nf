#!/usr/bin/env nextflow

/*
* For each sample, run basic Seurat processing
* Mitochondrial pattern is set for MOUSE (^mt-); change to '^MT-' for human
* This module is written only for early processing of single samples
* Downstream normalization and clustering to be done in later modules
*/


process seurat_process {
    tag "${meta.sample_id}"

    input:
    tuple val(meta), path(filtered_cb_h5)
    val seed

    output:
    path("${meta.sample_id}_seurat.rds"), emit: single_seurat // No longer need the metadata after this module
    path("${meta.sample_id}_QC_summary.txt"), emit: single_qc

    script:
    // Assign metadata values
    def meta_assignments = meta.metadata.collect { k, v ->
        'seurat_obj[["' + k + '"]] <- "' + v + '"' // fussy string concatenation to create the lines
    }.join('\n      ')

    """
    #!/usr/bin/env Rscript

    library(Seurat)
    library(tidyverse)
    library(scCustomize) # For reading in files
    library(scDblFinder)
    set.seed(${seed})

    seurat_obj.data = Read_CellBender_h5_Mat("${filtered_cb_h5}") # Make sure this is the correct encoding
    seurat_obj = CreateSeuratObject(counts = seurat_obj.data, project = "${meta.sample_id}", min.cells=3, min.features = 200)

    ncells_raw = ncol(seurat_obj)

    # Add Metadata values
    ${meta_assignments}

    seurat_obj[['percent.mt']] = PercentageFeatureSet(seurat_obj, pattern = '^mt-') \\ Change if working in human

    feature_summary = summary(seurat_obj[['nFeature_RNA']])
    count_summary = summary(seurat_obj[['nCount_RNA']])
    mt_summary = summary(seurat_obj[['percent.mt']])

    # subset object on MAD for nfeatures
    MAD_nFeature = mad(seurat_obj[["nFeature_RNA", drop = TRUE]])
    med_nFeature = median(seurat_obj[["nFeature_RNA", drop = TRUE]])
    MAD_upper = med_nFeature + (3 * MAD_nFeature)
    MAD_lower = med_nFeature - (3 * MAD_nFeature)
    if (MAD_lower < 200){ # Deal with plausible negative values for lower bound MAD
        MAD_lower = 200
    }
    seurat_obj = subset(seurat_obj, subset = nFeature_RNA > MAD_lower & nFeature_RNA < MAD_upper & percent.mt < 5)

    ncells_feature_filt = ncol(seurat_obj)

    # Run scDbl to remove doublets
    sce = as.SingleCellExperiment(seurat_obj)
    sce = scDblFinder(sce, samples = 'orig.ident')
    dbl_numbers = table(sce[["scDblFinder.class"]])
    meta_scdblfinder <- sce@colData@listData %>% as.data.frame() %>% 
        dplyr::select(starts_with('scDblFinder'))
    rownames(meta_scdblfinder) <- sce@colData@rownames
    seurat_obj <- AddMetaData(object = seurat_obj, metadata = meta_scdblfinder %>% dplyr::select('scDblFinder.class'))
    seurat_obj <- subset(seurat_obj, scDblFinder.class == 'singlet')

    # Build output files
    sink("${meta.sample_id}_QC_summary.txt")
    cat("-----------------------------------------------------\\n")
    cat("  QC Summary Report for ${meta.sample_id}\\n")
    cat("-----------------------------------------------------\\n\\n\\n")
    cat("Raw Input Cell Numbers: ", ncells_raw, "\\n\\n")
    cat("nFeature_RNA Summary: \\n")
    cat(paste(capture.output(print(feature_summary)), collapse = "\\n"), "\\n\\n")
    cat("nFeature Median Absolute Deviation: ", MAD_nFeature, "\\n\\n")
    cat("nCount_RNA Summary: \\n")
    cat(paste(capture.output(print(count_summary)), collapse = "\\n"), "\\n\\n")
    cat("Percent Mitochondrial Summary: \\n")
    cat(paste(capture.output(print(mt_summary)), collapse = "\\n"), "\\n\\n")
    cat("Post Feature Filtering Cell Numbers: ", ncells_feature_filt, "\\n\\n")
    cat("Doublets Summary: \\n")
    cat(paste(capture.output(print(dbl_numbers)), collapse = "\\n"), "\\n\\n")
    cat("\\nSample Metadata:\\n")
    cat(names(seurat_obj@meta.data))
    cat("\\n\\n-----------------------------------------------------\\n")
    cat("Preliminary processing filters cells on nFeature_RNA +/- 3 MAD, <5% Mitochondrial reads, and removes identified doublets.\\n")
    cat("Seurat Object ${meta.sample_id}_seurat.rds is ready for downstream merging, normalization, and clustering.\\n")
    sink()

    # Write final 
    saveRDS(seurat_obj, file = "${meta.sample_id}_seurat.rds")
    """
}