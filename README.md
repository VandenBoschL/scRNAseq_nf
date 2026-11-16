# scRNAseq_nf
A custom pipeline for pre-processing of single cell RNAseq datasets within an HPC environment


This pipeline is built to streamline the alignment and preprocessing of datasets within an HPC which uses Slurm Workload Manager. The intent is to take raw sequencing results and align, filter, and cluster data in a fully hands-off manner so that researchers can focus in on downstream analysis faster, with more standardization of early processing.

At present, this pipeline uses four custom modules, but is intended to be made more flexible depending on the type of assay and input data. This pipeline is actively being built and is not yet ready for release.

## Modules:

### Cellranger
Run cellranger count on raw fastq.gz files. Emit raw h5, web summary, bam file, and filtered matrix. 
Consider emitting filtered h5 for more plug and play capabilities.

### Cellbender
Take raw h5 from cellranger to run cellbender remove-background. Emit filtered_cb_h5 for next steps in Seurat.

### Seurat Processing
For individual samples, run early processing. This module generates Seurat objects, adds custom metadata values, and filters on nFeatures (+/- 3 MAD), mitochondrial reads, and doublets identified via scDblFinder. Emit Seurat object RDS, QC summary.

### Seurat Combine
As many experiments combine multiple conditions for comparative analysis, this final module combines samples (or continues processing if a single sample is input) and follows a standard process for clustering the dataset. Number of PC dimensions is calculated from thresholds of explained variance and cumulative variance explained, with a clamp to ensure ndims sits between 10 and 30 PCs. Emit combined and clustered Seurat object RDS, combined UMAP, UMAP split by sample, xlsx of top 50 genes per cluster for downstream cluster identification.
