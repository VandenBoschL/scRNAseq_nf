# scRNAseq_nf
A custom pipeline for pre-processing of single cell RNAseq datasets within an HPC environment


This pipeline is built to streamline the alignment and preprocessing of datasets within an HPC which uses Slurm Workload Manager. The intent is to take raw sequencing results and align, filter, and cluster data in a fully hands-off manner so that researchers can focus in on downstream analysis faster, with more standardization of early processing.

At present, this pipeline uses four custom modules, but is intended to be made more flexible depending on the type of assay and input data. This pipeline is in active development. Send any found bugs to the repository owner, please and thank you!

## Prerequisites:
- **Linux/HPC environment** with [SLURM](https://slurm.schedmd.com/) and [Apptainer](https://apptainer.org/) (or Singularity)
- **Conda / Mamba / Miniforge** installed
- **GPU node access** for CellBender
- Access to a 10x Genomics reference transcriptome (e.g., `refdata-gex-GRCm39-2024-A`)

Any deviations will require modifications to config and potentially modules.

## User Guide:
First clone this repository and examine all files given.
```bash
git clone https://github.com/VandenBoschL/scRNAseq_nf.git
cd scRNAseq_nf
```

If this is your first time working with Nextflow, set up a conda environment.

```bash
conda create -n nextflow -c conda-forge -c bioconda nextflow
conda activate nextflow
nextflow -v
```

Before running the pipeline, you must set up an input file with your raw fastq information. An example is provided which can be edited to user specifications. It is formatted as a csv with the following values:

| fastq_path | fastq_id | sample_id | metadata_array |
| ---------- | -------- | --------- | -------------- |
| path_to_fastqs | Fastq_ID | Sample_ID | [key1=value1;key2=value2] |

Where your fastq_id is the ID of a given sample in your path, and your sample_id is the desired sample name, allowing you to assign more descriptive names to samples if necessary. The metadata array will allow you to assign metadata values to each sample in Seurat for downstream analysis. Key values are the name of a metadata column in Seurat, and the value is what will be assigned to that column for a given sample. Multiple metadata key:value pairs are allowed, semicolon delimited.

Once your input_files.csv file is ready, update your nextflow.config file with information to match your system:
- params.input: Your input_files.csv file.
- params.resolution: Any desired change for clustering resolution in Seurat. Defaults to 0.5
- params.genome: Path to your 10x reference transcriptome
- params.cellranger_module: Environment module name for Cellranger on your HPC
- params.hpc_account: Your account information in your HPC.

Check your HPC environment's scheduler requirements. If your setting differ, you may need to modify cluster options for processes in the config file.

It is recommended to run this pipeline in a tmux session or screen to avoid timeouts as this workflow may take some time to run, depending on sample size.

```bash
# Start a new session
tmux new -s scrna_nf

# Activate your conda environment
conda activate nextflow

# Run the pipeline
nextflow run main.nf

# Detach safely: press Ctrl+B, release, then press D
```

If you detach or get disconnected:
```bash
tmux a -t scrna_nf
```

If your job fails or times out, fix the issue or reach out to your friendly neighborhood bioinformatician, and re-run with -resume to skip already completed steps:
```bash
nextflow run main.nf -resume
```

## Modules:

### Cellranger
Run cellranger count on raw fastq.gz files. Emit raw h5, web summary, bam file, and filtered matrix. 

### Cellbender
Take raw h5 from cellranger to run cellbender remove-background. Emit filtered_cb_h5 for next steps in Seurat.

### Seurat Processing
For individual samples, run early processing. This module generates Seurat objects, adds custom metadata values, and filters on nFeatures (+/- 3 MAD), mitochondrial reads, and doublets identified via scDblFinder. Emit Seurat object RDS, QC summary.

### Seurat Combine
As many experiments combine multiple conditions for comparative analysis, this final module combines samples (or continues processing if a single sample is input) and follows a standard process for clustering the dataset. Number of PC dimensions is calculated from thresholds of explained variance and cumulative variance explained, with a clamp to ensure ndims sits between 10 and 30 PCs. Emit combined and clustered Seurat object RDS, combined UMAP, UMAP split by sample, xlsx of top 50 genes per cluster for downstream cluster identification.

## Outputs:
Results will be saved to the `results/` directory by default:
- `results/cellranger/`
    - **Cell Ranger:** `<sample_id>/outs/raw_feature_bc_matrix.h5`, `<sample_id>/outs/filtered_feature_bc_matrix/`, `<sample_id>/outs/possorted_genome_bam.bam`, `<sample_id>/outs/web_summary.html`
    - **CellBender:** `<sample_id>_filtered.h5` (ambient-RNA-filtered matrix for downstream use), `<sample_id>_report.html`
- `results/seurat/`
    - Per-sample QC summary (`.txt`)
    - Per-sample unclustered Seurat RDS files
    - Combined clustered Seurat RDS file
    - Combined and split-by-sample clustered UMAP plots
    - Top 50 marker genes per cluster (`.xlsx`)

From the output combined clustered Seurat RDS, you will be able to continue with cluster identification and differential expression analyses utilizing metadata categories and sample IDs alongside other bespoke analysis pipelines as needed.
