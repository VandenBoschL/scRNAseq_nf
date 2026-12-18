#!/usr/bin/env nextflow

/*
* Run cellranger on input files
* Define channels in main.nf
*/

process cellranger_count {
  tag "${meta.sample_id}"
  input:
    tuple val(meta), path(fastq_dir)
    path genome

  output:
    // Raw h5 for cellbender
    tuple val(meta), path("${meta.sample_id}/outs/raw_feature_bc_matrix.h5"), emit: raw_h5
    // Web summary for user review
    path("${meta.sample_id}/outs/web_summary.html"), emit: web_summary
    // Bam file for optional downstream analysis
    path("${meta.sample_id}/outs/possorted_genome_bam.bam*"), emit: bam
    // Filtered Matrix for optional Seurat analysis without cellbender
    tuple val(meta), path("${meta.sample_id}/outs/filtered_feature_bc_matrix/"), emit: filtered_matrix

  script:
  """
  cellranger count --id=${meta.sample_id} \\
    --localcores=${task.cpus} \\
    --create-bam=true \\
    --fastqs=${fastq_dir} \\
    --sample=${meta.fastq_id} \\
    --transcriptome=${genome}
  """
}


  