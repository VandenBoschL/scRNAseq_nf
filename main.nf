#!/usr/bin/env nextflow

include { cellranger_count } from './modules/cellranger.nf'
include { cellbender } from './modules/cellbender.nf'
include { seurat_process } from './modules/seurat_process.nf'
include { seurat_combine } from './modules/seurat_combine.nf'

// Pipeline Parameters
params{
  input: Path
  resolution: Float
  genome: Path
}

workflow {
  main:
  inputs_ch = channel.fromPath(params.input, checkIfExists: true)
                  .splitCsv(header: true, sep: '\t', strip: true)
                  .filter { line -> line.sample_id && line.fastq_path } // skip blank lines
                  .map { line -> 
                    def raw_meta = line.metadata_array?.trim()
                    def meta_map = (raw_meta && raw_meta != '[]') // to clean up the metadata column
                        ? raw_meta
                          .replaceAll(/\[|\]/, '') // remove brackets, which were there for ease of readability
                          .split(',')
                          .collectEntries { entry ->
                            def (k, v) = entry.split('=')*.trim() //create key value pairs
                           [(k): v]
                          }
                        : [:]
                    def meta = [
                        sample_id: line.sample_id,
                        fastq_id: line.fastq_id,
                        metadata: meta_map
                    ]
                    def fastq_dir = file(line.fastq_path, checkIfExists: true)
                    tuple(meta, fastq_dir) 
                  }

  cellranger_count(inputs_ch, params.genome)
  cellbender(cellranger_count.out.raw_h5) // remove background noise from cellranger run
  seurat_process(cellbender.out.filtered_cb_h5) // Preliminary cell filtering and QC
  seurat_combine(seurat_process.out.single_seurat.collect(), params.resolution)

  publish:
    raw_h5 = cellranger_count.out.raw_h5
    web_summary = cellranger_count.out.web_summary
    bam = cellranger_count.out.bam
    filtered_matrix = cellranger_count.out.filtered_matrix
    filtered_cb_h5 = cellbender.out.filtered_cb_h5
    single_seurat = seurat_process.out.single_seurat
    single_qc = seurat_process.out.single_qc
    combined_seurat = seurat_combine.out.combined_seurat
    combined_umap = seurat_combine.out.combined_umap
    split_umap = seurat_combine.out.split_umap
    top_genes = seurat_combine.out.top_genes
}

output {
  raw_h5 {
    path 'cellranger'
    mode 'copy'
  }
  web_summary {
    path 'cellranger'
    mode 'copy'
  }
  bam {
    path 'cellranger'
    mode 'copy'
  }
  filtered_matrix {
    path 'cellranger'
    mode 'copy'
  }
  filtered_cb_h5 {
    path 'cellranger'
    mode 'copy'
  }
  single_seurat {
    path 'seurat'
    mode 'symlink' // Temp file not to take up extra disc space
  }
  single_qc {
    path 'seurat'
    mode 'copy'
  }
  combined_seurat {
    path 'seurat'
    mode 'copy'
  }
  combined_umap{
    path 'seurat'
    mode 'copy'
  }
  split_umap{
    path 'seurat'
    mode 'copy'
  }
  top_genes{
    path 'seurat'
    mode 'copy'
  }
}

