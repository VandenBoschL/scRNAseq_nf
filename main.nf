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
  seed: Integer
}

workflow {
  main:
  inputs_ch = channel.fromPath(params.input, checkIfExists: true) // with protections against null lines/values
                  .splitCsv(header: true, sep: ',', strip: true)
                  .filter { line -> 
                    line != null &&
                    line.sample_id?.trim() &&
                    line.fastq_path?.trim()
                  }
                  .map { line -> 
                    def raw_meta = line.metadata_array?.trim()
                    def meta_map = [:]
                    if (raw_meta && raw_meta != '[]') { // skip blanks
                      meta_map = raw_meta
                        .replaceAll(/\[|\]/, '') // remove brackets, which were there for ease of readability
                        .split(';')
                        .findAll { it?.trim() }
                        .collectEntries { entry ->
                          def parts = entry.split('=', 2)*.trim()
                          if (parts.size() == 2 && parts[0]) {
                            [(parts[0]): parts[1]]
                          } else {
                            [:]
                          }
                          }
                    }
                    def meta = [
                        sample_id: line.sample_id?.trim(),
                        fastq_id: line.fastq_id?.trim(),
                        metadata: meta_map
                    ]
                    def fastq_dir = file(line.fastq_path, checkIfExists: true)
                    tuple(meta, fastq_dir) 
                  }

  cellranger_count(inputs_ch, params.genome)
  cellbender(cellranger_count.out.raw_h5) // remove background noise from cellranger run
  seurat_process(cellbender.out.filtered_cb_h5, params.seed) // Preliminary cell filtering and QC
  seurat_combine(seurat_process.out.single_seurat.collect(), params.resolution, params.seed)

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

