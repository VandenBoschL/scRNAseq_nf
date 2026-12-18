#!/usr/bin/env nextflow
/*
 * scRNA-seq processing pipeline (Cell Ranger -> CellBender -> Seurat 5)
 * Author: Leah VandenBosch
 */


// Modules Utilized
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
  def sep_char = params.input.toString().toLowerCase().endsWith('.csv')? ',' : '\t'
  def required_cols = ['sample_id', 'fastq_id', 'fastq_path', 'metadata_array']
  def header_ok = false
  def seen_samples  = [] as Set

  // Handle inputs in input_files.csv
  inputs_ch = channel.fromPath(params.input, checkIfExists: true) // with protections against null lines/values
                  .splitCsv(header: true, sep: sep_char, strip: true)
                  .map { line ->
                    if (!header_ok) {
                      def missing = required_cols.findAll { !line.containsKey(it) }
                      if (missing) {
                        error """
                        Invalid input file format in '${params.input}'.
                        Missing required columns: ${missing.join(', ')}
                        Found columns: ${line.keySet().join(', ')}
                        Expected header: ${required_cols.join(sep_char == ',' ? ',' : '\\t')}
                        Tip: If using a .tsv, check for real TAB characters with: cat -A ${params.input}
                        """.stripIndent()
                      }
                      header_ok = true
                    }
                    return line
                  }
                  .filter { line -> 
                    line != null &&
                    line.sample_id?.toString()?.trim() &&
                    line.fastq_path?.toString()?.trim()
                  }
                  .map { line ->
                    def sample_id = line.sample_id.toString().trim()
                    if (!seen_samples.add(sample_id)) {
                      error "Duplicate sample_id '${sample_id}' found in '${params.input}'. Every row must have a unique sample_id."
                    }
                    def raw_meta = line.metadata_array?.toString()?.trim()
                    def meta_map = [:]
                    if (raw_meta && raw_meta != '[]') { // skip blanks
                      meta_map = raw_meta
                        .replaceAll(/\[|\]/, '') // remove brackets, which were there for ease of readability
                        .split(';')
                        .findAll { it?.trim() }
                        .collectEntries { entry ->
                          def parts = entry.split('=', 2)
                          def k = parts[0]?.trim()
                          def v = parts.size() > 1 ? parts[1]?.trim() : ''
                          k ? [(k): v] : [:]
                          }
                    }
                    def meta = [
                        sample_id: sample_id,
                        fastq_id : (line.fastq_id ?: line.sample_id).toString().trim(),
                        metadata : meta_map
                    ]
                    def fastq_dir = file(line.fastq_path.toString().trim(), checkIfExists: true)
                    tuple(meta, fastq_dir) 
                  }
                  .ifEmpty {
                    error " No valid sample rows found in '${params.input}'. Check that the file is non-empty and uses the header: ${required_cols.join(sep_char == ',' ? ',' : '\\t')}"
                  }

  // Run modules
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
    cb_report = cellbender.out.cb_report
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
  cp_report {
    path 'cellranger'
    mode 'copy'
  }
  single_seurat {
    path 'seurat'
    mode 'symlink' // Temp file not to take up extra disk space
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

