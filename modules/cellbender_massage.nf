#!/usr/bin/env nextflow

/*
* Fixing the cellbender filtered matrix file for Seurat consumption
* continued preserved metadata pairing
* On further review, this will not be necessary for Seurat 5
* Preserving this module for just in case usage with Seurat 4
*/

process cellbender_massage {
    input:
    tuple val(meta), path(filtered_cb_h5)

    output:
    tuple val(meta), path("${meta.sample_id}_filtered_seurat.h5"), emit: massaged_cb_h5

    script:
    """
    ptrepack --complevel 5 -o --overwrite-nodes ${filtered_cb_h5}:/matrix ${meta.sample_id}_filtered_seurat.h5:/matrix
    """
}