#!/usr/bin/env nextflow

/*
* Run cellbender on raw feature bc matrix h5 file
* cellranger_count outs preserves metadata pairing, link with channels in main
*/

process cellbender {
    tag "${meta.sample_id}"
    
    input:
    tuple val(meta), path(raw_h5)

    output:
    tuple val(meta), path("${meta.sample_id}_filtered.h5"), emit: filtered_cb_h5
    path("${meta.sample_id}_report.html"), emit: cb_report

    script:
    """
    cellbender remove-background --cuda \\
        --input ${raw_h5} \\
        --output ${meta.sample_id}.h5 \\
        --fpr 0.01 \\
        --epochs 150 
    """
}