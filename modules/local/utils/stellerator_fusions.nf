// Fusions of Stellerator in the format of the other fusion tools: 5' gene first, reads of both strands
// counted together, and breakpoints moved to the exon boundaries (see bin/stellerator_fusions.py)
process STELLERATOR_FUSIONS {
    tag "${meta.id}"

    // Only needs python
    container "ghcr.io/msagniez/modules-containers/agfusion:latest"

    label "process_single_cpu"              // Label for mpgi drac cpu alloc
    label "process_low_memory"              // Label for mpgi drac memory alloc
    label "process_low_time"                // Label for mpgi drac time alloc

    input:
    // tsv: supporting reads, output of Stellerator. gtf: annotation of the same genome, .gz or not
    tuple val(meta), path(tsv), path(gtf)
    // List of fusions given to Stellerator
    path fusion_list

    output:
    // Only a header if no fusion
    tuple val(meta), path("${prefix}_stellerator_oriented.tsv"), emit: oriented
    path "versions.yml",                                         emit: versions

    script:
    def args = task.ext.args ?: ''          // e.g. '--max-shift 10'
    prefix   = task.ext.prefix ?: "${meta.id}"
    """
    stellerator_fusions.py --tsv ${tsv} --loci ${fusion_list} --gtf ${gtf} --out ${prefix}_stellerator_oriented.tsv ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //')
    END_VERSIONS
    """
}
