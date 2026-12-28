// List the gene fusions of the Mitelman database (CC BY 4.0), from the archive downloaded by Nextflow
// https://mitelmandatabase.isb-cgc.org
// The archive is updated every quarter at the same address: the list is kept in --reference_cache_dir,
// so that all the runs use the same version until it is deleted. Not kept if --mitelman_db is given
process MITELMAN_FUSIONS {
    tag "${archive.name}"

    // Only needs python
    container "ghcr.io/msagniez/modules-containers/agfusion:latest"

    storeDir params.mitelman_db ? null : "${params.reference_cache_dir}/mitelman"

    label "process_single_cpu"              // Label for mpgi drac cpu alloc
    label "process_low_memory"              // Label for mpgi drac memory alloc
    label "process_low_time"                // Label for mpgi drac time alloc

    input:
    path archive

    output:
    path "mitelman_fusions.tsv", emit: fusions

    script:
    """
    mitelman_fusions.py ${archive} fusions.tmp
    mv fusions.tmp mitelman_fusions.tsv
    """
}
