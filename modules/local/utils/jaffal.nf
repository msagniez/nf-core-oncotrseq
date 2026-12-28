// Fusion detection from long reads with JAFFAL (https://github.com/Oshlack/JAFFA).
// The published container is used as it is: everything specific to this workflow is here and in
// conf/modules.config. No bind is needed: the references and the script are Nextflow inputs, and
// their location is given to JAFFAL with bpipe parameters (-p), which have priority over the
// values set in its scripts (/ref for the references, folder of the script for the code).
process JAFFAL {
    tag "$meta.id"

    // A tag of docker.io/davidsongroup/jaffa, or a local .sif file
    container "${params.jaffal_container}"
    // The entrypoint of the image is bpipe. apptainer and singularity ignore it
    containerOptions { workflow.containerEngine in ['docker', 'podman'] ? "--entrypoint ''" : '' }

    label "process_medium_low_cpu"          // Label for mpgi drac cpu alloc
    label "process_medium_memory"           // Label for mpgi drac memory alloc. Aligning to the whole genome takes 20 GB
    label "process_medium_high_time"        // Label for mpgi drac time alloc

    input:
    // One or several fastq files, compressed or not, or a directory of fastq files
    // references: JAFFA reference files, i.e. <genome>.fa, <genome>_<annotation>.{fa,tab,bed} and
    // bowtie2 indexes. genome and annotation: null to use the values set in the JAFFA scripts
    tuple val(meta), path(reads, stageAs: 'reads/*'),
        val(genome), val(annotation), path(references, stageAs: 'jaffal_refs')
    // Script used instead of the JAFFAL.groovy of the container. Give [] to use the latter
    path custom_script, stageAs: 'custom/*'

    output:
    tuple val(meta), path("*_jaffal.csv"),   emit: fusions      // only a header if no fusion
    tuple val(meta), path("*_jaffal.fasta"), emit: sequences    // sequences of the breakpoints
    path "versions.yml",                     emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''        // e.g. '-p annotation=genCode22'
    def prefix = task.ext.prefix ?: "${meta.id}"
    def names  = [genome ? "-p genome=${genome}" : '', annotation ? "-p annotation=${annotation}" : ''].join(' ')
    def script = custom_script ?: '/JAFFA/JAFFAL.groovy'
    """
    # JAFFAL needs one .gz file per sample. Same files as those mapped by the workflow:
    # sub-directories are not read
    find -L reads -maxdepth 2 -type f \\( -name '*.fastq' -o -name '*.fastq.gz' -o -name '*.fq' -o -name '*.fq.gz' \\) \\
        | sort > reads.txt
    if [ ! -s reads.txt ]; then
        echo "ERROR: no fastq file found for ${prefix}" >&2
        exit 1
    fi
    if [ \$(wc -l < reads.txt) -eq 1 ] && grep -q '\\.gz\$' reads.txt; then
        ln -s "\$(cat reads.txt)" ${prefix}.fastq.gz
    else
        tr '\\n' '\\0' < reads.txt | xargs -0 zcat -f | gzip -1 > ${prefix}.fastq.gz
    fi

    # bpipe writes in the home directory, which may not be writable in the container
    export HOME="\$PWD"

    /JAFFA/tools/bin/bpipe run \\
        -n ${task.cpus} \\
        -p codeBase=/JAFFA \\
        -p refBase="\$PWD/jaffal_refs" \\
        ${names} \\
        ${args} \\
        ${script} \\
        ${prefix}.fastq.gz \\
        || failed=1

    # JAFFA 2.5 fails when it compiles the results of a sample without any fusion. This is not an
    # error if the previous steps have finished (3gene_summary is written by the last of them)
    # and the list of fusions is empty
    if [ -n "\${failed:-}" ]; then
        results=${prefix}.fastq/${prefix}.fastq
        if [ -f \$results.3gene_summary ] && [ -f \$results.summary ] && [ \$(wc -l < \$results.summary) -le 1 ]; then
            echo "JAFFAL found no fusion for ${prefix}"
            echo 'sample,fusion genes,chrom1,base1,strand1,chrom2,base2,strand2,gap (kb),spanning pairs,spanning reads,inframe,aligns,rearrangement,contig,contig break,classification,geneCounts1,geneCounts2,known mitelman,known cosmic,cosmic tier,gtex samples' > jaffa_results.csv
            : > jaffa_results.fasta
        else
            exit 1
        fi
    fi

    mv jaffa_results.csv ${prefix}_jaffal.csv
    mv jaffa_results.fasta ${prefix}_jaffal.fasta

    # Copies of all the reads and their alignments, not used afterwards
    rm -f ${prefix}.fastq.gz ${prefix}.fastq/*.fasta ${prefix}.fastq/*.paf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        jaffa: \$(sed -n 's/^VERSION *= *"\\(.*\\)".*/\\1/p' /JAFFA/JAFFA_stages.groovy)
    END_VERSIONS
    """
}
