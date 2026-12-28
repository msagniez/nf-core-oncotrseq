// Unpack the JAFFA reference files of a genome, downloaded by Nextflow from the archive published by
// the authors of JAFFA. Only run once per genome: they are kept in --reference_cache_dir.
// The '.small' archives hold everything JAFFAL needs. JAFFA also checks that the bowtie2 indexes
// exist, but only its short-read modes use them: these files are placeholders here, so this
// directory can't be used with those modes.
process JAFFAL_REFERENCES {
    tag "$genome"

    container "${params.jaffal_container}"
    // The entrypoint of the image is bpipe. apptainer and singularity ignore it
    containerOptions { workflow.containerEngine in ['docker', 'podman'] ? "--entrypoint ''" : '' }

    storeDir "${params.reference_cache_dir}/jaffal_refs"

    label "process_single_cpu"              // Label for mpgi drac cpu alloc
    label "process_low_memory"              // Label for mpgi drac memory alloc
    label "process_low_time"                // Label for mpgi drac time alloc

    input:
    tuple val(genome), val(annotation), val(md5), path(archive, stageAs: 'archive.tar.gz')

    output:
    // The second file shows that the references are complete
    tuple val(genome), path("${genome}_${annotation}"), path("${genome}_${annotation}.complete"), emit: references

    script:
    def name = "${genome}_${annotation}"
    """
    if ! echo "${md5}  archive.tar.gz" | md5sum -c -; then
        echo "ERROR: the download of the JAFFA reference files of ${genome} is incomplete or has changed" >&2
        exit 1
    fi

    mkdir ${name}
    tar -xzf archive.tar.gz --no-same-owner -C ${name}
    for f in ${genome}.fa ${name}.fa ${name}.tab ${name}.bed; do
        [ -s ${name}/\$f ] || { echo "ERROR: \$f is missing in the JAFFA reference files" >&2; exit 1; }
    done
    for index in ${name} Masked_${genome}; do
        echo "Placeholder: not used by JAFFAL" > ${name}/\$index.1.bt2
    done

    echo "${md5}" > ${name}.complete
    """
}
