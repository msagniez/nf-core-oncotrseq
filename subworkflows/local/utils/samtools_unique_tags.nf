// Keep only the first copy of any SAM tag present more than once in a record.
// Dorado writes ts:i (trimmed samples) and minimap2 writes ts:A (transcript strand):
// when the tags of the reads are carried over to the alignments (minimap2 -y, dorado
// aligner), spliced records hold both. ontime and oarfish refuse such records
// ("invalid data"). minimap2 writes its own tags first, so ts:A is the one kept.
process SAMTOOLS_UNIQUE_TAGS {
    container 'ghcr.io/chusj-pigu/samtools:b195aca24376fa3482000f5bcdc804ac36d9da0b'

    label "process_medium_cpu"              // Label for mpgi drac memory alloc
    label "process_medium_memory"           // Label for mpgi drac memory alloc
    label "process_medium_low_time"         // Label for mpgi drac time alloc

    tag "$meta.id"

    input:
    tuple val(meta),
        path(in_bam)

    output:
    tuple val(meta),
        path("*.unique_tags.bam"),
        emit: bamfile
    path "versions.yml",
        emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def threads = task.cpus
    """
    set -o pipefail

    samtools view -h --no-PG -@ ${threads} ${in_bam} \\
        | awk '
            BEGIN { FS = OFS = "\\t" }
            /^@/ { print; next }
            {
                split("", seen); repeated = 0
                for (i = 12; i <= NF; i++) {
                    tag = substr(\$i, 1, 2)
                    if (tag in seen) { repeated = 1; break }
                    seen[tag] = 1
                }
                if (!repeated) { print; next }

                split("", seen); record = \$1
                for (i = 2; i <= NF; i++) {
                    if (i > 11) {
                        tag = substr(\$i, 1, 2)
                        if (tag in seen) continue
                        seen[tag] = 1
                    }
                    record = record OFS \$i
                }
                print record
            }' \\
        | samtools view -b --no-PG -@ ${threads} -o ${prefix}.unique_tags.bam -

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
    END_VERSIONS
    """
}
