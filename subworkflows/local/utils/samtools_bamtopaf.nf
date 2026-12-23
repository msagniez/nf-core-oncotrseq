// Convert the alignments of a BAM to PAF, with the chromosomes renamed to RefSeq
// (chr1 -> NC_000001.11), as needed by FUSILLI.
// All alignments of a read are kept (primary, supplementary and secondary): fusions are
// found from reads aligned to several genes. Contigs other than the chromosomes are kept
// under their own name, and ignored by FUSILLI.
// A chromosome is only renamed if it has the length it has in GRCh38: RefSeq names hold the
// version of the assembly, and genes would be searched at the wrong position in any other.
process SAMTOOLS_BAMTOPAF {
    container 'ghcr.io/chusj-pigu/samtools:b195aca24376fa3482000f5bcdc804ac36d9da0b'

    label "process_low_cpu"                 // Label for mpgi drac cpu alloc
    label "process_low_memory"              // Label for mpgi drac memory alloc
    label "process_medium_low_time"         // Label for mpgi drac time alloc

    tag "$meta.id"

    input:
    tuple val(meta),
        path(in_bam)
    path chromosomes                        // chromosome, RefSeq name, length (tab-separated)

    output:
    // status: ok, not_grch38 (no chromosome of GRCh38 in the BAM) or
    // no_split_reads (no read has more than one alignment: no fusion can be found)
    tuple val(meta),
        path("*.paf"),
        env('STATUS'),
        emit: paf
    path "versions.yml",
        emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def threads = task.cpus
    """
    set -o pipefail

    samtools view -h -F 4 -@ ${threads} ${in_bam} \\
        | awk -v paf="${prefix}.paf" '
            BEGIN { FS = OFS = "\\t"; printf "" > paf }

            # Chromosome names: chr1, 1 and NC_000001.11 are accepted
            NR == FNR {
                if (\$0 ~ /^#/) next
                short = \$1; sub(/^chr/, "", short)
                refseq[\$1] = refseq[short] = refseq[\$2] = \$2
                if (\$1 == "chrM") refseq["MT"] = \$2
                expected[\$2] = \$3
                next
            }

            /^@/ && !records {
                if (\$1 != "@SQ") next
                name = ""; len = 0
                for (i = 2; i <= NF; i++) {
                    if (\$i ~ /^SN:/) name = substr(\$i, 4)
                    if (\$i ~ /^LN:/) len = substr(\$i, 4) + 0
                }
                target[name] = name; target_len[name] = len
                if (name in refseq && expected[refseq[name]] == len) {
                    target[name] = refseq[name]
                    # The mitochondrial genome is the same in other assemblies
                    if (name !~ /^(chrM|MT|M|NC_012920.1)\$/) renamed++
                }
                next
            }

            {
                records = 1
                reverse = int(\$2 / 16) % 2
                supplementary = int(\$2 / 2048) % 2
                secondary = int(\$2 / 256) % 2
                if (supplementary || secondary) split_reads++

                # Clips are part of the read, whether soft or hard. Introns (N) are part of the
                # interval on the genome, but not of the alignment block, as in minimap2
                cigar = \$6; clip_start = clip_end = aligned = ins = del = intron = diff = 0; seen = 0
                while (match(cigar, /^[0-9]+[MIDNSHP=X]/)) {
                    n = substr(cigar, 1, RLENGTH - 1) + 0
                    op = substr(cigar, RLENGTH, 1)
                    cigar = substr(cigar, RLENGTH + 1)
                    if (op == "S" || op == "H") { if (seen) clip_end += n; else clip_start += n; continue }
                    seen = 1
                    if (op == "M" || op == "=" || op == "X") aligned += n
                    if (op == "X") diff += n
                    if (op == "I") ins += n
                    if (op == "D") del += n
                    if (op == "N") intron += n
                }
                block = aligned + ins + del
                if (!block) next

                # NM: mismatches + insertions + deletions
                for (i = 12; i <= NF; i++) if (\$i ~ /^NM:i:/) { diff = substr(\$i, 6) - ins - del; break }

                read_len = clip_start + aligned + ins + clip_end
                read_start = reverse ? clip_end : clip_start        # on the original strand of the read
                start = \$4 - 1

                print \$1, read_len, read_start, read_start + aligned + ins, (reverse ? "-" : "+"), \\
                    target[\$3], target_len[\$3], start, start + aligned + del + intron, \\
                    aligned - diff, block, \$5, "tp:A:" (secondary ? "S" : "P") > paf
            }

            END { print (!renamed ? "not_grch38" : !split_reads ? "no_split_reads" : "ok") }
        ' ${chromosomes} - > status.txt

    STATUS=\$(cat status.txt)

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
    END_VERSIONS
    """
}
