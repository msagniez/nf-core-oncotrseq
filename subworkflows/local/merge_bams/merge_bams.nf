/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nf-core/oncotrseq: BAM merging subworkflow (--skip_mapping)
    - Merges the aligned BAM file(s) of each sample into a single BAM
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { SAMTOOLS_MERGE as SAMTOOLS_MERGE_CHUNK } from '../../../modules/local/samtools/main.nf'
include { SAMTOOLS_MERGE as SAMTOOLS_MERGE_FINAL } from '../../../modules/local/samtools/main.nf'
include { SAMTOOLS_UNIQUE_TAGS                  } from '../../../subworkflows/local/utils/samtools_unique_tags.nf'

// samtools merge opens all its inputs at once and fails with "Too many open files"
// above the usual limit of 1024, which a sequencing run folder can exceed. Larger
// sets are therefore merged by chunks of this size first.
def maxBamsPerMerge() { return 200 }

workflow MERGE_BAMS {
    take:
    in_ch       // (meta, biotype, bam or list of bams)

    main:

    ch_bams = in_ch
        .map { meta, biotype, bams -> tuple(meta, biotype, [bams].flatten()) }
        .branch { meta, biotype, bams ->
            large: bams.size() > maxBamsPerMerge()
            small: true
        }

    ch_chunks = ch_bams.large
        .flatMap { meta, biotype, bams ->
            def chunks = bams.collate(maxBamsPerMerge())
            chunks.withIndex().collect { chunk, i ->
                tuple(meta + [merge_chunk: i + 1, merge_chunks: chunks.size()], chunk)
            }
        }

    SAMTOOLS_MERGE_CHUNK(ch_chunks)

    ch_merged_chunks = SAMTOOLS_MERGE_CHUNK.out.bamfile
        .map { meta, bam ->
            def clean_meta = meta.findAll { k, v -> !(k in ['merge_chunk', 'merge_chunks']) }
            tuple(groupKey(clean_meta, meta.merge_chunks), bam)
        }
        .groupTuple()
        .map { key, bams -> tuple(key.target, bams.sort { it.name }) }

    // A single BAM also goes through this step: later steps then only ever handle a
    // file made by the pipeline and can never write over the user's input, which is
    // staged as a link and could have the same name as one of their outputs.
    SAMTOOLS_MERGE_FINAL(
        ch_bams.small
            .map { meta, biotype, bams -> tuple(meta, bams) }
            .mix(ch_merged_chunks)
    )

    // Tags present twice in a record make ontime and oarfish fail
    SAMTOOLS_UNIQUE_TAGS(SAMTOOLS_MERGE_FINAL.out.bamfile)

    // Put biotype back
    ch_merged = SAMTOOLS_UNIQUE_TAGS.out.bamfile
        .map { meta, bam -> tuple(meta.id, meta, bam) }
        .join(in_ch.map { meta, biotype, bams -> tuple(meta.id, biotype) })
        .map { sample_id, meta, bam, biotype -> tuple(meta, biotype, bam) }

    emit:
    bam      = ch_merged        // (meta, biotype, merged bam)
    versions = SAMTOOLS_MERGE_CHUNK.out.versions
                    .mix(SAMTOOLS_MERGE_FINAL.out.versions)
                    .mix(SAMTOOLS_UNIQUE_TAGS.out.versions)
}
