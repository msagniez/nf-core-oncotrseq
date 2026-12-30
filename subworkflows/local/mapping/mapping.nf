/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nf-core/oncotrseq: Mapping Subworkflow
    - Handles mapping of reads to reference using minimap2 and downstream processing
    - With --downsamp, only aligns the longest timepoint: the alignments of the others are taken from it
    - With --skip_mapping, takes aligned BAMs and only runs the downstream processing
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { MINIMAP2_ALIGN as MINIMAP2_ALIGN_CDNA  } from '../../../modules/local/minimap2/main.nf'                   // minimap2 alignment for cDNA
include { MINIMAP2_ALIGN as MINIMAP2_ALIGN_DRNA  } from '../../../modules/local/minimap2/main.nf'                   // minimap2 alignment for dRNA
include { SAMTOOLS_TOBAM                         } from '../../../modules/local/samtools/main.nf'                   // Convert SAM to BAM
include { SAMTOOLS_UNIQUE_TAGS                   } from '../../../subworkflows/local/utils/samtools_unique_tags.nf'  // Remove repeated tags
include { ONTIME_RANGE_FILTER as ONTIME_RANGE_FILTER_ALIGNED } from '../../../modules/local/ontime/main.nf'         // Alignments of a timepoint
include { SAMTOOLS_SORT                          } from '../../../modules/local/samtools/main.nf'                   // Sort BAM
include { SAMTOOLS_COLLATE                       } from '../../../subworkflows/local/utils/samtools_collate.nf'     // Collate BAM
include { SAMTOOLS_MERGE as SAMTOOLS_MERGE_CHUNK } from '../../../modules/local/samtools/main.nf'                   // Merge BAMs
include { SAMTOOLS_MERGE as SAMTOOLS_MERGE_FINAL } from '../../../modules/local/samtools/main.nf'                   // Merge BAMs
include { SAMTOOLS_INDEX as SAMTOOLS_INDEX_FULL  } from '../../../modules/local/samtools/main.nf'                   // Index BAM
include { SAMTOOLS_TOFASTQ                       } from '../../../modules/local/samtools/main.nf'
include { CRAMINO_STATS                          } from '../../../modules/local/cramino/main.nf'
include { SEQKIT_STATS                           } from '../../../modules/local/seqkit/main.nf'                     // Coverage stats
include { QUARTO_TABLE_COLNAMES as QUARTO_TABLE1 } from '../../../modules/local/quarto/main.nf'
include { QUARTO_SECTION                         } from '../../../modules/local/quarto/main.nf'
include { paramsSummaryMap                       } from 'plugin/nf-schema'                                          // Parameter summary
include { paramsSummaryMultiqc                   } from '../../../subworkflows/nf-core/utils_nfcore_pipeline'       // MultiQC summary
include { softwareVersionsToYAML                 } from '../../../subworkflows/nf-core/utils_nfcore_pipeline'       // Version reporting
include { skipMapping                            } from '../../../subworkflows/local/utils_nfcore_oncotrseq_pipeline' // True with --skip_mapping
include { parseDownsampParam                     } from '../../../subworkflows/local/utils_nfcore_oncotrseq_pipeline' // Timepoints of --downsamp
include { timepointRank                          } from '../../../subworkflows/local/utils_nfcore_oncotrseq_pipeline' // Order of the timepoints
include { methodsDescriptionText                 } from '../../../subworkflows/local/utils_nfcore_oncotrseq_pipeline' // Methods for MultiQC

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    MAIN MAPPING WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow MAPPING {
    take:
    in_ch
    ref


    main:
    ch_versions = Channel.empty()

    ch_ref = ref
        .map { meta, ref_name, ref_fasta, _ref_fai ->
            tuple(meta, ref_name, ref_fasta) }

    ch_ref_keyed = ch_ref.map { meta, ref_name, ref_fasta -> tuple(meta.id, ref_name, ref_fasta) }

    if (skipMapping()) {

        // --skip_mapping: in_ch holds one aligned BAM per sample (and timepoint), so
        // only the steps after the alignment are run. ref_name is added as below.
        ch_seqkit_out = Channel.empty()
        ch_bam = in_ch
            .map { meta, biotype, bam -> tuple(meta.id, meta, bam) }
            .combine(ch_ref_keyed, by: 0)
            .map { sample_id, meta, bam, ref_name, ref_fasta -> tuple(meta + [ref_name: ref_name], bam) }

    } else {

        SEQKIT_STATS(in_ch.map { meta, biotype, reads -> tuple(meta, reads) })
        ch_seqkit_out = SEQKIT_STATS.out.stats

        // --downsamp: each timepoint holds all the reads of the shorter ones, so only the longest (FULL if
        // asked for) is aligned
        def timepoints = params.downsamp ? parseDownsampParam(params.downsamp) : []
        def longest    = timepoints.max { label, hours -> timepointRank(label) }
        def shorter    = timepoints.findAll { timepoint -> timepoint != longest }

        in_ch
            .filter { meta, biotype, reads -> !longest || meta.timepoint == longest[0] }
            .map { meta, biotype, reads ->
                // One or several FASTQ files: all of them are given to minimap2. A directory of
                // the samplesheet is already replaced by the list of its files (see
                // PIPELINE_INITIALISATION)
                tuple(meta, biotype, reads instanceof List ? reads.flatten() : [reads])
            }
            .set { ch_reads }

        in_ch_keyed  = ch_reads.map { meta, biotype, fastq -> tuple(meta.id, meta, biotype, fastq) }

        ch_mapping_in = in_ch_keyed
            .combine(ch_ref_keyed, by: 0)
            .map { sample_id, meta, biotype, fastq, ref_name, ref_fasta ->
                def meta_ref = meta + [ref_name: ref_name]
                tuple(meta_ref, biotype, fastq, ref_fasta)
        }

        // Fork based on biotype to run different mapping strategies.
        ch_mapping_in
            .branch { meta, biotype, fastq, ref_fasta ->
                drna: biotype == 'drna'
                cdna: true
            }
            .set { ch_branched }

        ch_mapping_drna = ch_branched.drna
        ch_mapping_cdna = ch_branched.cdna

        // Run minimap2 alignment
        MINIMAP2_ALIGN_CDNA(ch_mapping_cdna.map { meta, biotype, fastq, ref_fasta -> tuple(meta, fastq, ref_fasta) })
        MINIMAP2_ALIGN_DRNA(ch_mapping_drna.map { meta, biotype, fastq, ref_fasta -> tuple(meta, fastq, ref_fasta) })

        //Merge channels back together
        ch_mapping_out = Channel.empty()
        ch_mapping_out = MINIMAP2_ALIGN_CDNA.out.sam
            .mix(MINIMAP2_ALIGN_DRNA.out.sam)

        // Convert SAM to BAM
        SAMTOOLS_TOBAM(ch_mapping_out)

        // Tags copied from the fastq headers (-y) can repeat those of minimap2, which
        // makes ontime and oarfish fail
        SAMTOOLS_UNIQUE_TAGS(SAMTOOLS_TOBAM.out.bamfile)
        ch_aligned = SAMTOOLS_UNIQUE_TAGS.out.bamfile

        // Alignments of the other timepoints, from the start time of the reads (st tag, copied from the fastq
        // headers by -y). ontime reads the file from start to end and needs no index, hence the empty list
        ONTIME_RANGE_FILTER_ALIGNED(
            ch_aligned
                .combine(Channel.fromList(shorter))
                .map { meta, bam, label, hours -> tuple(meta + [timepoint: label], bam, [], 0, hours) }
        )
        ch_bam = ch_aligned.mix(ONTIME_RANGE_FILTER_ALIGNED.out.bam)

        ch_versions = MINIMAP2_ALIGN_CDNA.out.versions
            .mix(MINIMAP2_ALIGN_DRNA.out.versions)
            .mix(SAMTOOLS_TOBAM.out.versions)
            .mix(SAMTOOLS_UNIQUE_TAGS.out.versions)
            .mix(ONTIME_RANGE_FILTER_ALIGNED.out.versions)
    }

    // Sort and index BAM
    SAMTOOLS_SORT(ch_bam)
    SAMTOOLS_INDEX_FULL(SAMTOOLS_SORT.out.sortedbam)

    bam_ch = SAMTOOLS_INDEX_FULL.out.bamfile_index

    // Compute coverage stats
    CRAMINO_STATS(bam_ch)

    // Collate bam for downstream oarfish processing
    SAMTOOLS_COLLATE(ch_bam)


    /*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    TABLE INPUT
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

    // Get only necessary lines from cramino summary

    def desired_stats = [
    'Number of alignments',
    '% from total alignments',
    'Yield [Gb]',
    'Mean coverage',
    'N50',
    'Mean length',
    'Mean identity'
    ]

    ch_cramino_parsed = CRAMINO_STATS.out.stats
        .map { meta, table ->
            def stats = table.readLines()
                .findAll { it.contains('\t') }
                .collectEntries { line ->
                    def parts = line.split('\t', 2)
                    [(parts[0]): parts[1]]
                }
            tuple(meta, stats)
        }

    ch_mean_coverage = ch_cramino_parsed
        .map { meta, stats -> tuple(meta, stats['Mean coverage'] ?: 'NA') }

    // One table per sample, with all its timepoints
    ch_cramino_summary = ch_cramino_parsed
        .map { meta, stats ->
            def sample  = meta.timepoint ? "${meta.id}_${meta.timepoint}" : meta.id
            def refname = meta.ref_name.toString().replaceAll(/\.(fa|fasta)(\.gz)?$/, '')
            def row = ([sample, refname] + desired_stats.collect { stats[it] ?: 'NA' }).join('\t')
            tuple(meta.id.toString(), [timepointRank(meta.timepoint), row])
        }
        .groupTuple()
        .collectFile { sample_id, rows ->
            def sorted = rows.toSorted { x, y -> x[0] <=> y[0] ?: x[1] <=> y[1] }
            [ "${sample_id}_mapping_stats.tsv", sorted.collect { it[1] }.join('\n') + '\n' ]
        }

    ch_quarto_table = ch_cramino_summary
        .map { table ->
            def sample_id = table.name.replace('_mapping_stats.tsv', '')
            tuple(id: sample_id, table)
        }
        .map { meta, table ->
            def caption   = "Summary mapping stats for ${meta.id} on BAM files"
            def col_names = "Sample, Ref, # Alignments, % from total alignments, Yield [Gb], Mean Coverage, N50, Mean length, Mean identity"
            def section   = "Mapping_QC"
            def process   = "mapping-qc-${meta.id}"
            tuple(meta, table, caption, col_names, section, process)
        }
    

    QUARTO_TABLE1(
        ch_quarto_table
        )

    ch_section_inputs = QUARTO_TABLE1.out.quarto_table


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    QUARTO_SECTION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

    ch_section_description = channel.of("Summary Statistics for BAM files")

    ch_section_inputs = ch_section_inputs
        .groupTuple()
        .map { id, section, filePaths ->
            [id, section[0], filePaths]
        }.combine(ch_section_description)

    QUARTO_SECTION(
        ch_section_inputs
    )

    ch_section = QUARTO_SECTION.out.quarto_section

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    COLLECT VERSIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
    // Alignment versions are already in ch_versions, unless --skip_mapping
    ch_versions = ch_versions
        .mix(SAMTOOLS_SORT.out.versions)
        .mix(SAMTOOLS_COLLATE.out.versions)
        .mix(SAMTOOLS_INDEX_FULL.out.versions)
        .mix(CRAMINO_STATS.out.versions)
        .mix(QUARTO_TABLE1.out.versions)
        .mix(QUARTO_SECTION.out.versions)


    emit:
    sortedbam      = bam_ch                             // Final sorted BAM with index
    collatedbam    = SAMTOOLS_COLLATE.out.collatedbam   // Collated BAM
    coverage       = CRAMINO_STATS.out.stats            // Coverage stats
    seqkit         = ch_seqkit_out                      // Input fastq stats (empty with --skip_mapping)
    section        = QUARTO_SECTION.out.quarto_section  // Quarto section for mapping stats
    versions       = ch_versions                        // All tool versions
}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/