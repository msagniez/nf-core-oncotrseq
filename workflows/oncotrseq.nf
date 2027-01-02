/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { softwareVersionsToYAML    } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText    } from '../subworkflows/local/utils_nfcore_oncotrseq_pipeline'
include { skipQuantif               } from '../subworkflows/local/utils_nfcore_oncotrseq_pipeline'
include { skipMapping               } from '../subworkflows/local/utils_nfcore_oncotrseq_pipeline'
include { parseDownsampParam        } from '../subworkflows/local/utils_nfcore_oncotrseq_pipeline'
include { CAT_FASTQ                 } from '../modules/local/utils/cat_fastq.nf'
include { MERGE_BAMS                } from '../subworkflows/local/merge_bams/merge_bams.nf'
include { DOWNSAMPLE                } from '../subworkflows/local/downsample/downsample.nf'
include { MAPPING                   } from '../subworkflows/local/mapping/mapping.nf'
include { QUANTIFYING               } from '../subworkflows/local/quantifying/quantifying.nf'
include { CLASSIFYING               } from '../subworkflows/local/classifying/classifying.nf'
include { IMMUNE_PROFILING          } from '../subworkflows/local/immune_profiling/immune_profiling.nf'
include { FUSION_DETECTION          } from '../subworkflows/local/fusion_detection/fusion_detection.nf'
include { FUSION_ANNOTATION         } from '../subworkflows/local/fusion_annotation/fusion_annotation.nf'
include { QUARTO_TEXT               } from '../modules/local/quarto/main.nf'
include { QUARTO_SECTION            } from '../modules/local/quarto/main.nf'
include { QUARTO_REPORT             } from '../modules/local/quarto/main.nf'
include { QUARTO_TABLE              } from '../modules/local/quarto/main.nf'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    HELPER FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Build the meta map used from CLASSIFYING onwards. Each naming field is kept
// on its own (for downstream use), and meta.id joins the ones that are set:
//   <sample>[_<timepoint>][_<genome>]_<transcriptome annotation>_<quantifier>
//   e.g. Samp1_1h_hg38_gencodev49annotation_oarfish
// meta.id is then the base name of every published classification file
// (see conf/modules.config).
def classifMeta(sample, timepoint, ref_name, ref_gtf, quantifier) {
    def meta = [
        sample    : sample,
        timepoint : timepoint ?: null,
        ref_name  : ref_name ?: null,
        ref_gtf   : ref_gtf ?: null,
        quantifier: quantifier
    ]
    meta.id = [sample, timepoint, ref_name, ref_gtf, quantifier].findAll { it }.join('_')
    return meta
}


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow ONCOTRSEQ {

    take:
    samplesheet_fastq
    samplesheet_matrix
    genome_fasta
    ref_classif
    biotype

    main:

    ch_versions = Channel.empty()

    def skip_quantif = skipQuantif()

    if (skip_quantif) {
        // --skip_quantif / --skip-quantif: the samplesheet `input` column already holds
        // transcript-level quantification files, so mapping and quantification are
        // bypassed and CLASSIFYING is the first step.
        log.info "Skipping mapping and quantification (--skip_quantif): starting at classification."

        classif_in = samplesheet_matrix
            .map { meta, biotype, tumor_type, quant, ref_rna, gtf ->
                def gtf_label = gtf.name
                    .replaceAll(/\.gtf(\.gz)?$/, '')
                    .replace('.', '')
                    .replace('_', '')
                // Optional `timepoint` samplesheet column keeps several quant files of
                // the same sample apart (e.g. Samp1_1h_..., Samp1_full_...)
                // `quantifier` samplesheet column (schema default: oarfish) is passed to
                // tximport as --type, so it must match the format of the quant file
                def quantifier = meta.quantifier ?: 'oarfish'
                def meta_c = classifMeta(meta.id, meta.timepoint, meta.ref_name, gtf_label, quantifier)
                tuple(meta_c, biotype, tumor_type, quant, ref_rna, gtf, quantifier)
            }

        // No mapping -> no Mapping_QC section
        ch_sections = Channel.empty()
        ch_samples  = samplesheet_matrix.map { row -> [id: row[0].id.toString()] }.unique()

    } else {


        ch_samplesheet = samplesheet_fastq.map { meta, biotype, tumor_type, input, ref_genome, ref_rna, gtf ->
            tuple(meta, biotype, input)
        }

        // --skip_mapping: the samplesheet `input` column holds one aligned BAM or a
        // directory of BAMs, merged into one BAM per sample. MAPPING then only sorts,
        // indexes and collates it and runs cramino, before quantification.
        def skip_mapping = skipMapping()

        if (skip_mapping) {
            log.info "Skipping mapping (--skip_mapping): starting from aligned BAM files."

            MERGE_BAMS(ch_samplesheet)
            ch_samplesheet = MERGE_BAMS.out.bam
            ch_versions    = ch_versions.mix(MERGE_BAMS.out.versions)
        }

        // Optional time-based downsampling: --downsamp 1h  or  --downsamp 1h,2h,72h,FULL
        // If --downsamp is not specified, the original samplesheet is used as-is.
        // Each sample is expanded into one copy per requested timepoint, tagged with
        // an explicit meta.timepoint field (e.g. "1h", "2h", "72h", "FULL") so that
        // results for every timepoint stay distinguishable downstream - meta.id
        // itself is left untouched.
        if (params.downsamp) {

            // BAMs are already merged into one file per sample by MERGE_BAMS
            if (skip_mapping) {
                ch_samplesheet_cat = ch_samplesheet
            } else {
                CAT_FASTQ(ch_samplesheet)
                ch_samplesheet_cat = CAT_FASTQ.out.reads
            }

            ch_downsamp_times = Channel.fromList(parseDownsampParam(params.downsamp))

            ch_downsamp_in = ch_samplesheet_cat
                .combine(ch_downsamp_times)
                .map { meta, biotype, input, downsamp_label, downsamp_hours ->
                    def meta_ds = meta + [timepoint: downsamp_label]
                    tuple(meta_ds, biotype, input, 0, downsamp_hours)
                }

            DOWNSAMPLE(ch_downsamp_in)

            ch_mapping_input = DOWNSAMPLE.out.reads
        } else {
            ch_mapping_input = ch_samplesheet
        }

        MAPPING (
            ch_mapping_input,
            genome_fasta
        )

        // Fusions, from the alignments given with --skip_mapping or generated by MAPPING.
        // Needs reads: not run with --skip_quantif
        FUSION_DETECTION (
            MAPPING.out.collatedbam,
            ch_mapping_input
                .map { meta, biotype, reads -> tuple(meta.id, meta, reads) }
                .combine(genome_fasta.map { meta, ref_name, ref_fasta, ref_fai -> tuple(meta.id, ref_name) }, by: 0)
                .map { sample_id, meta, reads, ref_name -> tuple(meta + [ref_name: ref_name], reads) },
            MAPPING.out.sortedbam,
            genome_fasta
                .map { meta, ref_name, ref_fasta, ref_fai -> tuple(meta.id.toString(), ref_fasta) }
                .join(ref_classif.map { meta, ref_fa, ref_gtf, ref_fai -> tuple(meta.id.toString(), ref_gtf) }),
            genome_fasta.map { meta, ref_name, ref_fasta, ref_fai -> tuple(meta.id.toString(), ref_fai) }
        )

        // Fusions of all the tools merged and annotated, and their section of the report
        FUSION_ANNOTATION (
            FUSION_DETECTION.out.results,
            FUSION_DETECTION.out.calls,
            MAPPING.out.sortedbam,
            ref_classif.map { meta, ref_fa, ref_gtf, ref_fai -> tuple(meta.id.toString(), ref_gtf) }
        )

        quant_ref = genome_fasta
            .map { meta, ref_name, ref_fasta, ref_fai -> tuple(meta.id, ref_fasta) }
            .join(ref_classif.map { meta, ref_fa, ref_gtf, ref_fai -> tuple(meta.id, ref_gtf) })
            .join(biotype.map { meta, biotype -> tuple(meta.id, biotype) })

        quant_in = MAPPING.out.collatedbam
            .map { meta, collated_bam -> tuple(meta.id, meta, collated_bam) }
            .combine(quant_ref, by: 0)
            .map { sample_id, meta, collated_bam, ref_fasta, ref_gtf, biotype ->
                def gtf_label = ref_gtf.name
                    .replaceAll(/\.gtf(\.gz)?$/, '')
                    .replace('.', '')
                    .replace('_', '')
                def meta_q = meta + [ref_gtf: gtf_label]
                tuple(meta_q, biotype, collated_bam, ref_fasta, ref_gtf)
            }

        QUANTIFYING (
            quant_in
        )

        classif_in = QUANTIFYING.out.quant
            .map { meta, quant -> tuple(meta.id, meta, quant) }
            .combine(samplesheet_fastq.map { meta, biotype, tumor_type, input, ref_genome, ref_rna, gtf -> tuple(meta.id, biotype, tumor_type, ref_genome, ref_rna, gtf) }, by: 0)
            .map { sample_id, meta, quant, biotype, tumor_type, ref_genome, ref_rna, gtf ->
                def quantifier = meta.quantifier
                def meta_c = classifMeta(meta.id, meta.timepoint, meta.ref_name, meta.ref_gtf, quantifier)
                tuple(meta_c, biotype, tumor_type, quant, ref_rna, gtf, quantifier)
            }

        ch_sections = MAPPING.out.section
            .mix(FUSION_ANNOTATION.out.section)
        ch_versions = ch_versions
            .mix(MAPPING.out.versions)
            .mix(FUSION_DETECTION.out.versions)
            .mix(FUSION_ANNOTATION.out.versions)

        ch_samples = samplesheet_fastq.map { row -> [id: row[0].id.toString()] }.unique()
    }


    CLASSIFYING (
        classif_in
    )

    // Optional: cell composition of leukemias, and immune infiltration of solid and brain tumours
    if (params.immune_profiling) {
        IMMUNE_PROFILING (
            classif_in,
            CLASSIFYING.out.gene_tpm,
            CLASSIFYING.out.gene_counts,
            CLASSIFYING.out.mnm_type,
            CLASSIFYING.out.blasts
        )
        ch_sections = ch_sections.mix(IMMUNE_PROFILING.out.section)
        ch_versions = ch_versions.mix(IMMUNE_PROFILING.out.versions)
    }


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Collect sections for report
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
    // ch_sections is initialised in the skip_quantif / full-run branches above
    ch_sections = ch_sections
                    .mix(CLASSIFYING.out.section)

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SOFTWARE VERSIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
    // One report per sample of the samplesheet, with all its timepoints: every section has the
    // sample as meta ([id: sample]).
    // Collect versions (MAPPING versions and ch_samples are set in the branches above)
    ch_versions = ch_versions
        .mix(CLASSIFYING.out.versions)

    // Extract all versions into a single channel of values
    versions = softwareVersionsToYAML(ch_versions)
    // Collapse the channel of versions into a single value
    versions = versions.collect().map { it.join('\n\n') }
    versions = ch_samples
        .combine(versions)

    // Give it an ID of versions
    versions = versions
        .map {
            versions_out ->
            def section = "Versions"
            def process = "versions"

            [versions_out[0], versions_out[1]] + [section, process]
            }

    QUARTO_TEXT(
        versions
        )

    ch_section_description = channel.of("Software Versions")

    ch_section_inputs = QUARTO_TEXT.out.quarto_text
        .combine(ch_section_description)

    QUARTO_SECTION(
        ch_section_inputs
    )
    // Add the versions to the channel of sections for every report

    ch_sections = ch_sections.mix(QUARTO_SECTION.out.quarto_section)


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    REPORT
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

    ch_template = channel.fromPath(params.report_template)
    ch_subtitle = channel.of('OncoTRseq: Nanopore RNA-Seq for Fusion Detection and Expression Profiling')

    //Fix sections order in final report
    def sectionOrder = [
        'Mapping_QC',
        'Classification',
        'Fusion_detection',
        'Cell_composition',
        'Immune_infiltration',
        'Software Versions'
    ]

    ch_report_sections = ch_sections
        .groupTuple()
        .map { meta, sections, filePaths, reports ->
            def zipped = [sections, filePaths, reports].transpose()
            zipped = zipped.sort(false) { a, b ->
                def ia = sectionOrder.indexOf(a[0])
                def ib = sectionOrder.indexOf(b[0])
                if (ia < 0) ia = sectionOrder.size()
                if (ib < 0) ib = sectionOrder.size()
                ia <=> ib
            }

            def sortedSections  = zipped.collect { it[0] }
            def sortedFilePaths = zipped.collect { it[1] }
            def sortedReports   = zipped.collect { it[2] }

            [meta, sortedSections, sortedFilePaths, sortedReports, "MPGI OncoTRseq Report - ${meta.id}".toString()]
        }
        .combine(ch_subtitle)
        .combine(ch_template)

    QUARTO_REPORT(
        ch_report_sections
    )

    ch_report = QUARTO_REPORT.out.report

    // Only the html file, which holds the figures: <outdir>/reports/<sample>.html
    ch_report.collectFile(storeDir: "${params.outdir}/reports") { meta, dir -> ["${meta.id}.html", dir.resolve("${meta.id}.html")] }


    emit:
    multiqc_report = Channel.empty()
    versions       = ch_versions                 // channel: [ path(versions.yml) ]

}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/