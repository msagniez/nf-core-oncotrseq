/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nf-core/oncotrseq: Immune profile prediction Subworkflow (optional: --immune_profiling)
    - Immune infiltration of solid and brain tumours, from the gene quantification made for MnM
    - Same idea as the cell population estimates of RICO (https://github.com/bcgsc/RICO), with the two
      methods that can be used for a single sample and have a free licence: quanTIseq and MCP-counter
    - Leukemias and lymphomas are not analysed: their malignant cells are immune cells, and would be
      counted as infiltration
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { IMMUNE_INFILTRATION } from '../../../modules/local/immune_infiltration/main.nf'         // quanTIseq and MCP-counter
include { QUARTO_TEXT         } from '../../../modules/local/quarto/main.nf'                      // Report: tabs and explanations of each timepoint
include { QUARTO_FIGURE       } from '../../../modules/local/quarto/main.nf'                      // Report: plot of the scores
include { QUARTO_TABLE        } from '../../../modules/local/quarto/main.nf'                      // Report: table of the scores
include { QUARTO_SECTION      } from '../../../modules/local/quarto/main.nf'                      // Report: Immune infiltration section
include { mnmThreshold        } from '../../../subworkflows/local/classifying/classifying.nf'     // Cut-off of the MnM lineage
include { sampleLabel         } from '../../../subworkflows/local/classifying/classifying.nf'     // Name of a sample in the report
include { timepointRank       } from '../../../subworkflows/local/utils_nfcore_oncotrseq_pipeline' // Order of the timepoints

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    HELPER FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Domain of each tumour type of MnM: [ type: 'Hemato', 'Neuro' or 'Solid' ]
def mnmDomains() {
    return file("${projectDir}/assets/mnm_tumor_types.tsv", checkIfExists: true).readLines().drop(1).collectEntries { line -> line.split('\t') as List }
}

// Whether the infiltration of a sample is estimated, and why:
//   solid / brain   -> yes, as set by the samplesheet
//   all / aml       -> no
//   cascade / other -> from the tumour type found by MnM: no for leukemias and lymphomas. If it is not
//                      known (no result, or score below the cut-off): yes, with a warning
// Returns [ run, brain (macrophages can be microglia), reason, warning (or null) ]
def immuneRoute(tumor_type, mnm, domains) {
    def domain    = mnm ? domains[mnm.lineage] : null
    def confident = domain != null && mnm.probability >= mnmThreshold()
    def found     = mnm ? "MnM finds **${mnm.lineage}** (score ${Math.round(mnm.probability * 10000) / 10000})" : "MnM gave no tumour type"
    def invalid   = "these results are **not valid if the sample is a leukemia or a lymphoma**, as its malignant cells are counted as immune cells."

    if (tumor_type in ['all', 'aml']) {
        return [run: false, brain: false, reason: "the samplesheet gives a leukemia (tumor_type: ${tumor_type})", warning: null]
    }
    if (tumor_type in ['solid', 'brain']) {
        return [run: true, brain: tumor_type == 'brain', reason: "the samplesheet gives a ${tumor_type} tumour",
                warning: confident && domain == 'Hemato' ? "${found}, which does not agree with the samplesheet: ${invalid}" : null]
    }
    if (confident) {
        return [run: domain != 'Hemato', brain: domain == 'Neuro', warning: null,
                reason: "${found}, ${[Hemato: 'in its group of leukemias, lymphomas and blood or lymphoid samples', Neuro: 'a brain tumour', Solid: 'in its group of solid tumours'][domain]}"]
    }
    def why = mnm && domain != null ? ", below the ${mnmThreshold()} cut-off" : ''
    return [run: true, brain: domain == 'Neuro', reason: "the type of tumour is uncertain",
            warning: "${found}${why}: the type of tumour is uncertain, and ${invalid}"]
}

// Markdown of a warning, rendered by quarto
def warningBox(text) { return "\n::: {.callout-warning}\n${text}\n:::" }

// Markdown explaining the results of a timepoint in the report. depth: [ reads, genes_detected ], null if not analysed
def immuneText(route, depth) {
    if (!route.run) {
        return "- **Not analysed**: ${route.reason}. The malignant cells of leukemias and lymphomas are immune cells, and would be counted as infiltration.\n" +
               "- The cell composition of leukemias is not available yet."
    }
    def reads = depth.reads as Long
    def lines = ["- **Analysed** because ${route.reason}."]
    lines << "- ${String.format(Locale.ENGLISH, '%,d', reads)} reads are assigned to genes, and ${String.format(Locale.ENGLISH, '%,d', depth.genes_detected as Long)} genes are detected."
    lines << "- **quanTIseq** estimates the percentage of each cell type among all the cells: its values can be compared with each other."
    lines << "- **MCP-counter** gives the mean expression of the markers of each population. It is not a percentage: compare the same population between samples or timepoints, not the populations with each other."
    if (route.brain) {
        lines << "- Microglia has the same markers as macrophages and monocytes: in the brain, these scores include it, and don't only show infiltration."
    }
    lines << "- For research use only. Both methods were made for short reads and have not been validated with Nanopore reads. M1 and M2 macrophages are difficult to tell apart: interpret their sum."
    if (route.warning) lines << warningBox(route.warning)
    if (reads < params.immune_min_reads.toString().toLong()) {
        lines << warningBox("Fewer than ${String.format(Locale.ENGLISH, '%,d', params.immune_min_reads.toString().toLong())} reads are assigned to genes: these estimates are not precise, in particular for rare cells.")
    }
    return lines.join('\n')
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    MAIN IMMUNE_PROFILING WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow IMMUNE_PROFILING {
    take:
    immun_in     // [ meta, biotype, tumor_type, quant, ref_rna, gtf, quantifier ], as CLASSIFYING
    expression   // [ meta, tsv ] gene names and their expression, made for MnM by CLASSIFYING
    counts       // [ meta, tsv ] gene names and their read counts, same
    mnm_type     // [ meta, tumour type, probability ] found by MnM

    main:
    def domains = mnmDomains()

    // Emits: [ meta, route ], see immuneRoute()
    ch_route = immun_in
        .map { meta, biotype, tumor_type, quant, ref_rna, gtf, quantifier -> tuple(meta, tumor_type) }
        .join(mnm_type.map { meta, lineage, probability -> tuple(meta, [lineage: lineage, probability: probability]) }, remainder: true)
        .filter { meta, tumor_type, mnm -> tumor_type != null }
        .map { meta, tumor_type, mnm -> tuple(meta, immuneRoute(tumor_type, mnm, domains)) }

    // The genes with the same name are added by the module: it needs the files before REMOVE_DUPLICATE_GENES
    IMMUNE_INFILTRATION(
        ch_route
            .filter { meta, route -> route.run }
            .join(expression)
            .join(counts)
            .map { meta, route, tpm, reads -> tuple(meta, tpm, reads, route.brain) }
    )

    // -------------------------------------------------------------------------
    // Report: Immune infiltration section of each sample, one tab per timepoint. Ordered fragments, as
    // the Classification section: see CLASSIFYING
    // -------------------------------------------------------------------------
    def report_section = 'Immune_infiltration'
    def position = { meta, part -> [id: meta.sample.toString(), order: 1, rank: timepointRank(meta.timepoint), result: meta.id, part: part] }

    ch_text = ch_route
        .filter { meta, route -> !route.run }
        .map { meta, route -> tuple(meta, immuneText(route, null)) }
        .mix(
            ch_route
                .join(IMMUNE_INFILTRATION.out.depth.splitCsv(header: true, sep: '\t', elem: 1))
                .map { meta, route, depth -> tuple(meta, immuneText(route, depth)) }
        )

    QUARTO_TEXT(
        ch_text
            .map { meta, text -> tuple(position(meta, 1), "\n## ${meta.timepoint ?: meta.sample}\n\n${text}\n", report_section, "${meta.id}-immune-text") }
            .mix(ch_text.map { meta, text -> meta.sample.toString() }.unique().flatMap { sample -> [
                tuple([id: sample, order: 0, rank: 0, result: '', part: 0], "::: {.panel-tabset}\n", report_section, 'immune-tabset-open'),
                tuple([id: sample, order: 2, rank: 0, result: '', part: 0], "\n:::\n", report_section, 'immune-tabset-close')
            ] })
    )

    QUARTO_FIGURE(
        IMMUNE_INFILTRATION.out.figure.map { meta, png ->
            tuple(position(meta, 2), png, "Immune infiltration of ${sampleLabel(meta)}", report_section, "${meta.id}-immune-plot")
        }
    )

    ch_table = IMMUNE_INFILTRATION.out.scores
        .collectFile { meta, tsv ->
            def rows = tsv.readLines().drop(1).collect { line ->
                def (method, cell_type, score, unit, genes) = line.split('\t') as List
                [method, cell_type, score == 'NA' ? 'not available' : score, unit, genes.replace('/', ' of ')].join('\t')
            }
            [ "${meta.id}_immune-table.tsv", (['Method\tCell type\tScore\tUnit\tMarker genes detected'] + rows).join('\n') + '\n' ]
        }
        .map { table -> tuple(table.name, table) }
        .join(IMMUNE_INFILTRATION.out.scores.map { meta, tsv -> tuple("${meta.id}_immune-table.tsv".toString(), meta) })

    QUARTO_TABLE(
        ch_table.map { name, table, meta ->
            tuple(position(meta, 3), table, "Immune infiltration scores of ${sampleLabel(meta)}", true, report_section, "${meta.id}-immune-table")
        }
    )

    QUARTO_SECTION(
        QUARTO_TEXT.out.quarto_text
            .mix(QUARTO_FIGURE.out.quarto_figure)
            .mix(QUARTO_TABLE.out.quarto_table)
            .map { place, section, inputs -> tuple(place.id, place, inputs) }
            .groupTuple()
            .map { sample, places, inputs ->
                def sorted = [places, inputs].transpose().toSorted { a, b ->
                    a[0].order <=> b[0].order ?: a[0].rank <=> b[0].rank ?: a[0].result <=> b[0].result ?: a[0].part <=> b[0].part
                }
                // No need for tabs with a single result
                def several = places.findAll { it.order == 1 }*.result.unique().size() > 1
                def shown   = sorted.findAll { several || it[0].order == 1 }
                tuple([id: sample], report_section, shown.collect { it[1] }, "Immune cells in the tumour, estimated from the expression of the genes, for ${sample}".toString())
            }
    )

    emit:
    scores   = IMMUNE_INFILTRATION.out.scores       // [ meta, tsv ] scores of both methods, per timepoint
    section  = QUARTO_SECTION.out.quarto_section    // One Quarto section per sample, with one tab per timepoint
    versions = IMMUNE_INFILTRATION.out.versions.first()
                .mix(QUARTO_FIGURE.out.versions.first())
                .mix(QUARTO_TABLE.out.versions.first())
                .mix(QUARTO_SECTION.out.versions)
}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
