/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nf-core/oncotrseq: Immune profile prediction Subworkflow (optional: --immune_profiling)
    - Solid and brain tumours: immune infiltration, with quanTIseq and MCP-counter. Same idea as the cell
      population estimates of RICO (https://github.com/bcgsc/RICO), with the two methods that can be used
      for a single sample and have a free licence
    - Leukemias: cell composition, as the normal cells of the bone marrow that the cells resemble most.
      Their malignant cells are immune cells, and would be counted as infiltration by the other methods
    - Lymphomas are not analysed
    Both use the gene quantification made for MnM
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { IMMUNE_INFILTRATION } from '../../../modules/local/immune_infiltration/main.nf'         // quanTIseq and MCP-counter
include { LEUKEMIA_COMPOSITION } from '../../../modules/local/leukemia_composition/main.nf'       // Mixture of the normal cells of the bone marrow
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

// Tumour types of MnM: [ type: [ domain: 'Hemato', 'Neuro' or 'Solid', profile: 'infiltration', 'composition' or 'none' ] ]
def mnmTumorTypes() {
    return file("${projectDir}/assets/mnm_tumor_types.tsv", checkIfExists: true).readLines().drop(1).collectEntries { line ->
        def (type, domain, profile) = line.split('\t') as List
        [(type): [domain: domain, profile: profile]]
    }
}

// What is estimated for a sample, and why:
//   solid / brain   -> infiltration, as set by the samplesheet
//   all / aml       -> composition, same
//   cascade / other -> from the tumour type found by MnM: infiltration, composition (leukemias) or nothing (lymphomas).
//                      If it is not known (no result, or score below the cut-off): both, with a warning
// Returns [ infiltration, composition, brain (macrophages can be microglia), reason, warnings: [ infiltration, composition ] ]
def immuneRoute(tumor_type, mnm, types) {
    def type      = mnm ? types[mnm.lineage] : null
    def confident = type != null && mnm.probability >= mnmThreshold()
    def found     = mnm ? "MnM finds **${mnm.lineage}** (score ${Math.round(mnm.probability * 10000) / 10000})" : "MnM gave no tumour type"
    def route     = [infiltration: false, composition: false, brain: false, reason: '', warnings: [infiltration: [], composition: []]]
    def invalid   = [
        infiltration: "these results are **not valid if the sample is a leukemia or a lymphoma**, as its malignant cells are counted as immune cells.",
        composition : "these results are **only valid for a leukemia or a normal bone marrow or blood**."
    ]

    if (tumor_type in ['all', 'aml', 'solid', 'brain']) {
        def profile = tumor_type in ['all', 'aml'] ? 'composition' : 'infiltration'
        route[profile] = true
        route.brain    = tumor_type == 'brain'
        route.reason   = profile == 'composition' ? "the samplesheet gives a leukemia (tumor_type: ${tumor_type})" : "the samplesheet gives a ${tumor_type} tumour"
        // 'none': lymphomas
        if (confident && type.profile != profile) {
            route.warnings[profile] << "${found}, which does not agree with the samplesheet: ${invalid[profile]}"
        }
    } else if (confident) {
        route.infiltration = type.profile == 'infiltration'
        route.composition  = type.profile == 'composition'
        route.brain        = type.domain == 'Neuro'
        route.reason       = found
    } else {
        def why = type != null ? ", below the ${mnmThreshold()} cut-off" : ''
        route.infiltration = true
        route.composition  = true
        route.brain        = type?.domain == 'Neuro'
        route.reason       = "the type of tumour is uncertain"
        invalid.each { profile, text -> route.warnings[profile] << "${found}${why}: the type of tumour is uncertain, and ${text}" }
    }
    if (route.composition && mnm?.lineage == 'T-ALL') {
        route.warnings.composition << "MnM finds **T-ALL**. T-ALL blasts develop in the thymus and are not in the reference: they are mostly counted as **T cells**, and can't be told apart from the normal ones."
    }
    return route
}

// Markdown of a warning, rendered by quarto
def warningBox(text) { return "\n::: {.callout-warning}\n${text}\n:::" }

// Number with separators of thousands
def readable(number) { return String.format(Locale.ENGLISH, '%,d', number as Long) }

// Markdown of the warnings of a timepoint, with one more if it has few reads
def warnings(list, reads, min_reads, consequence) {
    def all = list + ((reads as Long) < min_reads.toString().toLong() ? ["Fewer than ${readable(min_reads.toString())} reads are assigned to genes: ${consequence}"] : [])
    return all.collect { text -> warningBox(text) }
}

// Markdown explaining the immune infiltration of a timepoint in the report. depth: [ reads, genes_detected ]
def infiltrationText(route, depth) {
    def lines = ["- **Analysed** because ${route.reason}."]
    lines << "- ${readable(depth.reads)} reads are assigned to genes, and ${readable(depth.genes_detected)} genes are detected."
    lines << "- **quanTIseq** estimates the percentage of each cell type among all the cells: its values can be compared with each other."
    lines << "- **MCP-counter** gives the mean expression of the markers of each population. It is not a percentage: compare the same population between samples or timepoints, not the populations with each other."
    if (route.brain) {
        lines << "- Microglia has the same markers as macrophages and monocytes: in the brain, these scores include it, and don't only show infiltration."
    }
    lines << "- For research use only. Both methods were made for short reads and have not been validated with Nanopore reads. M1 and M2 macrophages are difficult to tell apart: interpret their sum."
    return (lines + warnings(route.warnings.infiltration, depth.reads, params.immune_min_reads, "these estimates are not precise, in particular for rare cells.")).join('\n')
}

// Markdown of the percentage of blasts predicted by ALLcatchR, with the model of the lineage that it finds (both if it is
// unclassified). blasts: [ lineage, ball, tall ], or null if ALLcatchR was not run. Returns a list of lines, empty if not available
def blastLines(blasts) {
    if (!blasts) return []
    def models = [[lineage: 'B-ALL', value: blasts.ball], [lineage: 'T-ALL', value: blasts.tall]]
        .findAll { model -> model.value?.isNumber() && (blasts.lineage == model.lineage || !(blasts.lineage in ['B-ALL', 'T-ALL'])) }
        .collect { model -> "**${Math.round(model.value.toDouble())}%** with its ${model.lineage} model" }
    if (!models) return []
    return [
        "- **Blasts predicted by ALLcatchR:** ${models.join(', ')} (lineage: ${blasts.lineage}). It is a separate estimate, not computed from the cell types below.",
        "- **This prediction can't show that a sample has few or no blasts**: with Nanopore reads of healthy blood cells, without any blast, ALLcatchR gave 56 to 75%. It is only made for ALL."
    ]
}

// Markdown explaining the cell composition of a timepoint in the report. depth: [ reads, reads_used, genes_used ]
def compositionText(route, depth, blasts) {
    def lines = ["- **Analysed** because ${route.reason}."]
    lines << "- ${readable(depth.reads)} reads are assigned to genes, and ${readable(depth.reads_used)} are used."
    lines.addAll(blastLines(blasts))
    lines << "- The sample is described as a mixture of the normal cells of the bone marrow. **Leukemic cells are counted with the normal cells that they resemble most**: this is not a percentage of blasts."
    lines << "- **B-ALL:** blasts are counted as B precursors, and partly as B cells and lymphoid progenitors. **AML:** as progenitors, or as promonocytes and monocytes. **T-ALL:** mostly as T cells."
    lines << "- **Populations below about 15% can be false**: genes that only the leukemia expresses can be counted as a cell type that is not in the sample."
    lines << "- Neutrophils are not well recognised with Nanopore reads: they can be underestimated, and partly counted as early progenitors."
    lines << "- For research use only, not validated with flow cytometry."
    return (lines + warnings(route.warnings.composition, depth.reads, params.composition_min_reads, "these estimates are not precise.")).join('\n')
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
    blasts       // [ meta, [ lineage, ball, tall ] ] percentage of blasts predicted by ALLcatchR, only for the samples it was run on

    main:
    def types = mnmTumorTypes()

    // Emits: [ meta, route ], see immuneRoute()
    ch_route = immun_in
        .map { meta, biotype, tumor_type, quant, ref_rna, gtf, quantifier -> tuple(meta, tumor_type) }
        .join(mnm_type.map { meta, lineage, probability -> tuple(meta, [lineage: lineage, probability: probability]) }, remainder: true)
        .filter { meta, tumor_type, mnm -> tumor_type != null }
        .map { meta, tumor_type, mnm -> tuple(meta, immuneRoute(tumor_type, mnm, types)) }

    // Both modules add the values of the genes with the same name: they need the files before REMOVE_DUPLICATE_GENES
    IMMUNE_INFILTRATION(
        ch_route
            .filter { meta, route -> route.infiltration }
            .join(expression)
            .join(counts)
            .map { meta, route, tpm, reads -> tuple(meta, tpm, reads, route.brain) }
    )

    LEUKEMIA_COMPOSITION(
        ch_route
            .filter { meta, route -> route.composition }
            .join(counts)
            .map { meta, route, reads -> tuple(meta, reads) }
    )

    // -------------------------------------------------------------------------
    // Report: up to two sections for each sample (Cell composition, Immune infiltration), with one tab per
    // timepoint. Ordered fragments, as the Classification section: see CLASSIFYING
    // -------------------------------------------------------------------------
    // Not named as the outputs of the workflow: Nextflow would not find them
    def infiltration_section = 'Immune_infiltration'
    def composition_section  = 'Cell_composition'
    def descriptions = [
        (infiltration_section): 'Immune cells in the tumour, estimated from the expression of the genes, for',
        (composition_section) : 'Normal cells of the bone marrow that the cells resemble most, estimated from the expression of the genes, for'
    ]
    def position = { meta, part -> [id: meta.sample.toString(), order: 1, rank: timepointRank(meta.timepoint), result: meta.id, part: part] }

    // Emits: [ meta, section, text ]
    ch_text = ch_route
        .join(IMMUNE_INFILTRATION.out.depth.splitCsv(header: true, sep: '\t', elem: 1))
        .map { meta, route, depth -> tuple(meta, infiltration_section, infiltrationText(route, depth)) }
        .mix(
            ch_route
                .join(LEUKEMIA_COMPOSITION.out.depth.splitCsv(header: true, sep: '\t', elem: 1))
                .map { meta, route, depth -> tuple(meta, [route: route, depth: depth]) }
                .join(blasts, remainder: true)
                .filter { meta, result, predicted -> result != null }    // ALLcatchR was run, but not the composition
                .map { meta, result, predicted -> tuple(meta, composition_section, compositionText(result.route, result.depth, predicted)) },
            ch_route
                .filter { meta, route -> !route.infiltration && !route.composition }
                .map { meta, route -> tuple(meta, composition_section, "- **Not analysed**: ${route.reason}. Lymphomas and lymph nodes are not in the reference.".toString()) }
        )

    QUARTO_TEXT(
        ch_text
            .map { meta, section, text -> tuple(position(meta, 1), "\n## ${meta.timepoint ?: meta.sample}\n\n${text}\n", section, "${meta.id}-immune-text") }
            .mix(ch_text.map { meta, section, text -> tuple(meta.sample.toString(), section) }.unique().flatMap { sample, section -> [
                tuple([id: sample, order: 0, rank: 0, result: '', part: 0], "::: {.panel-tabset}\n", section, 'immune-tabset-open'),
                tuple([id: sample, order: 2, rank: 0, result: '', part: 0], "\n:::\n", section, 'immune-tabset-close')
            ] })
    )

    QUARTO_FIGURE(
        IMMUNE_INFILTRATION.out.figure.map { meta, png ->
            tuple(position(meta, 2), png, "Immune infiltration of ${sampleLabel(meta)}", infiltration_section, "${meta.id}-immune-plot")
        }.mix(LEUKEMIA_COMPOSITION.out.figure.map { meta, png ->
            tuple(position(meta, 2), png, "Cell composition of ${sampleLabel(meta)}", composition_section, "${meta.id}-composition-plot")
        })
    )

    // Tables of the report: readable names of the columns, and text instead of NA
    def value = { x -> x == 'NA' ? 'not available' : x }
    ch_infiltration_table = IMMUNE_INFILTRATION.out.scores
        .collectFile { meta, tsv ->
            def rows = tsv.readLines().drop(1).collect { line ->
                def (method, cell_type, score, unit, genes) = line.split('\t') as List
                [method, cell_type, value(score), unit, genes.replace('/', ' of ')].join('\t')
            }
            [ "${meta.id}_immune-table.tsv", (['Method\tCell type\tScore\tUnit\tMarker genes detected'] + rows).join('\n') + '\n' ]
        }
        .map { table -> tuple(table.name, table) }
        .join(IMMUNE_INFILTRATION.out.scores.map { meta, tsv -> tuple("${meta.id}_immune-table.tsv".toString(), meta) })
        .map { name, table, meta ->
            tuple(position(meta, 3), table, "Immune infiltration scores of ${sampleLabel(meta)}", true, infiltration_section, "${meta.id}-immune-table")
        }

    ch_composition_table = LEUKEMIA_COMPOSITION.out.composition
        .collectFile { meta, tsv ->
            def rows = tsv.readLines().drop(1).collect { line -> line.split('\t').collect { x -> value(x) }.join('\t') }
            [ "${meta.id}_composition-table.tsv", (['Cell type\t% of RNA\t% of cells'] + rows).join('\n') + '\n' ]
        }
        .map { table -> tuple(table.name, table) }
        .join(LEUKEMIA_COMPOSITION.out.composition.map { meta, tsv -> tuple("${meta.id}_composition-table.tsv".toString(), meta) })
        .map { name, table, meta ->
            tuple(position(meta, 3), table, "Cell composition of ${sampleLabel(meta)}", true, composition_section, "${meta.id}-composition-table")
        }

    QUARTO_TABLE(ch_infiltration_table.mix(ch_composition_table))

    QUARTO_SECTION(
        QUARTO_TEXT.out.quarto_text
            .mix(QUARTO_FIGURE.out.quarto_figure)
            .mix(QUARTO_TABLE.out.quarto_table)
            .map { place, section, inputs -> tuple(place.id, section, place, inputs) }
            .groupTuple(by: [0, 1])
            .map { sample, section, places, inputs ->
                def sorted = [places, inputs].transpose().toSorted { a, b ->
                    a[0].order <=> b[0].order ?: a[0].rank <=> b[0].rank ?: a[0].result <=> b[0].result ?: a[0].part <=> b[0].part
                }
                // No need for tabs with a single result
                def several = places.findAll { it.order == 1 }*.result.unique().size() > 1
                def shown   = sorted.findAll { several || it[0].order == 1 }
                tuple([id: sample], section, shown.collect { it[1] }, "${descriptions[section]} ${sample}".toString())
            }
    )

    emit:
    infiltration = IMMUNE_INFILTRATION.out.scores          // [ meta, tsv ] scores of quanTIseq and MCP-counter, per timepoint
    composition  = LEUKEMIA_COMPOSITION.out.composition    // [ meta, tsv ] percentage of each cell type, per timepoint
    section      = QUARTO_SECTION.out.quarto_section       // Quarto sections of each sample, with one tab per timepoint
    versions     = IMMUNE_INFILTRATION.out.versions.first()
                .mix(LEUKEMIA_COMPOSITION.out.versions.first())
                .mix(QUARTO_FIGURE.out.versions.first())
                .mix(QUARTO_TABLE.out.versions.first())
                .mix(QUARTO_SECTION.out.versions)
}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
