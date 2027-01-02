/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nf-core/oncotrseq: Classifying Subworkflow
    - Handles classification for ALL/AML/Other tumor types from transcript-level quantification matrices as well as a cascade mode based on MnM results
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { GENE_SUMMARIZE as GENE_SUMMARIZE_MNM                 } from '../../../modules/local/tximport/main.nf'
include { GENE_SUMMARIZE as GENE_SUMMARIZE_ALL                 } from '../../../modules/local/tximport/main.nf'                     // summarize transcript-level quantification to gene-level
include { REMOVE_DUPLICATE_GENES as REMOVE_DUPLICATE_GENES_MNM } from '../../../modules/local/utils/remove_duplicate_genes.nf'      // Remove duplicate genes in quantification matrix
include { REMOVE_DUPLICATE_GENES as REMOVE_DUPLICATE_GENES_ALL } from '../../../modules/local/utils/remove_duplicate_genes.nf'      // Remove duplicate genes in quantification matrix
include { MNM_PREDICT                                          } from '../../../modules/local/MnM/main.nf'                          // MnM classification
include { ALLCATCHR                                            } from '../../../modules/local/ALLcatchR/main.nf'                    // ALLcatchR classification
include { SIGNATURE_PREDICT                                    } from '../../../modules/local/signature/main.nf'                    // SIGNATURE classification
include { MDALL_PREDICT as MDALL_PREDICT_BOTHPHENO             } from '../../../modules/local/mdall/main.nf'                        // MD-ALL classification
include { MDALL_PREDICT as MDALL_PREDICT_BOTHSVM               } from '../../../modules/local/mdall/main.nf'                        // MD-ALL classification
include { MDALL_PREDICT as MDALL_PREDICT_INDIV                 } from '../../../modules/local/mdall/main.nf'                        // MD-ALL classification
include { CLASSIF_SUMMARY                                      } from '../../../modules/local/summary/main.nf'                      // Compile all classifiers results
include { QUARTO_TEXT                                          } from '../../../modules/local/quarto/main.nf'                       // Report: tabs and strategy of each sample
include { QUARTO_FIGURE                                        } from '../../../modules/local/quarto/main.nf'                       // Report: summary plot
include { QUARTO_TABLE                                         } from '../../../modules/local/quarto/main.nf'                       // Report: summary table
include { QUARTO_SECTION                                       } from '../../../modules/local/quarto/main.nf'                       // Report: Classification section
include { paramsSummaryMap                                     } from 'plugin/nf-schema'                                            // Parameter summary
include { paramsSummaryMultiqc                                 } from '../../../subworkflows/nf-core/utils_nfcore_pipeline'         // MultiQC summary
include { softwareVersionsToYAML                               } from '../../../subworkflows/nf-core/utils_nfcore_pipeline'         // Version reporting
include { timepointRank                                        } from '../../../subworkflows/local/utils_nfcore_oncotrseq_pipeline' // Order of the timepoints
include { methodsDescriptionText                               } from '../../../subworkflows/local/utils_nfcore_oncotrseq_pipeline' // Methods for MultiQC

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    HELPER FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Classifier route from the MnM lineage prediction (cascade mode):
//   B-ALL / T-ALL -> ALL   (ALL classifiers)
//   AML           -> AML   (AML classifiers)
//   anything else -> OTHER (MnM only)
//   probability below MnM's 0.82 confidence threshold, or no MnM result -> EVERY
//   (prediction not trusted: run all available classifiers)
def mnmThreshold() { return 0.82 }

def mnmRoute(lineage, probability) {
    if (lineage == null || probability == null || probability < mnmThreshold()) return 'EVERY'
    if (lineage in ['B-ALL', 'T-ALL']) return 'ALL'
    if (lineage == 'AML')              return 'AML'
    return 'OTHER'
}

// Name of a sample in the report: <sample>[_<timepoint>], as in the Mapping_QC section.
// meta.id also holds the reference, annotation and quantifier, and only names files.
def sampleLabel(meta) {
    return meta.timepoint ? "${meta.sample}_${meta.timepoint}".toString() : meta.sample.toString()
}

// Markdown of a value that passes a cut-off, rendered by quarto: bold and green
def highlight(value) {
    return "[**${value}**]{style=\"color:#1a7f37\"}".toString()
}

// True if a value of the ALLcatchR BCR-ABL1 table passes the cut-off set by ALLcatchR
// (package ALLCatchRbcrabl1). row: the whole table, as [column: value].
// The other columns (ML_*, NN_*, BlastCounts, cell stages) have no cut-off.
def passesAllcatchrCutoff(column, value, row) {
    if (column == 'Score') return row.Confidence in ['candidate', 'high-confidence']  // cut-off depends on the subtype
    if (column ==~ /BCR_ABL1_.*_score/) return value ==~ /[0-9.;]+/                   // only holds scores that pass, or a text
    if (!value.isNumber()) return false
    if (column in ['Score_sex', 'ScoreImmuno']) return value.toDouble() >= 0.5
    if (column.startsWith('bcrabl1_')) return value.toDouble() > 0.55
    return false
}

// Markdown describing, in the report, how the classifiers of a sample were chosen.
// To update when the AML classifiers are added.
def strategyText(tumor_type, mnm, allcatchr_lineage) {
    def lines   = ["**Strategy (tumor_type): ${tumor_type}**", ""]
    def score   = mnm ? Math.round(mnm.probability * 10000) / 10000 : null
    def mnm_txt = mnm ? "MnM lineage is **${mnm.lineage}** (score ${score})" : "MnM gave no lineage"

    if (tumor_type == 'all') {
        lines << "- All ALL classifiers were run and every model is reported, whatever the predicted lineage."
        lines << "- ${mnm_txt}."
        if (allcatchr_lineage) lines << "- ALLcatchR lineage is **${allcatchr_lineage}**."
    } else if (tumor_type == 'cascade') {
        def route = mnmRoute(mnm?.lineage, mnm?.probability)
        def why   = [
            EVERY: mnm ? ", below the ${mnmThreshold()} cut-off: all available classifiers were run." : ": all available classifiers were run.",
            ALL  : ": ALL classifiers were run.",
            AML  : ": no AML classifier is available yet, only MnM was run.",
            OTHER: ": only MnM was run."
        ]
        lines << "- ${mnm_txt}${why[route]}"
        def reported = [
            'B-ALL'       : "ALLcatchR B-ALL (with BCR-ABL1 if predicted Ph-pos) and MD-ALL results are reported.",
            'T-ALL'       : "ALLcatchR T-ALL results are reported, MD-ALL was not run.",
            'Unclassified': "the ALLcatchR result with the highest score (B-ALL, with BCR-ABL1 if predicted Ph-pos, or T-ALL) and MD-ALL results are reported."
        ]
        if (allcatchr_lineage) lines << "- ALLcatchR lineage is **${allcatchr_lineage}**: ${reported[allcatchr_lineage]}"
    } else {
        lines << "- ${tumor_type == 'aml' ? 'No AML classifier is available yet, only' : 'Only'} MnM was run."
        lines << "- ${mnm_txt}."
    }
    return lines.join('\n')
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    MAIN CLASSIFYING WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow CLASSIFYING {
    take:
    classif_in

    main:
    ch_versions = Channel.empty()

    // Emits: [ meta, tumor_type ]
    ch_tumor_type = classif_in.map { meta, biotype, tumor_type, quant, ref_rna, gtf, quantifier -> tuple(meta, tumor_type) }

    // MnM classification for any tumor_type (other, all, aml, cascade)
    //Collapse to gene-level with tximport --gene-names ; use TPM file
    GENE_SUMMARIZE_MNM(
        classif_in.map { meta, biotype, tumor_type, quant, ref_rna, gtf, quantifier -> tuple(meta, quant) },
        classif_in.map { meta, biotype, tumor_type, quant, ref_rna, gtf, quantifier -> gtf },
        true, //use --gene-names option
        false, //do not use --ignore-tx-version option
        classif_in.map { meta, biotype, tumor_type, quant, ref_rna, gtf, quantifier -> quantifier }
    )

    REMOVE_DUPLICATE_GENES_MNM(GENE_SUMMARIZE_MNM.out.tpm)

    //Apply MnM
    MNM_PREDICT(REMOVE_DUPLICATE_GENES_MNM.out.quant)

    // Collect type + scores for cascade branch
    // Emits: [ meta, lineage (top prediction), probability ]
    ch_mnm_type = MNM_PREDICT.out.type_predictions
                        .splitCsv(
                            header: ['sample', 'predict', 'probability1', 'predict2', 'probability2', 'predict3', 'probability3'],
                            skip  : 1,
                            quote : '"',
                            elem  : 1
                        )
                        .map { meta, row -> tuple(meta, row.predict, row.probability1 as Double) }

    // Fork: decide which classifiers run for each sample.
    //  - tumor_type 'cascade' -> route from the MnM lineage (see mnmRoute())
    //  - tumor_type 'all' / 'aml' / 'other' -> route forced by the samplesheet
    // Emits: [ meta, biotype, tumor_type, quant, ref_rna, gtf, quantifier, route ]
    ch_classif_route = classif_in
        .join(
            ch_mnm_type.map { meta, lineage, probability -> tuple(meta, [lineage: lineage, probability: probability]) },
            remainder: true
        )
        .filter { meta, biotype, tumor_type, quant, ref_rna, gtf, quantifier, mnm ->
            biotype != null    // drop MnM results with no matching input (should not happen)
        }
        .map { meta, biotype, tumor_type, quant, ref_rna, gtf, quantifier, mnm ->
            def route = tumor_type == 'cascade' ? mnmRoute(mnm?.lineage, mnm?.probability) : tumor_type.toUpperCase()
            log.info "[${meta.id}] tumor_type=${tumor_type}, MnM lineage=${mnm?.lineage} (p=${mnm?.probability}) -> ${route} classifiers"
            tuple(meta, biotype, tumor_type, quant, ref_rna, gtf, quantifier, route)
        }
        .branch { meta, biotype, tumor_type, quant, ref_rna, gtf, quantifier, route ->
            all:   route == 'ALL'
            aml:   route == 'AML'
            every: route == 'EVERY'
            other: true             // OTHER: no classifier beyond MnM
        }

    // EVERY samples go through both the ALL and the AML classifiers
    ch_all_in = ch_classif_route.all.mix(ch_classif_route.every)
    ch_aml_in = ch_classif_route.aml.mix(ch_classif_route.every)
    

    
    // ALL classification: ch_all_in (route ALL or EVERY)
    // Collapse to gene-level with --ignore-tx-version ; use COUNTS file (SIGNATURE - ALLcatchR - MD-ALL)
    GENE_SUMMARIZE_ALL(
        ch_all_in.map { meta, biotype, tumor_type, quant, ref_rna, gtf, quantifier, route -> tuple(meta, quant) },
        ch_all_in.map { meta, biotype, tumor_type, quant, ref_rna, gtf, quantifier, route -> gtf },
        false, //do not use --gene-names option
        true,  //use --ignore-tx-version option
        ch_all_in.map { meta, biotype, tumor_type, quant, ref_rna, gtf, quantifier, route -> quantifier }
    )

    REMOVE_DUPLICATE_GENES_ALL(GENE_SUMMARIZE_ALL.out.counts)

    //Apply ALLcatchR
    ALLCATCHR(REMOVE_DUPLICATE_GENES_ALL.out.quant)
    // Collect ALLcatchR lineage. For tumor_type 'cascade' only, it decides if MD-ALL runs
    // and which ALLcatchR results the summary reports:
    //   B-ALL        -> MnM + ALLcatchR B-ALL + MD-ALL
    //   T-ALL        -> MnM + ALLcatchR T-ALL (MD-ALL is not run)
    //   Unclassified -> MnM + ALLcatchR B-ALL or T-ALL, whichever scores highest + MD-ALL
    // For tumor_type 'all', every tool runs and every model is reported, whatever the lineage.
    // The choice of ALLcatchR results is made by CLASSIF_SUMMARY from the same lineage file.
    // Emits: [ meta, lineage ], lineage being 'B-ALL', 'T-ALL' or 'Unclassified'
    ch_allcatchr_predictions = ALLCATCHR.out.lineage
                                .splitCsv(
                                    header: true,    // columns: sample, B-ALL, T-ALL, prediction
                                    sep   : '\t',
                                    quote : '"',
                                    elem  : 1
                                )
                                .map { meta, row -> tuple(meta, row.prediction) }

    // Percentage of blasts predicted by ALLcatchR, one model for B-ALL and one for T-ALL: used by IMMUNE_PROFILING
    // Emits: [ meta, [ lineage, ball, tall ] ], ball and tall as text
    ch_allcatchr_blasts = ch_allcatchr_predictions
                                .join(ALLCATCHR.out.ball.splitCsv(header: true, sep: '\t', quote: '"', elem: 1).map { meta, row -> tuple(meta, row.BlastCounts) })
                                .join(ALLCATCHR.out.tall.splitCsv(header: true, sep: '\t', quote: '"', elem: 1).map { meta, row -> tuple(meta, row.BC_pred) })
                                .map { meta, lineage, ball, tall -> tuple(meta, [lineage: lineage, ball: ball, tall: tall]) }

    //Apply MD-ALL (cascade: skipped if ALLcatchR lineage is T-ALL ; all: always run)
    ch_mdall_quant = REMOVE_DUPLICATE_GENES_ALL.out.quant
                    .join(ch_tumor_type)
                    .branch { meta, quant, tumor_type ->
                        cascade: tumor_type == 'cascade'
                        forced:  true
                    }

    ch_mdall_in = ch_mdall_quant.cascade
                    .join(ch_allcatchr_predictions)
                    .filter { meta, quant, tumor_type, lineage -> lineage != 'T-ALL' }
                    .map { meta, quant, tumor_type, lineage -> tuple(meta, quant) }
                    .mix(ch_mdall_quant.forced.map { meta, quant, tumor_type -> tuple(meta, quant) })

    ch_mdall_predictions = Channel.empty()
    ch_mdall_versions    = Channel.empty()
    if (params.mdall_mode == 'both') {
        MDALL_PREDICT_BOTHPHENO(ch_mdall_in, 'phenograph', params.mdall_phenograph_features_ns)
        MDALL_PREDICT_BOTHSVM(ch_mdall_in, 'svm', '')    // feature_ns is not used by svm, but must not be null
        ch_mdall_predictions = MDALL_PREDICT_BOTHPHENO.out.predictions
                                .mix(MDALL_PREDICT_BOTHSVM.out.predictions)
        ch_mdall_versions = MDALL_PREDICT_BOTHPHENO.out.versions.first()
                                .mix(MDALL_PREDICT_BOTHSVM.out.versions.first())
    } else {
        MDALL_PREDICT_INDIV(ch_mdall_in, params.mdall_mode, params.mdall_phenograph_features_ns)
        ch_mdall_predictions = MDALL_PREDICT_INDIV.out.predictions
        ch_mdall_versions = MDALL_PREDICT_INDIV.out.versions.first()
    }

    //Apply SIGNATURE (whatever the lineage: it chooses between its B-ALL and T-ALL models itself)
    // The models cannot be shared: without --signature_models, SIGNATURE is not run
    ch_signature_predictions = Channel.empty()
    ch_signature_versions    = Channel.empty()
    if (params.signature_models) {
        SIGNATURE_PREDICT(
            REMOVE_DUPLICATE_GENES_ALL.out.quant,
            file(params.signature_models, type: 'dir', checkIfExists: true)
        )
        ch_signature_predictions = SIGNATURE_PREDICT.out.ball.mix(SIGNATURE_PREDICT.out.tall)
        ch_signature_versions    = SIGNATURE_PREDICT.out.versions.first()
    }




    // AML classification: ch_aml_in (route AML or EVERY)
    // Collapse to gene-level ; use TPM file (Maylis) ; use COUNTS file (AMLmapR)
    // Collapse to gene-level with --gene-names ; use TPM file (AttentionAML)

    //Apply Maylis (reformat + apply + rearrange results)
    //Apply AMLmapR (Transpose + reformat + apply)
    //Apply AttentionAML (Transpose + apply)

    // Compile classifiers results: one summary (CSV + PDF) per sample, from whichever
    // classifiers ran on it. Add the predictions of new classifiers to this mix.
    // Files are sorted so that -resume finds the same input whatever the finishing order.
    ch_summary_in = MNM_PREDICT.out.type_predictions
                        .mix(MNM_PREDICT.out.subtype_predictions)
                        .mix(ALLCATCHR.out.lineage)
                        .mix(ALLCATCHR.out.ball)
                        .mix(ALLCATCHR.out.tall)
                        .mix(ALLCATCHR.out.bcrabl1)
                        .mix(ch_mdall_predictions)
                        .mix(ch_signature_predictions)
                        .groupTuple()
                        .join(ch_tumor_type)
                        .map { meta, files, tumor_type -> tuple(meta, tumor_type == 'all', files.sort { f -> f.toString() }) }

    // The module writes meta.id in the Sample column and the plot title: give it the name of the
    // sample, and keep the usual id in file_id to name the files (see conf/modules.config)
    CLASSIF_SUMMARY(
        ch_summary_in.map { meta, all_models, files ->
            tuple(meta + [id: sampleLabel(meta), file_id: meta.id], all_models, files)
        }
    )

    // Back to the usual meta
    def usual_meta = { meta -> meta.findAll { k, v -> k != 'file_id' } + [id: meta.file_id] }
    ch_summary_csv = CLASSIF_SUMMARY.out.csv.map { meta, csv -> tuple(usual_meta(meta), csv) }
    ch_summary_png = CLASSIF_SUMMARY.out.png.map { meta, png -> tuple(usual_meta(meta), png) }

    // -------------------------------------------------------------------------
    // Report: Classification section of each sample, one tab per timepoint with its strategy, plot
    // and table. QUARTO_SECTION concatenates its inputs in the order given, so the section is built
    // from ordered fragments:  open tabset | timepoint: title + strategy, plot, table(s) | ... | close
    // meta is that of the report (id = sample), plus the position of the fragment:
    // order (0 open, 1 results, 2 close), rank (timepoint), result (usual meta.id) and
    // part (1 text, 2 plot, 3 table, 4 BCR-ABL1 table)
    // -------------------------------------------------------------------------
    def report_section = 'Classification'

    ch_strategy = ch_tumor_type
        .join(ch_mnm_type.map { meta, lineage, probability -> tuple(meta, [lineage: lineage, probability: probability]) }, remainder: true)
        .join(ch_allcatchr_predictions, remainder: true)
        .map { meta, tumor_type, mnm, allcatchr_lineage -> tuple(meta, strategyText(tumor_type, mnm, allcatchr_lineage)) }

    // Joined to the summary: a timepoint without results gets no tab, and a
    // sample without results no section
    ch_report_text = ch_strategy
        .join(ch_summary_csv)
        .map { meta, strategy, csv ->
            tuple([id: meta.sample.toString(), order: 1, rank: timepointRank(meta.timepoint), result: meta.id, part: 1], "\n## ${meta.timepoint ?: meta.sample}\n\n${strategy}\n", report_section, "${meta.id}-strategy")
        }
        .mix(ch_summary_csv.map { meta, csv -> meta.sample.toString() }.unique().flatMap { sample -> [
            tuple([id: sample, order: 0, rank: 0, result: '', part: 0], "::: {.panel-tabset}\n", report_section, 'tabset-open'),
            tuple([id: sample, order: 2, rank: 0, result: '', part: 0], "\n:::\n", report_section, 'tabset-close')
        ] })

    QUARTO_TEXT(ch_report_text)

    QUARTO_FIGURE(
        ch_summary_png.map { meta, png ->
            tuple([id: meta.sample.toString(), order: 1, rank: timepointRank(meta.timepoint), result: meta.id, part: 2], png, "Classification summary of ${sampleLabel(meta)} (dashed lines are the cut-offs of the models)", report_section, "${meta.id}-plot")
        }
    )

    // PASS (last column, cutoff_status) is highlighted in the report only: the published summary
    // is not changed
    ch_report_table = ch_summary_csv
        .collectFile { meta, csv ->
            def pass = '"' + highlight('PASS').replace('"', '""') + '"'    // quoted, as needed in a CSV
            [ "${meta.id}_report-table.csv", csv.readLines().collect { line -> line.endsWith(',PASS') ? line[0..-5] + pass : line }.join('\n') + '\n' ]
        }
        .map { table -> tuple(table.name, table) }
        .join(ch_summary_csv.map { meta, csv -> tuple("${meta.id}_report-table.csv".toString(), meta) })
        .map { name, csv, meta ->
            tuple([id: meta.sample.toString(), order: 1, rank: timepointRank(meta.timepoint), result: meta.id, part: 3], csv, "Classification results of ${sampleLabel(meta)} (PASS if the score is higher than or equal to the cut-off of the model)", true, report_section, "${meta.id}-table")
        }

    // Full ALLcatchR BCR-ABL1 results, only for samples with BCR-ABL1 results in their summary.
    // One row of over 70 columns: written as one line per column to be readable.
    ch_bcrabl1_reported = ch_summary_csv
        .filter { meta, csv -> csv.readLines().any { line -> line.tokenize(',')[1] == 'ALLcatchR_bcrabl1' } }
        .join(ALLCATCHR.out.bcrabl1)
        .map { meta, csv, bcrabl1 -> tuple("${meta.id}_BCR-ABL1-full.tsv".toString(), meta, bcrabl1) }

    ch_bcrabl1_table = ch_bcrabl1_reported
        .collectFile { name, meta, bcrabl1 ->
            def (columns, values) = bcrabl1.readLines().take(2).collect { line -> line.split('\t', -1)*.replace('"', '') }
            def row   = [columns, values].transpose().collectEntries()
            def lines = row.collect { column, value ->
                def shown = column == 'sample' ? sampleLabel(meta) : value
                "${column}\t${passesAllcatchrCutoff(column, value, row) ? highlight(shown) : shown}"
            }
            [ name, (['Column\tValue'] + lines).join('\n') + '\n' ]
        }
        .map { table -> tuple(table.name, table) }
        .join(ch_bcrabl1_reported.map { name, meta, bcrabl1 -> tuple(name, meta) })
        .map { name, table, meta ->
            tuple([id: meta.sample.toString(), order: 1, rank: timepointRank(meta.timepoint), result: meta.id, part: 4], table, "Full ALLcatchR BCR-ABL1 results of ${sampleLabel(meta)} (in bold green, scores that pass the cut-off set by ALLcatchR)", true, report_section, "${meta.id}-table-bcrabl1")
        }

    QUARTO_TABLE(ch_report_table.mix(ch_bcrabl1_table))

    QUARTO_SECTION(
        QUARTO_TEXT.out.quarto_text
            .mix(QUARTO_FIGURE.out.quarto_figure)
            .mix(QUARTO_TABLE.out.quarto_table)
            .map { position, section, inputs -> tuple(position.id, position, inputs) }
            .groupTuple()
            .map { sample, positions, inputs ->
                def sorted = [positions, inputs].transpose().toSorted { a, b ->
                    a[0].order <=> b[0].order ?: a[0].rank <=> b[0].rank ?: a[0].result <=> b[0].result ?: a[0].part <=> b[0].part
                }
                // No need for tabs with a single result
                def several = positions.findAll { it.order == 1 }*.result.unique().size() > 1
                def shown   = sorted.findAll { several || it[0].order == 1 }
                tuple([id: sample], report_section, shown.collect { it[1] }, "Results of the classifiers for ${sample}".toString())
            }
    )

    // Collect versions from all modules
    ch_versions = ch_versions.mix(GENE_SUMMARIZE_MNM.out.versions.first())
                    .mix(REMOVE_DUPLICATE_GENES_MNM.out.versions.first())
                    .mix(MNM_PREDICT.out.versions.first())
                    .mix(GENE_SUMMARIZE_ALL.out.versions.first())
                    .mix(REMOVE_DUPLICATE_GENES_ALL.out.versions.first())
                    .mix(ALLCATCHR.out.versions.first())
                    .mix(ch_mdall_versions)
                    .mix(ch_signature_versions)
                    .mix(CLASSIF_SUMMARY.out.versions.first())
                    .mix(QUARTO_FIGURE.out.versions.first())
                    .mix(QUARTO_TABLE.out.versions.first())
                    .mix(QUARTO_SECTION.out.versions)


    emit:
    classif        = ch_summary_csv                     // [ meta, summary csv ] per sample
    gene_tpm       = GENE_SUMMARIZE_MNM.out.tpm         // [ meta, tsv ] gene names and their expression
    gene_counts    = GENE_SUMMARIZE_MNM.out.counts      // [ meta, tsv ] gene names and their read counts
    mnm_type       = ch_mnm_type                        // [ meta, lineage, probability ] per sample
    blasts         = ch_allcatchr_blasts                // [ meta, [ lineage, ball, tall ] ] blasts predicted by ALLcatchR, if it was run
    section        = QUARTO_SECTION.out.quarto_section  // One Quarto section per sample, with one tab per timepoint
    versions       = ch_versions                        // All tool versions
}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

