/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nf-core/oncotrseq: Fusion annotation Subworkflow
    - AGFusion (unless --skip_agfusion): effect on the protein, domains and figures of the fusions
      reported from the tools that give breakpoints: JAFFAL, FusionSeeker, LongGF, CTAT-LR-fusion
      and Stellerator
      (hg38 only)
    - Mitelman database (unless --skip_mitelman): known fusions, by pair of genes
    - FIGENO (unless --skip_figeno): coverage and split reads of each fusion reported from the
      same tools (hg38 only)
    - Makes the Fusion_detection section of the report: one tab per tool, with the timepoints of the
      sample one below the other, then with at least 2 tools the 'Fusion summary' tab: fusions
      reported by at least 2 of them, with the figures already made for their tabs
    - Publishes a table with the fusions of all the tools and all their annotations
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { AGFUSION_REFERENCES } from '../../../modules/local/AGFusion/main.nf'
include { AGFUSION_ANNOTATE   } from '../../../modules/local/AGFusion/main.nf'
include { MITELMAN_FUSIONS    } from '../../../modules/local/utils/mitelman_fusions.nf'
include { JAFFAL_FIGENO_INPUTS } from '../../../modules/local/JAFFAL/main.nf'
include { FIGENO_SV_FIGURE    } from '../../../modules/local/figeno/main.nf'
include { TEXT_FILE as FIGENO_FUSIONS } from '../../../modules/local/utils/text_file.nf'
include { TEXT_FILE as FIGENO_REGION  } from '../../../modules/local/utils/text_file.nf'
include { FUSION_FIGURES      } from '../../../modules/local/utils/fusion_figures.nf'
include { QUARTO_TABLE        } from '../../../modules/local/quarto/main.nf'
include { QUARTO_TEXT         } from '../../../modules/local/quarto/main.nf'
include { QUARTO_SECTION      } from '../../../modules/local/quarto/main.nf'
include { timepointRank       } from '../../../subworkflows/local/utils_nfcore_oncotrseq_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    HELPER FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// AGFusion reference files, by name of genome. The Ensembl release is the one of GENCODE 49, used by
// JAFFAL, so that both use the same genes. Ensembl data are free to use without restriction and the
// AGFusion database is published with AGFusion (MIT)
def agfusionReferences() {
    def ensembl = 'https://ftp.ensembl.org/pub/release-115'
    return [
        hg38: [
            species: 'homo_sapiens', release: 115, genome: 'GRCh38',
            files: [
                "${ensembl}/gtf/homo_sapiens/Homo_sapiens.GRCh38.115.gtf.gz"                 : '9b6e2a4cda2a01f6054a974428a7673c',
                "${ensembl}/fasta/homo_sapiens/cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz"      : '7c86214edbab4901521b8eb10addfd84',
                "${ensembl}/fasta/homo_sapiens/ncrna/Homo_sapiens.GRCh38.ncrna.fa.gz"        : 'd55d5d24b076b646e098de039aaf9c75',
                "${ensembl}/fasta/homo_sapiens/pep/Homo_sapiens.GRCh38.pep.all.fa.gz"        : 'a86f65f2dead5671f56b9fd91ef3bff7',
                'https://s3.amazonaws.com/agfusion/agfusion.homo_sapiens.115.db.gz'          : '292ad90f5ee99366e1a271ec16c2cf54'
            ]
        ]
    ]
}

def mitelmanUrl() { return 'https://storage.googleapis.com/mitelman-data-files/prod/mitelman_db.zip' }

// Read support threshold of the report, for all the tools. The files published for each tool are not
// filtered
def enoughReads(reads) { return reads >= params.fusion_min_reads.toString().toInteger() }

// Tools that give breakpoints. id: name of their results in the timepoints. tab: position in the report
def allBreakpointTools() {
    return [
        [id: 'jaffal',       name: 'JAFFAL',       tab: 1],
        [id: 'fusionseeker', name: 'FusionSeeker', tab: 2],
        [id: 'longgf',       name: 'LongGF',       tab: 3],
        [id: 'ctat_lr_fusion', name: 'CTAT-LR-fusion', tab: 4],
        [id: 'stellerator',  name: 'Stellerator',  tab: 5]
    ]
}
def breakpointTools() { return allBreakpointTools().findAll { tool -> !params["skip_${tool.id}"] } }

// Number of fusions with figures in the report, for each of these tools and timepoint. 0: no figure
def maxFigures() { return params.fusion_max_figures.toString().toInteger() }

// Immunoglobulin and T-cell receptor genes (IGHM, IGHV3-23, TRAC...) are named after their locus in
// FUSILLI and Mitelman (IGH, TRA), and the copies of DUX4 (DUX4L1...) after DUX4.
// Not to be mistaken for IGHMBP2, IGLL5, TRAF1...
// CTAT-LR-fusion has whole loci as genes, e.g. IGH@ or IGH-@-ext
def isReceptor(gene) {
    return gene ==~ /(IG[HKL]|TR[ABGD])[-.]?@.*/ || gene ==~ /(IG[HKL]|TR[ABGD])([VDJ]([0-9IVX]|P|A$|B$|OR).*|C([0-9].*|OR.*)?|G[1-4P].*|[MDE]|EP[0-9]|A[12])?/
}
def geneName(gene) {
    if (isReceptor(gene)) return gene.take(3)
    return gene ==~ /DUX4L\d+/ ? 'DUX4' : gene
}

// Name of a sample in the report: <sample>[_<timepoint>]
def fusionSampleLabel(sample, timepoint) { return timepoint ? "${sample}_${timepoint}".toString() : sample }

// Fusions of FUSILLI: list of [key, reads]. Its genes are in alphabetical order, not in the order of
// the fusion. key: names of both genes in alphabetical order, the same for all the tools
def fusilliFusions(results) {
    return results.readLines().findAll { line -> line.trim() }.collect { line ->
        def (_sample, gene1, gene2, reads) = line.split('\t') as List
        def names = [geneName(gene1), geneName(gene2)].sort()
        [genes: "${gene1}::${gene2}".toString(), name: names.join('::'), key: names.join('::'), oriented: false, reads: reads.toDouble().toInteger(), shown: enoughReads(reads.toDouble().toInteger())]
    }
}

// Fusions of JAFFAL, one per pair of breakpoints. JAFFAL reports many low confidence fusions: among
// those with enough reads, only those of high confidence and those already known are shown.
// COSMIC is only used through the output of JAFFAL, and not at all with --hide_cosmic
// genome: the one of the breakpoints
def jaffalFusions(results, genome) {
    // Columns are found by name, as they differ between versions of JAFFA
    return results.splitCsv(header: true, quote: '"').collect { row ->
        def (gene1, gene2) = row['fusion genes'].split(/:+/) as List
        def reads = row['spanning reads'].toInteger()
        def known = row.any { column, value -> column.startsWith('known') && value == 'Yes' && !(params.hide_cosmic && column.contains('cosmic')) }
        [
            genome: genome, gene1: gene1, gene2: gene2, genes: "${gene1}::${gene2}".toString(), oriented: true,
            name : "${geneName(gene1)}::${geneName(gene2)}".toString(),
            key  : [geneName(gene1), geneName(gene2)].sort().join('::'),
            chrom1: row.chrom1, base1: row.base1, chrom2: row.chrom2, base2: row.base2,
            strand1: row.strand1, strand2: row.strand2,
            junction1: row.base1, junction2: row.base2,   // breakpoints given to AGFusion
            id   : [gene1, row.base1, gene2, row.base2].join('|'),
            reads: reads, classification: row.classification, inframe: row.inframe, cosmic: row['known cosmic'] ?: '-',
            tier : row['cosmic tier'] ?: '-',   // of each gene in the Cancer Gene Census, e.g. Tier1::Tier1
            shown: enoughReads(reads) && (row.classification == 'HighConfidence' || known)
        ]
    }
}

// Fusions of FusionSeeker, LongGF, CTAT-LR-fusion or Stellerator, one per pair of breakpoints, from their 'oriented' output: 5'
// gene first if oriented. The junctions are the breakpoints, moved to the nearest exon boundary
def orientedFusions(results, genome) {
    return results.splitCsv(header: true, sep: '\t').collect { row ->
        def reads    = row.reads.toInteger()
        def names    = [geneName(row.gene1), geneName(row.gene2)]
        def oriented = row.oriented == 'yes'
        [
            genome: genome, gene1: row.gene1, gene2: row.gene2, genes: "${row.gene1}::${row.gene2}".toString(), oriented: oriented,
            name : (oriented ? names : names.sort(false)).join('::'),
            key  : names.sort(false).join('::'),
            chrom1: row.chrom1, base1: row.base1, chrom2: row.chrom2, base2: row.base2,
            strand1: row.strand1, strand2: row.strand2, junction1: row.junction1, junction2: row.junction2,
            id   : [row.gene1, row.junction1, row.gene2, row.junction2].join('|'),
            reads: reads, exon_boundaries: row.exon_boundaries == 'yes' ? 'Yes' : 'No', shown: enoughReads(reads),
            ffpm : row.ffpm, annotations: row.annotations   // only given by CTAT-LR-fusion
        ]
    }
}

// Same, from the id of the tool
def toolFusions(tool_id, results, genome) {
    return tool_id == 'jaffal' ? jaffalFusions(results, genome) : orientedFusions(results, genome)
}

// For the published table. Fusions of a timepoint, all tools together: list of
// [name, oriented, fusilli (reads), then the fusions of each tool of allBreakpointTools].
// A fusion is shown if at least one tool has enough support, with the reads of all the tools. The other
// tools tell A::B from B::A, not FUSILLI: its reads are then given for both
def mergedFusions(timepoint) {
    def fusilli = timepoint.fusilli
    def jaffal  = timepoint.jaffal
    def shown_by = allBreakpointTools().collectEntries { tool -> [(tool.id): timepoint[tool.id].findAll { it.shown }] }
    def keys = (shown_by.values().flatten()*.key + fusilli.findAll { enoughReads(it.reads) }*.key).unique()
    return keys.collectMany { key ->
        def reads  = fusilli.findAll { it.key == key }*.reads.sum()
        def calls  = shown_by.collectEntries { id, fusions -> [(id): fusions.findAll { it.key == key }] }
        // Found by another tool: the best supported fusion of JAFFAL is given even if it is not reported alone
        calls.jaffal = calls.jaffal ?: jaffal.findAll { it.key == key }.toSorted { a, b -> b.reads <=> a.reads }.take(1)
        def all    = calls.values().flatten()
        // The fusions whose genes could not be ordered go with the others of the same genes
        def order  = all.find { it.oriented }?.name
        def groups = all.groupBy { it.oriented || !order ? it.name : order }
        groups
            ? groups.collect { name, fusions ->
                [name: name, oriented: order != null, fusilli: reads] + calls.collectEntries { id, found -> [(id): found.intersect(fusions)] }
            }
            : [[name: key, oriented: false, fusilli: reads] + calls]
    }.toSorted { a, b -> support(b) <=> support(a) ?: a.name <=> b.name }
}
def support(fusion) {
    return ([fusion.fusilli ?: 0] + allBreakpointTools().collect { tool -> fusion[tool.id]*.reads.sum() ?: 0 }).max()
}

// Breakpoints reported for a sample, over all its timepoints and tools, best supported first
def reportedBreakpoints(timepoints) {
    return timepoints
        .collectMany { timepoint -> breakpointTools().collectMany { tool -> timepoint[tool.id].findAll { it.shown } } }
        .groupBy { [it.genome, it.id] }
        .collect { _key, fusions -> fusions[0] + [support: fusions*.reads.max()] }
        .toSorted { a, b -> b.support <=> a.support ?: a.id <=> b.id }
}

// Confidence of JAFFAL, best first. Any other class comes last, as the tools that have none
def confidenceRank(classification) {
    def rank = ['HighConfidence', 'MediumConfidence', 'LowConfidence', 'PotentialTransSplicing'].indexOf(classification)
    return rank < 0 ? 99 : rank
}

// Name of the figures of a tool. A fusion can be found by several of them
def figureLabel(sample, timepoint, tool) {
    return fusionSampleLabel(sample, timepoint.timepoint) + (tool.id == 'jaffal' ? '' : "_${tool.name}")
}

// Fusions reported from a tool for a timepoint, one per pair of genes, in the order of the report:
// confidence, supporting reads, known in COSMIC (not used with --hide_cosmic), entries in Mitelman.
// With several pairs of breakpoints: best confidence and total of the reads.
// figure: name of the figure made by FIGENO, as set by jaffal2fusions.py
def reportedFusions(sample, timepoint, mitelman, tool) {
    def label = figureLabel(sample, timepoint, tool)
    def order = { a, b -> a.rank <=> b.rank ?: b.reads <=> a.reads ?: b.cosmic <=> a.cosmic ?: b.entries <=> a.entries ?: a.id <=> b.id }
    return timepoint[tool.id].findAll { it.shown }.groupBy { it.genes }
        .collect { genes, fusions ->
            [
                id: genes, genes: genes, reads: fusions*.reads.sum(),
                rank   : fusions.collect { confidenceRank(it.classification) }.min(),
                cosmic : !params.hide_cosmic && fusions.any { it.cosmic == 'Yes' } ? 1 : 0,
                entries: mitelmanEntries(fusions[0], mitelman)[0]?.entries ?: 0,
                breakpoints: fusions.toSorted { a, b -> confidenceRank(a.classification) <=> confidenceRank(b.classification) ?: b.reads <=> a.reads ?: a.id <=> b.id },
                figure: "${label}_${fusions[0].gene1}-${fusions[0].gene2}".replaceAll(/[^A-Za-z0-9._-]/, '_')
            ]
        }
        .toSorted(order)
}

// The genome is set to hg38 in FIGENO_SV_FIGURE
def figenoAvailable(genome) { return genome == 'hg38' }
// genome: the one of the alignments. The breakpoints of CTAT-LR-fusion can be on another one
def drawable(fusion, genome) { return figenoAvailable(genome) && fusion.genome == genome }

// Same columns as in the csv of JAFFAL, only with the fusions to draw
def figenoCsv(fusions) {
    def columns = ['fusion genes', 'chrom1', 'base1', 'strand1', 'chrom2', 'base2', 'strand2', 'spanning reads', 'inframe', 'classification']
    return ([columns] + fusions.collect { fusion ->
        ["${fusion.gene1}::${fusion.gene2}", fusion.chrom1, fusion.base1, fusion.strand1, fusion.chrom2, fusion.base2, fusion.strand2, fusion.reads, fusion.inframe ?: '.', fusion.classification ?: '.']
    })*.join(',').join('\n') + '\n'
}

// Input of AGFusion for a sample: the breakpoints that are on a genome. The id is used in the names of the files
def agfusionInput(genome, timepoints) {
    return reportedBreakpoints(timepoints)
        .findAll { fusion -> fusion.genome == genome && fusion.oriented && !isReceptor(fusion.gene1) && !isReceptor(fusion.gene2) }
        .withIndex()
        .collect { fusion, i ->
            def id = "${i + 1}_${fusion.gene1}-${fusion.gene2}".replaceAll(/[^\w.-]/, '-')
            [id, fusion.gene1, fusion.junction1, fusion.gene2, fusion.junction2].join('\t')
        }
}

// Results of AGFusion by breakpoints, null if it has failed
def agfusionResults(summary) {
    return summary?.splitCsv(header: true, sep: '\t', quote: '"')?.collectEntries { row ->
        [([row.gene5, row.junction5, row.gene3, row.junction3].join('|')): row]
    }
}

// Effect of a fusion on the protein, or the reason why it is not known
def fusionEffect(fusion, annotations) {
    if (isReceptor(fusion.gene1) || isReceptor(fusion.gene2)) return 'Not applicable (immunoglobulin or T-cell receptor gene)'
    if (!fusion.oriented) return 'Not applicable (the genes are not joined in the same direction)'
    if (!agfusionReferences()[fusion.genome]) return "Not available for ${fusion.genome}".toString()
    def result = annotations?.get(fusion.id)
    if (!result)     return 'Not analysed (the analysis failed)'
    if (result.note) return "Not annotated (${result.note})".toString()
    if (result.effect.startsWith('Outside')) return 'No fusion protein predicted (breakpoint outside of the canonical transcript)'
    // Otherwise the parts of the genes at the junction, e.g. CDS-5UTR or exon-exon
    return result.effect.contains('frame') ? result.effect : "No fusion protein predicted (junction: ${result.effect})".toString()
}

// Fusions of the Mitelman database: [state, date, fusions: name -> [entries, diseases, pubmed]]
def mitelmanFusions(table) {
    def lines = table.readLines()
    return [
        state  : 'ok',
        date   : lines[0].tokenize(' ')[-1],
        fusions: lines.drop(2).collectEntries { line ->
            def (name, entries, diseases, pubmed) = line.split('\t', -1) as List
            [name, [name: name, entries: entries.toInteger(), diseases: diseases, pubmed: pubmed]]
        }
    ]
}

// Entries of the Mitelman database for a fusion, those of the same orientation first
def mitelmanEntries(fusion, mitelman) {
    def reversed = fusion.name.split('::').reverse().join('::')
    def entries  = [fusion.name, reversed].unique().collect { name -> mitelman.fusions?.get(name) }.findAll { it }
    return fusion.oriented ? entries : entries.toSorted { a, b -> b.entries <=> a.entries }
}

def mitelmanCell(fusion, mitelman) {
    if (mitelman.state != 'ok') return 'Not searched (the analysis failed)'
    def entries = mitelmanEntries(fusion, mitelman)
    if (!entries) return 'Not found'
    def best    = entries[0]
    // The name is given if it is not the one of the table: reversed, or IGH for IGHM
    def name    = best.name == fusion.genes ? '' : fusion.oriented && best.name != fusion.name ? " (reversed: ${best.name})" : " (${best.name})"
    def disease = best.diseases.split('; ')[0].replaceFirst(/ \(\d+\)$/, '')
    return "${best.entries} ${best.entries > 1 ? 'entries' : 'entry'}${name}, mainly ${disease}".toString()
}

// How CTAT-LR-fusion was run on a sample aligned to a genome, for the report
def ctatInputText(timepoints, genome) {
    def inputs = timepoints*.ctat_input.findAll { it }
    def reads  = inputs.findAll { it.mode == 'reads' }
    if (!inputs) return ''
    def text = !reads ? ' It used the alignments of the workflow.'
        : " It aligned the reads again${reads.size() < inputs.size() ? ' for some of the timepoints' : ''}, as the alignments of the workflow can't be used (${reads*.reason.unique().join('; ')})."
    def library = inputs[0].genome
    if (library != genome) text += " **The breakpoints are on ${library}, not on ${genome} as for the other tools**, so the reads are not drawn."
    return text.toString()
}

def toTable(rows) { return rows*.join('\t').join('\n') + '\n' }

// Tables of the report, one per tool and timepoint. There is at least one line, so that a timepoint that
// was not analysed can't be mistaken for one without fusion. rows: maps by name of column
def reportTable(columns, rows, note, hidden, why) {
    def lines = rows ?: [[Fusion: note ?: hidden ? 'No fusion with enough support' : 'No fusion detected']]
    if (hidden) lines = lines + [[Fusion: "${hidden} fusion(s) not shown (${why})"]]
    return toTable([columns] + lines.collect { cells -> columns.collect { column -> cells[column] ?: '-' } })
}

def fusilliTable(timepoint, mitelman) {
    def columns = ['Fusion', 'Supporting reads'] + (params.skip_mitelman ? [] : ['Mitelman'])
    def (shown, hidden) = timepoint.fusilli.split { enoughReads(it.reads) }
    def rows = shown.toSorted { a, b -> b.reads <=> a.reads ?: a.genes <=> b.genes }.collect { fusion ->
        ['Fusion': fusion.genes, 'Supporting reads': fusion.reads, 'Mitelman': mitelmanCell(fusion, mitelman)]
    }
    return reportTable(columns, rows, timepoint.fusilli_note, hidden.size(), "fewer than ${params.fusion_min_reads} reads")
}

// One line per pair of breakpoints, in the order of the figures
def breakpointTable(tool, sample, timepoint, annotations, mitelman) {
    def jaffal  = tool.id == 'jaffal'
    def columns = ['Fusion', 'Breakpoint 1', 'Breakpoint 2', 'Supporting reads'] + (jaffal ? ['Confidence', 'In frame'] : ['At exon boundaries'])
    if (!params.skip_mitelman) columns += ['Mitelman']
    if (jaffal && !params.hide_cosmic) columns += ['COSMIC', 'COSMIC tier']
    if (!params.skip_agfusion) columns += ['Predicted effect (AGFusion)', 'Protein length (AGFusion)', 'Pfam domains (AGFusion)']
    def hidden = timepoint[tool.id].findAll { !it.shown }
    def rows = reportedFusions(sample, timepoint, mitelman, tool).collectMany { it.breakpoints }.collect { fusion ->
        def result = annotations?.get(fusion.id)
        def length = result?.protein_length
        [
            'Fusion': fusion.genes, 'Breakpoint 1': "${fusion.chrom1}:${fusion.base1}", 'Breakpoint 2': "${fusion.chrom2}:${fusion.base2}",
            'Supporting reads': fusion.reads, 'Confidence': fusion.classification, 'In frame': fusion.inframe,
            'At exon boundaries': fusion.exon_boundaries,
            'Mitelman': mitelmanCell(fusion, mitelman), 'COSMIC': fusion.cosmic, 'COSMIC tier': fusion.tier,
            'Predicted effect (AGFusion)': params.skip_agfusion ? null : fusionEffect(fusion, annotations),
            'Protein length (AGFusion)'  : length && length != 'NA' ? "${length} aa" : null,
            'Pfam domains (AGFusion)'    : result?.domains
        ]
    }
    return reportTable(columns, rows, timepoint["${tool.id}_note"], hidden.size(), "fewer than ${params.fusion_min_reads} reads${jaffal ? ' or lower confidence' : ''}")
}

// Figures of the fusions of a timepoint: for each one, its reads (FIGENO) then its predicted protein
// (AGFusion, for each pair of breakpoints), or why there is no figure. figures: files by name.
// Returns [text, files], null if there is nothing to show
def figureFragment(tool, sample, timepoint, genome, annotations, mitelman, figures) {
    def reported = reportedFusions(sample, timepoint, mitelman, tool)
    def fusions  = reported.take(maxFigures())
    def others   = reported.drop(maxFigures())
    if (!fusions || (params.skip_figeno && params.skip_agfusion)) return null
    // Nothing to show for the genomes that have neither figures nor predicted proteins
    def drawn = { fusion -> drawable(fusion.breakpoints[0], genome) }
    if (!fusions.any { fusion -> drawn(fusion) || (!params.skip_agfusion && agfusionReferences()[fusion.breakpoints[0].genome]) }) return null
    def files = []
    def text  = fusions.collect { fusion ->
        def blocks = ["#### ${fusion.genes} {.unnumbered .unlisted}"]
        if (!params.skip_figeno && drawn(fusion)) {
            def reads = figures[fusion.figure]
            if (reads) files << reads
            blocks << (reads
                ? "![Reads aligned to both genes of ${fusion.genes}, with ${fusion.reads} supporting reads counted by ${tool.name}. From top to bottom: breakpoints found by ${tool.name}, coverage, split reads and genes (FIGENO)](${reads.name})"
                : '*The reads of this fusion could not be drawn by FIGENO.*')
        }
        if (!params.skip_agfusion) {
            fusion.breakpoints.each { pair ->
                def row     = annotations?.get(pair.id)
                def protein = row ? figures["${sample}_${row.id}".toString()] : null
                def where   = "${pair.chrom1}:${pair.junction1} and ${pair.chrom2}:${pair.junction2}"
                if (protein) files << protein
                blocks << (protein
                    ? "![Fusion protein predicted by AGFusion for the breakpoints ${where}: exons (${pair.gene1} in black, ${pair.gene2} in red) and Pfam domains. Transcripts ${row.transcript5} and ${row.transcript3}, ${row.effect}](${protein.name})"
                    : "*No AGFusion figure for the breakpoints ${where}: ${fusionEffect(pair, annotations)}.*")
            }
        }
        blocks.join('\n\n')
    }.join('\n\n')
    if (others) text += "\n\n*Figures are limited to the first ${maxFigures()} fusion(s) of the table. Without figures: ${others*.genes.join(', ')}.*"
    return ["\n${text}\n".toString(), files.unique()]
}

// 'Fusion summary' tab: fusions reported by at least 2 tools (shown in their tabs), by pair of genes whatever their
// order and breakpoints. Only if at least 2 tools are run
def summaryMinTools() { return 2 }
def summaryTab() { return [id: 'summary', name: 'Fusion summary', tab: 8] }
def summaryTools() { return [[id: 'fusilli', name: 'FUSILLI', tab: 0]] + breakpointTools() }
def hasSummary() { return summaryTools().size() >= summaryMinTools() }

// Tools that have analysed a timepoint: the others can't be compared
def comparedTools(timepoint) { return summaryTools().findAll { tool -> !timepoint["${tool.id}_note".toString()] } }

// Breakpoints closer than this are the same, as for the exon boundaries: when they are not on one, the tools can differ
// by a few bases
def samePair(a, b) {
    def near = { chrom_a, base_a, chrom_b, base_b ->
        chrom_a.replaceFirst(/^chr/, '') == chrom_b.replaceFirst(/^chr/, '') && Math.abs(base_a.toLong() - base_b.toLong()) <= 20
    }
    return a.genome == b.genome && (
        (near(a.chrom1, a.junction1, b.chrom1, b.junction1) && near(a.chrom2, a.junction2, b.chrom2, b.junction2)) ||
        (near(a.chrom1, a.junction1, b.chrom2, b.junction2) && near(a.chrom2, a.junction2, b.chrom1, b.junction1)))   // other order of the genes
}

// Fusions reported by at least 2 of the tools compared, those reported by most tools first: list of [name, found: ids of
// these tools, reads: tool id -> reads, breakpoints, pairs]
// reads: the same as in the tab of the tool. If it does not report the fusion, all the reads it has found (not enough
// reads, low confidence), or 0
// pairs: different pairs of breakpoints, those found by most tools first: list of [tools: ids, calls]
// breakpoints: 'Same' if all the tools that report the fusion with breakpoints have at least one pair in common
def commonFusions(timepoint, mitelman) {
    def tools = comparedTools(timepoint)
    def all   = tools.collectEntries { tool -> [(tool.id): timepoint[tool.id].groupBy { it.key }] }
    def keys  = all.values().collectMany { fusions -> fusions.findAll { _key, calls -> calls.any { it.shown } }.keySet() }
        .countBy { it }.findAll { _key, count -> count >= summaryMinTools() }.keySet()
    return keys.collect { key ->
        def found = tools*.id.findAll { id -> all[id][key]?.any { it.shown } }
        def with_breakpoints = found - 'fusilli'
        def calls = with_breakpoints
            .collectMany { id -> all[id][key].findAll { it.shown }.collect { it + [tool: id] } }
            .toSorted { a, b -> b.reads <=> a.reads ?: a.id <=> b.id ?: a.tool <=> b.tool }
        def pairs = []
        calls.each { call ->
            def pair = pairs.find { samePair(it.calls[0], call) }
            if (pair) pair.calls << call
            else pairs << [calls: [call]]
        }
        pairs = pairs
            .collect { pair -> pair + [tools: with_breakpoints.findAll { id -> pair.calls.any { it.tool == id } }] }
            .toSorted { a, b -> b.tools.size() <=> a.tools.size() ?: b.calls[0].reads <=> a.calls[0].reads ?: a.calls[0].id <=> b.calls[0].id }
        def genomes = calls*.genome.unique()
        def ordered = calls.find { it.oriented }
        def name    = ordered ? ordered.name : key
        def fusion  = [name: name, genes: name, key: key, oriented: ordered != null]
        fusion + [
            found      : found,
            reads      : tools.collectEntries { tool ->
                def of_tool = all[tool.id][key] ?: []
                [(tool.id): (tool.id in found ? of_tool.findAll { it.shown } : of_tool)*.reads.sum() ?: 0]
            },
            entries    : mitelmanEntries(fusion, mitelman)[0]?.entries ?: 0,
            pairs      : pairs,
            breakpoints: with_breakpoints.size() == 1 ? "Only given by ${toolNames(with_breakpoints)}".toString()
                : pairs[0].tools.size() == with_breakpoints.size() ? 'Same'
                : genomes.size() > 1 ? "Not comparable (on ${genomes.join(' and ')})".toString()
                : 'Different'
        ]
    }.toSorted { a, b -> b.found.size() <=> a.found.size() ?: b.reads.values().max() <=> a.reads.values().max() ?: b.entries <=> a.entries ?: a.name <=> b.name }
}

// Pairs of breakpoints given for a fusion of the summary: some have many
def summaryPairs(fusion) { return fusion.pairs.take(5) }

// Call with the positions in the order of the genes in the name of the fusion, if there is one
def pairCall(fusion, pair) { return pair.calls.find { it.oriented && it.name == fusion.name } ?: pair.calls[0] }

def toolNames(ids) { return allBreakpointTools().findAll { it.id in ids }*.name.join(', ') }

def summaryTable(timepoint, mitelman) {
    def tools   = comparedTools(timepoint)
    def columns = ['Fusion', 'Reported by'] + tools.collect { "${it.name} reads".toString() } + ['Breakpoints', 'Position of the breakpoints'] + (params.skip_mitelman ? [] : ['Mitelman'])
    def rows    = commonFusions(timepoint, mitelman).collect { fusion ->
        def others    = fusion.pairs.size() - summaryPairs(fusion).size()
        def positions = summaryPairs(fusion).collect { pair ->
            def call = pairCall(fusion, pair)
            "${call.chrom1}:${call.junction1} and ${call.chrom2}:${call.junction2} (${toolNames(pair.tools)})".toString()
        } + (others ? ["${others} other(s)".toString()] : [])
        ['Fusion': fusion.name, 'Reported by': "${fusion.found.size()} of ${tools.size()} tools".toString(), 'Breakpoints': fusion.breakpoints, 'Position of the breakpoints': positions.join('; '), 'Mitelman': mitelmanCell(fusion, mitelman)] +
            tools.collectEntries { tool -> [("${tool.name} reads".toString()): fusion.reads[tool.id].toString()] }   // text: 0 would be replaced by -
    }
    def note = tools.size() < summaryMinTools() ? "Not compared (fewer than ${summaryMinTools()} tools)".toString() : "No fusion reported by at least ${summaryMinTools()} tools".toString()
    return reportTable(columns, rows, note, 0, '')
}

// Tools compared for a timepoint, and why the others are not
def summaryToolsText(timepoint) {
    def compared = comparedTools(timepoint)
    def others   = summaryTools() - compared
    return "Tools compared: ${compared*.name.join(', ') ?: 'none'}." +
        (others ? " **Not compared:** ${others.collect { tool -> "${tool.name}, ${timepoint["${tool.id}_note".toString()].uncapitalize()}" }.join('; ')}." : '')
}

// Figures of the fusions of the summary, among those already made for the tabs of the tools: nothing is drawn again.
// The reads are the same for all the tools: they are only given again for the breakpoints that are not on the figure of
// another tool. Only for the fusions that have figures in the tab of at least one tool. Same output as figureFragment
def summaryFragment(sample, timepoint, genome, annotations, mitelman, figures) {
    def reported = breakpointTools().collectEntries { tool -> [(tool.id): reportedFusions(sample, timepoint, mitelman, tool)] }
    def first    = reported.values().collectMany { it.take(maxFigures()) }.collect { it.breakpoints[0].key } as Set
    def (fusions, others) = commonFusions(timepoint, mitelman).split { it.key in first }
    if (!fusions || maxFigures() == 0 || (params.skip_figeno && params.skip_agfusion)) return null
    if (!fusions.any { fusion -> fusion.pairs.any { pair -> drawable(pair.calls[0], genome) || (!params.skip_agfusion && agfusionReferences()[pair.calls[0].genome]) } }) return null
    def files = []
    def text  = fusions.collect { fusion ->
        def blocks = ["#### ${fusion.name} {.unnumbered .unlisted}"]
        if (!params.skip_figeno) {
            // Figures of this fusion, with their pairs of breakpoints. A tool can have several, e.g. for IGHM and IGHG1
            def drawn = breakpointTools().collectMany { tool ->
                reported[tool.id].findAll { it.breakpoints[0].key == fusion.key && figures[it.figure] }.collect { found ->
                    def ids = found.breakpoints*.id
                    [tool: tool, figure: figures[found.figure], reads: found.reads, pairs: fusion.pairs.findIndexValues { pair -> pair.calls.any { it.tool == tool.id && it.id in ids } }]
                }
            }.toSorted { a, b -> b.pairs.size() <=> a.pairs.size() }
            def seen = [] as Set
            summaryPairs(fusion).eachWithIndex { pair, i ->
                def best = (i as Long) in seen ? null : drawn.find { (i as Long) in it.pairs }
                if (!best) return
                seen.addAll(best.pairs)
                files << best.figure
                blocks << "![Reads aligned to both genes of ${fusion.name}, with ${best.reads} supporting reads counted by ${best.tool.name}. From top to bottom: breakpoints found by ${best.tool.name}, coverage, split reads and genes (FIGENO)](${best.figure.name})"
            }
            if (!seen && fusion.pairs.any { drawable(it.calls[0], genome) }) blocks << "*The reads of this fusion could not be drawn by FIGENO.*"
        }
        if (!params.skip_agfusion) {
            summaryPairs(fusion).each { pair ->
                def protein = { call -> annotations?.get(call.id) ? figures["${sample}_${annotations[call.id].id}".toString()] : null }
                def call    = pair.calls.find { protein(it) } ?: pairCall(fusion, pair)
                def where   = "${call.chrom1}:${call.junction1} and ${call.chrom2}:${call.junction2} (${toolNames(pair.tools)})"
                def figure  = protein(call)
                if (figure) {
                    def row = annotations[call.id]
                    files << figure
                    blocks << "![Fusion protein predicted by AGFusion for the breakpoints ${where}: exons (${call.gene1} in black, ${call.gene2} in red) and Pfam domains. Transcripts ${row.transcript5} and ${row.transcript3}, ${row.effect}](${figure.name})"
                } else {
                    blocks << "*No AGFusion figure for the breakpoints ${where}: ${fusionEffect(call, annotations)}.*"
                }
            }
        }
        blocks.join('\n\n')
    }.join('\n\n')
    if (others) text += "\n\n*Figures are limited to the first ${maxFigures()} fusion(s) of each tool. Without figures: ${others*.name.join(', ')}.*"
    return ["\n${text}\n".toString(), files.unique()]
}

// Published file: everything that is known on each fusion reported, one line per timepoint and pair of
// breakpoints (for FusionSeeker, LongGF and Stellerator, moved to the nearest exon boundary). breakpoint_genome is the one of
// the alignments, but for the fusions of CTAT-LR-fusion if it had to align the reads again
def annotatedFusions(sample, timepoints, annotations, mitelman) {
    def columns = ['sample', 'timepoint', 'fusion', 'fusilli_reads', 'gene1', 'breakpoint1', 'gene2', 'breakpoint2', 'breakpoint_genome', 'jaffal_reads', 'jaffal_confidence', 'jaffal_inframe']
    if (!params.skip_fusionseeker) columns += ['fusionseeker_reads', 'fusionseeker_exon_boundaries']
    if (!params.skip_longgf) columns += ['longgf_reads', 'longgf_exon_boundaries']
    if (!params.skip_ctat_lr_fusion) columns += ['ctat_lr_fusion_reads', 'ctat_lr_fusion_ffpm', 'ctat_lr_fusion_exon_boundaries', 'ctat_lr_fusion_annotations']
    if (!params.skip_stellerator) columns += ['stellerator_reads', 'stellerator_exon_boundaries']
    if (!params.hide_cosmic)   columns += ['jaffal_known_cosmic', 'jaffal_cosmic_tier']
    if (!params.skip_agfusion) columns += ['agfusion_effect', 'agfusion_transcript1', 'agfusion_transcript2', 'agfusion_protein_length', 'agfusion_pfam_domains']
    if (!params.skip_mitelman) columns += ['mitelman_fusion', 'mitelman_entries', 'mitelman_diseases', 'mitelman_pubmed', 'mitelman_date']
    def rows = timepoints.collectMany { timepoint ->
        mergedFusions(timepoint).collectMany { fusion ->
            def entry = mitelmanEntries(fusion, mitelman)[0]
            def calls = allBreakpointTools().collectMany { tool -> fusion[tool.id] }*.id.unique()
            (calls ?: [null]).collect { id ->
                def jaffal = fusion.jaffal.find { it.id == id }
                def seeker = fusion.fusionseeker.find { it.id == id }
                def longgf = fusion.longgf.find { it.id == id }
                def ctat   = fusion.ctat_lr_fusion.find { it.id == id }
                def stell  = fusion.stellerator.find { it.id == id }
                def call   = jaffal ?: seeker ?: longgf ?: ctat ?: stell
                def result = annotations?.get(id)
                def cells  = [
                    sample: sample, timepoint: timepoint.timepoint, fusion: fusion.name, fusilli_reads: fusion.fusilli,
                    mitelman_fusion: entry?.name, mitelman_entries: entry?.entries, mitelman_diseases: entry?.diseases,
                    mitelman_pubmed: entry?.pubmed, mitelman_date: mitelman.date
                ]
                if (call) cells += [
                    gene1: call.gene1, breakpoint1: "${call.chrom1}:${call.junction1}",
                    gene2: call.gene2, breakpoint2: "${call.chrom2}:${call.junction2}", breakpoint_genome: call.genome,
                    jaffal_reads: jaffal?.reads, jaffal_confidence: jaffal?.classification, jaffal_inframe: jaffal?.inframe,
                    jaffal_known_cosmic: jaffal?.cosmic, jaffal_cosmic_tier: jaffal?.tier,
                    fusionseeker_reads: seeker?.reads, fusionseeker_exon_boundaries: seeker?.exon_boundaries,
                    longgf_reads: longgf?.reads, longgf_exon_boundaries: longgf?.exon_boundaries,
                    ctat_lr_fusion_reads: ctat?.reads, ctat_lr_fusion_ffpm: ctat?.ffpm,
                    ctat_lr_fusion_exon_boundaries: ctat?.exon_boundaries, ctat_lr_fusion_annotations: ctat?.annotations,
                    stellerator_reads: stell?.reads, stellerator_exon_boundaries: stell?.exon_boundaries,
                    agfusion_effect: jaffal?.shown || seeker || longgf || ctat || stell ? fusionEffect(call, annotations) : null,
                    agfusion_transcript1: result?.transcript5, agfusion_transcript2: result?.transcript3,
                    agfusion_protein_length: result?.protein_length, agfusion_pfam_domains: result?.domains
                ]
                columns.collect { column -> cells[column] ?: 'NA' }
            }
        }
    }
    return toTable([columns] + rows)
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    MAIN FUSION ANNOTATION WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow FUSION_ANNOTATION {
    take:
    ch_results   // [ meta (id, timepoint, ref_name), fusilli, fusilli_note, jaffal, jaffal_note, fusionseeker,
                 // fusionseeker_note, longgf, longgf_note, ctat, ctat_note, ctat_input, stellerator, stellerator_note ] for every sample and
                 // timepoint. fusilli, jaffal, fusionseeker, longgf, ctat, stellerator: files of the tools, null if there is
                 // none. *_note: why there is no result, null if the tool has run.
                 // ctat_input: [mode (bam or reads), genome, reason], null if not known
    ch_calls     // [ meta, tool, genome, results ] same results of the tools that give breakpoints, each one as soon as
                 // it is available. genome: the one of the breakpoints
    ch_bam       // [ meta (id, timepoint), bam, bai ] sorted and indexed alignments
    ch_gtf       // [ sample, gtf ] annotation of the samplesheet, only used to know where the genes are

    main:
    ch_versions = Channel.empty()

    // One item per sample, with its timepoints in order
    ch_samples = ch_results
        .map { meta, fusilli, fusilli_note, jaffal, jaffal_note, fusionseeker, fusionseeker_note, longgf, longgf_note, ctat, ctat_note, ctat_input, stellerator, stellerator_note ->
            tuple(meta.id.toString(), meta.ref_name, [
                timepoint: meta.timepoint ? meta.timepoint.toString() : null,   // empty list without --downsamp
                fusilli  : fusilli ? fusilliFusions(fusilli) : [], fusilli_note: fusilli_note,
                jaffal   : jaffal  ? jaffalFusions(jaffal, meta.ref_name) : [], jaffal_note : jaffal_note,
                fusionseeker: fusionseeker ? orientedFusions(fusionseeker, meta.ref_name) : [], fusionseeker_note: fusionseeker_note,
                longgf   : longgf  ? orientedFusions(longgf, meta.ref_name) : [], longgf_note : longgf_note,
                ctat_lr_fusion: ctat ? orientedFusions(ctat, ctat_input.genome) : [], ctat_lr_fusion_note: ctat_note, ctat_input: ctat_input,
                stellerator: stellerator ? orientedFusions(stellerator, meta.ref_name) : [], stellerator_note: stellerator_note
            ])
        }
        .groupTuple(by: [0, 1])
        .map { sample, genome, timepoints ->
            tuple(sample, genome, timepoints.toSorted { a, b -> timepointRank(a.timepoint) <=> timepointRank(b.timepoint) })
        }

    // -------------------------------------------------------------------------
    // AGFusion, once per sample: its results only depend on the breakpoints, not on the timepoint
    // -------------------------------------------------------------------------
    ch_agfusion_summary = Channel.empty()
    ch_agfusion_figures = Channel.empty()
    if (!params.skip_agfusion && breakpointTools()) {
        ch_samples
            .flatMap { sample, genome, timepoints -> reportedBreakpoints(timepoints)*.genome.unique() }
            .unique()
            .filter { genome -> !agfusionReferences()[genome] }
            .subscribe { genome -> log.warn "AGFusion skipped for the breakpoints on ${genome}: only available for ${agfusionReferences().keySet().join(' and ')}." }

        ch_agfusion_in = ch_samples
            .flatMap { sample, _genome, timepoints -> agfusionReferences().keySet().collect { genome -> tuple(sample, genome, agfusionInput(genome, timepoints)) } }
            .filter { sample, genome, lines -> lines }

        // Reference files: --agfusion_refs, or downloaded once, and only if there is a fusion to annotate
        ch_agfusion_refs = ch_agfusion_in
            .map { sample, genome, lines -> genome }
            .unique()
            .branch { genome ->
                def ref   = agfusionReferences()[genome]
                def name  = "${ref.species}_${ref.release}"
                def store = "${params.agfusion_refs ?: params.reference_cache_dir + '/agfusion_refs'}/${name}"
                stored: params.agfusion_refs || (file("${store}.complete").exists() && file(store).exists())
                    return tuple(genome, ref.species, ref.release, file(store, checkIfExists: true))
                missing: true
                    return tuple(ref.species, ref.release, ref.genome,
                        ref.files.collect { url, md5 -> "${md5}  ${url.tokenize('/')[-1]}" }.join('\n'),
                        ref.files.keySet().collect { url -> file(url) })
            }
        ch_agfusion_refs.missing.subscribe {
            log.info "Downloading the AGFusion reference files (0.3 GB, 3.4 GB once prepared) to ${params.reference_cache_dir}/agfusion_refs. This is only done once."
        }
        AGFUSION_REFERENCES(ch_agfusion_refs.missing)

        AGFUSION_ANNOTATE(
            ch_agfusion_in
                .collectFile { sample, genome, lines ->
                    ["${sample}@${genome}.tsv", (['id\tgene5\tjunction5\tgene3\tjunction3'] + lines).join('\n') + '\n']
                }
                .map { table ->
                    def (sample, genome) = table.baseName.split('@(?=[^@]*$)') as List
                    tuple(genome, [id: sample], table)
                }
                .combine(
                    ch_agfusion_refs.stored.mix(AGFUSION_REFERENCES.out.references.map { species, release, refs, complete ->
                        tuple(agfusionReferences().find { genome, ref -> ref.species == species && ref.release == release }.key, species, release, refs)
                    }), by: 0)
                .map { genome, meta, table, species, release, refs -> tuple(meta, table, species, release, refs) }
        )
        ch_agfusion_summary = AGFUSION_ANNOTATE.out.summary.map { meta, summary -> tuple(meta.id, summary) }
        ch_agfusion_figures = AGFUSION_ANNOTATE.out.figures.map { meta, figures -> tuple(meta.id, figures) }
        ch_versions         = ch_versions.mix(AGFUSION_ANNOTATE.out.versions.first())
    }

    // -------------------------------------------------------------------------
    // Mitelman database: --mitelman_db, or downloaded once
    // -------------------------------------------------------------------------
    ch_mitelman = Channel.value([state: 'skipped'])
    if (!params.skip_mitelman) {
        def stored = file("${params.reference_cache_dir}/mitelman/mitelman_fusions.tsv")
        if (params.mitelman_db || !stored.exists()) {
            MITELMAN_FUSIONS(Channel.of(params.mitelman_db ? file(params.mitelman_db, checkIfExists: true) : file(mitelmanUrl())))
            ch_mitelman_table = MITELMAN_FUSIONS.out.fusions
        } else {
            ch_mitelman_table = Channel.of(stored)
        }
        ch_mitelman = ch_mitelman_table.map { table -> mitelmanFusions(table) }.ifEmpty([state: 'failed']).first()
    }

    // -------------------------------------------------------------------------
    // FIGENO, one task per fusion: it would otherwise draw all of them at the same time, whatever the
    // number of CPUs, and it reads all the alignments of the region. Only the fusions with figures in
    // the report (--fusion_max_figures) are drawn. Each tool is drawn as soon as it has finished with a
    // timepoint, without waiting for the other tools and samples: collectFile can't be used here
    // -------------------------------------------------------------------------
    ch_read_figures = Channel.empty()
    if (!params.skip_figeno && breakpointTools() && maxFigures() > 0) {
        ch_calls
            .map { meta, tool, genome, results -> meta.ref_name }
            .unique()
            .filter { genome -> !figenoAvailable(genome) }
            .subscribe { genome -> log.warn "FIGENO skipped for the samples aligned to ${genome}: only available for hg38." }

        // One csv per timepoint and tool, named <sample>[_<timepoint>][_<tool>], without tool for JAFFAL.
        // The fusions are chosen as for the report (see figureFragment)
        FIGENO_FUSIONS(
            ch_calls
                .combine(ch_mitelman)
                .map { meta, tool_id, genome, results, mitelman ->
                    def tool      = breakpointTools().find { it.id == tool_id }
                    def sample    = meta.id.toString()
                    def timepoint = [timepoint: meta.timepoint ? meta.timepoint.toString() : null, (tool_id): toolFusions(tool_id, results, genome)]
                    def fusions   = reportedFusions(sample, timepoint, mitelman, tool).take(maxFigures())
                        .collectMany { it.breakpoints }
                        .findAll { drawable(it, meta.ref_name) }
                    def label     = figureLabel(sample, timepoint, tool)
                    tuple([sample: sample, tool: tool_id, bam: fusionSampleLabel(sample, timepoint.timepoint), id: label], "${label}.csv".toString(), fusions)
                }
                .filter { meta, name, fusions -> fusions }
                .map { meta, name, fusions -> tuple(meta, name, figenoCsv(fusions)) }
        )

        JAFFAL_FIGENO_INPUTS(
            FIGENO_FUSIONS.out.file
                .map { meta, csv -> tuple(meta.sample, meta, csv) }
                .combine(ch_gtf, by: 0)
                .map { _sample, meta, csv, gtf -> tuple(meta, csv, gtf) }
        )

        // One file per fusion. FIGENO_SV_FIGURE needs 'fusions' in its name
        FIGENO_REGION(
            JAFFAL_FIGENO_INPUTS.out.regions
                .flatMap { meta, regions ->
                    regions.readLines().findAll { line -> line && !line.startsWith('#') }.collect { line ->
                        tuple(meta, "${line.tokenize(' ')[0]}_fusions.txt".toString(), line + '\n')
                    }
                }
        )

        FIGENO_SV_FIGURE(
            FIGENO_REGION.out.file
                .map { meta, regions -> tuple(meta.id, meta, regions) }
                .combine(JAFFAL_FIGENO_INPUTS.out.vcf.map { meta, vcf -> tuple(meta.id, vcf) }, by: 0)
                .map { _label, meta, regions, vcf -> tuple(meta.bam, meta, regions, vcf) }
                .combine(ch_bam.map { meta, bam, bai -> tuple(fusionSampleLabel(meta.id.toString(), meta.timepoint), bam, bai) }, by: 0)
                .map { label, meta, regions, vcf, bam, bai -> tuple(meta, bam, bai, vcf, regions) }
        )

        ch_read_figures = FIGENO_SV_FIGURE.out.figure.map { meta, figure -> tuple(meta.sample, figure) }
        ch_versions     = ch_versions
            .mix(JAFFAL_FIGENO_INPUTS.out.versions.first())
            .mix(FIGENO_SV_FIGURE.out.versions.first())
    }

    ch_annotated = ch_samples
        .join(ch_agfusion_summary, remainder: true)
        .combine(ch_mitelman)
        .map { sample, genome, timepoints, summary, mitelman -> tuple(sample, genome, timepoints, agfusionResults(summary), mitelman) }

    // Table with all the annotations, for all the tools together, e.g. Samp1_annotated-fusions.tsv
    ch_annotated
        .collectFile(storeDir: "${params.outdir}/reports/fusion_detection") { sample, genome, timepoints, annotations, mitelman ->
            ["${sample}_annotated-fusions.tsv", annotatedFusions(sample, timepoints, annotations, mitelman)]
        }

    // -------------------------------------------------------------------------
    // Report: one section per sample, from ordered fragments:
    //   open tabset | FUSILLI tab: timepoint title, table | ... | tabs of the other tools: timepoint title,
    //   table, figures | ... | Fusion summary tab: same | close tabset
    // Their position is in meta: tab (0 FUSILLI, then as in allBreakpointTools, 8 summary, 9 close), rank (timepoint) and part (1 text,
    // 2 table, 3 figures). The Quarto module is used as it is
    // -------------------------------------------------------------------------
    def report_section = 'Fusion_detection'

    def fusilli_text = (params.fusilli_list
        ? "FUSILLI looks for fusions between any two genes of ${file(params.fusilli_list).name}."
        : "FUSILLI looks for its known B-ALL fusions.") + " It does not tell the order of the genes, which are in alphabetical order."
    // Sorting and annotation, the same for all these tools but COSMIC, which is only given by JAFFAL
    def sorted_by = { tool ->
        def criteria = (tool.id == 'jaffal' ? ['confidence'] : []) + ['supporting reads'] +
            (tool.id == 'jaffal' && !params.hide_cosmic ? ['presence in COSMIC'] : []) + (params.skip_mitelman ? [] : ['number of entries in Mitelman'])
        (params.skip_agfusion ? '' : ' AGFusion predicts the fusion protein from the canonical transcript of each gene (Ensembl): a prediction does not show that the protein exists.') +
            " Fusions are sorted by ${criteria.join(', ')}." +
            (maxFigures() > 0 ? '' : ' Figures were turned off (fusion_max_figures parameter).')
    }
    def oriented_text = " The order 5' then 3' of the genes was found from the supporting reads." +
        (params.skip_agfusion ? '' : ' The breakpoints were moved to the nearest exon boundary, if within 20 bases, for AGFusion.')
    def tool_texts = [
        jaffal      : "JAFFAL looks for fusions between any genes, given in the order 5' then 3'. Only those of high confidence or already known are shown.",
        fusionseeker: "FusionSeeker looks for fusions between any genes, and gives no confidence." + oriented_text,
        longgf      : "LongGF looks for fusions between protein-coding, immunoglobulin and T-cell receptor genes, and gives no confidence." + oriented_text,
        ctat_lr_fusion: "CTAT-LR-fusion looks for fusions between any genes, given in the order 5' then 3'. It only gives those that pass its filters (such as the known artefacts and fusions of normal tissues), and gives no confidence.",
        stellerator : "Stellerator only looks for the fusions of a list (${file(params.stellerator_list).name}), and gives no confidence. The reads of both strands were counted together." + oriented_text
    ]
    // The tabs of the tools that were not run are kept, to say so
    def tabs = allBreakpointTools().collect { tool ->
        def skipped = params["skip_${tool.id}"]
        tool + [skipped: skipped, text: skipped ? "${tool.name} was not run (skip_${tool.id} parameter)." : tool_texts[tool.id] + sorted_by(tool)]
    }

    // FUSILLI and Stellerator only look for some fusions: 0 read can mean that they have not looked for it
    def limited = ["FUSILLI for ${params.fusilli_list ? "the genes of ${file(params.fusilli_list).name}" : 'known B-ALL fusions'}"] +
        (params.skip_stellerator ? [] : ["Stellerator for those of ${file(params.stellerator_list).name}"])
    def summary_text = "Fusions reported by at least ${summaryMinTools()} tools, thus shown in their tabs, and supporting reads counted by each tool. They are compared by pair of genes, whatever the order of the genes and the breakpoints. " +
        "**A fusion that is not here can still be real: see the tabs of the tools.** 0 read: not found by the tool, or not looked for, as some of them only look for some fusions (${limited.join(', ')}). " +
        "A tool can also have found reads without reporting the fusion (fewer than ${params.fusion_min_reads} reads, or low confidence for JAFFAL). " +
        "Breakpoints are the same if all the tools that report the fusion have at least one pair of breakpoints in common, within 20 bases. FUSILLI is not used for this, as it gives no breakpoint." +
        (maxFigures() > 0 ? ' The figures are those of the other tabs.' : ' Figures were turned off (fusion_max_figures parameter).')

    ch_texts = ch_samples
        .flatMap { sample, genome, timepoints ->
            def titles = timepoints.withIndex().collectMany { timepoint, i ->
                def label = fusionSampleLabel(sample, timepoint.timepoint)
                def title = timepoint.timepoint ? "\n### ${timepoint.timepoint} {.unnumbered .unlisted}\n" : ''
                def no_figures = figenoAvailable(genome) ? '' : " Figures and predicted proteins are not available for ${genome}."
                def tool_notes = { tool -> tool.skipped ? '' : tool.id == 'ctat_lr_fusion' ? ctatInputText(timepoints, genome) : no_figures }
                [
                    [tab: 0, label: label, rank: timepointRank(timepoint.timepoint), text: (i == 0 ? "::: {.panel-tabset}\n\n## FUSILLI\n\n${fusilli_text}\n" : '') + title]
                ] + tabs.collect { tool ->
                    [tab: tool.tab, label: label, rank: timepointRank(timepoint.timepoint), text: (i == 0 ? "\n## ${tool.name}\n\n${tool.text}${tool_notes(tool)}\n" : '') + (tool.skipped ? '' : title)]
                } + (hasSummary()
                    ? [[tab: summaryTab().tab, label: label, rank: timepointRank(timepoint.timepoint), text: (i == 0 ? "\n## ${summaryTab().name}\n\n${summary_text}\n" : '') + title + "\n${summaryToolsText(timepoint)}\n"]]
                    : [])
            }
            (titles.findAll { it.text } + [[tab: 9, label: sample, rank: 0, text: "\n:::\n"]]).collect { fragment ->
                tuple([id: sample, tab: fragment.tab, rank: fragment.rank, label: fragment.label, part: 1], fragment.text.toString(), report_section, "${fragment.label}-tab${fragment.tab}-text".toString())
            }
        }

    QUARTO_TEXT(ch_texts)

    // Files named <sample or sample_timepoint>@<tab>.tsv
    ch_table_files = ch_annotated
        .flatMap { sample, genome, timepoints, annotations, mitelman ->
            timepoints.collectMany { timepoint ->
                def meta = [id: sample, rank: timepointRank(timepoint.timepoint), label: fusionSampleLabel(sample, timepoint.timepoint), part: 2]
                def tables = [tuple("${meta.label}@fusilli.tsv".toString(), meta + [tab: 0], fusilliTable(timepoint, mitelman))]
                tables + breakpointTools().collect { tool ->
                    tuple("${meta.label}@${tool.id}.tsv".toString(), meta + [tab: tool.tab], breakpointTable(tool, sample, timepoint, annotations, mitelman))
                } + (hasSummary() ? [tuple("${meta.label}@${summaryTab().id}.tsv".toString(), meta + [tab: summaryTab().tab], summaryTable(timepoint, mitelman))] : [])
            }
        }

    QUARTO_TABLE(
        ch_table_files
            .collectFile { name, meta, table -> [name, table] }
            .map { table -> tuple(table.name, table) }
            .join(ch_table_files.map { name, meta, table -> tuple(name, meta) })
            .map { name, table, meta ->
                def tool = meta.tab == 0 ? 'FUSILLI' : meta.tab == summaryTab().tab ? "at least ${summaryMinTools()} tools" : allBreakpointTools().find { it.tab == meta.tab }.name
                tuple(meta, table, "Fusions of ${meta.label} found by ${tool}, supported by at least ${params.fusion_min_reads} read(s)${meta.tab == summaryTab().tab ? ' of each of them' : ''}".toString(), true, report_section, "${meta.label}-tab${meta.tab}-table".toString())
            }
    )

    // Figures of all the timepoints of each sample, by name
    ch_figures = ch_read_figures
        .mix(ch_agfusion_figures)
        .groupTuple()
        .map { sample, figures -> tuple(sample, figures.flatten().collectEntries { figure -> [(figure.baseName): figure] }) }

    FUSION_FIGURES(
        ch_annotated
            .join(ch_figures, remainder: true)
            .flatMap { sample, genome, timepoints, annotations, mitelman, figures ->
                [timepoints, breakpointTools() + (hasSummary() ? [summaryTab()] : [])].combinations().collect { timepoint, tool ->
                    def label    = fusionSampleLabel(sample, timepoint.timepoint)
                    def fragment = tool.id == summaryTab().id
                        ? summaryFragment(sample, timepoint, genome, annotations, mitelman, figures ?: [:])
                        : figureFragment(tool, sample, timepoint, genome, annotations, mitelman, figures ?: [:])
                    fragment
                        ? tuple([id: sample, tab: tool.tab, rank: timepointRank(timepoint.timepoint), label: label, part: 3], fragment[1], fragment[0], "${label}-${report_section}-tab${tool.tab}-figures".toString())
                        : null
                }.findAll { it }
            }
    )

    ch_section_text = ch_mitelman.map { mitelman ->
        "Only fusions supported by at least ${params.fusion_min_reads} read(s) of the tool are shown." + (mitelman.state != 'ok'
            ? ''
            : " Known fusions: Mitelman Database of Chromosome Aberrations and Gene Fusions in Cancer (files of ${mitelman.date}). Mitelman F, Johansson B, Mertens F and Paulsson K (Eds.), <https://mitelmandatabase.isb-cgc.org>, CC BY 4.0. A fusion that is not found is not necessarily benign.")
    }

    QUARTO_SECTION(
        QUARTO_TEXT.out.quarto_text
            .mix(QUARTO_TABLE.out.quarto_table)
            .map { meta, section, inputs -> tuple(meta.id, meta, inputs) }
            .mix(FUSION_FIGURES.out.fragment.map { meta, inputs -> tuple(meta.id, meta, inputs) })
            .groupTuple()
            .combine(ch_section_text)
            .map { sample, positions, inputs, text ->
                def sorted = [positions, inputs].transpose().toSorted { a, b ->
                    a[0].tab <=> b[0].tab ?: a[0].rank <=> b[0].rank ?: a[0].label <=> b[0].label ?: a[0].part <=> b[0].part
                }
                tuple([id: sample], report_section, sorted.collect { it[1] }, text.toString())
            }
    )

    ch_versions = ch_versions
        .mix(QUARTO_TABLE.out.versions.first())
        .mix(QUARTO_SECTION.out.versions.first())

    emit:
    section  = QUARTO_SECTION.out.quarto_section   // One Quarto section per sample, with all its timepoints
    versions = ch_versions                         // All tool versions
}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
