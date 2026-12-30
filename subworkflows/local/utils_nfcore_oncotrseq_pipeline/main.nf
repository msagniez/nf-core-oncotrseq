//
// Subworkflow with functionality specific to the nf-core/oncotrseq pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { samplesheetToList         } from 'plugin/nf-schema'
include { completionEmail           } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { imNotification            } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'
include { SAMTOOLS_FAIDX as SAMTOOLS_FAIDX_GENOME  } from '../../../modules/local/samtools/main.nf'    // indexes the alignment genome (--genome / ref_genome column)
include { SAMTOOLS_FAIDX as SAMTOOLS_FAIDX_CLASSIF } from '../../../modules/local/samtools/main.nf'    // indexes the classification reference (ref_classif column)

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// File extensions used to decide whether an input row is raw reads (fastq)
// or an already-quantified matrix. No basecalling happens in this pipeline,
// so this is purely a routing decision for downstream classification.
//
// `input_file` in the samplesheet may point to either:
//   - a single fastq file (matched against FASTQ_EXTENSIONS_REGEX), or
//   - a directory containing one or more fastq files, or
//   - a single matrix file (matched against MATRIX_EXTENSIONS_REGEX).
// Directories are only ever treated as fastq input - a matrix is always a
// single file. With --skip_mapping, `input_file` is instead a single aligned BAM
// file or a directory of BAM files (BAM_EXTENSIONS_REGEX), merged per sample. With --skip_quantif the matrix is a transcript-level
// quantification file, whose extension depends on the `quantifier` column:
//   oarfish .quant | salmon/sailfish quant.sf | kallisto abundance.tsv
//   rsem *.isoforms.results | stringtie t_data.ctab
def FASTQ_EXTENSIONS_REGEX  = /.*\.(fastq|fq)(\.gz)?$/
def BAM_EXTENSIONS_REGEX    = /.*\.bam$/
def MATRIX_EXTENSIONS_REGEX = /.*\.(csv|tsv|quant|sf|results|ctab)(\.gz)?$/

// Accepted biotypes for classification
def VALID_BIOTYPES = ['cdna', 'drna']

// Genome ID aliases -> canonical genome key used to name files in --ref_dir / on UCSC.
// Only used for the alignment genome (ref_genome / --genome), never for ref_classif/gtf.
def GENOME_ALIAS_MAP = [
    'hg38'   : 'hg38',
    'GRCh38' : 'hg38',
    'hg19'   : 'hg19',
    'GRCh37' : 'hg19',
    'hs1'    : 'hs1',
    'CHM13'  : 'hs1'
]
def DEFAULT_GENOME        = 'hg38'
def UCSC_ALLOWED_GENOMES  = ['hg38', 'hg19', 'hs1']

//
// True when mapping + quantification must be skipped. Accepts --skip_quantif
// as well as the kebab-case --skip-quantif: Nextflow stores the latter as
// params['skip-quantif'] / params.skipQuantif, never as params.skip_quantif.
//
def skipQuantif() {
    return ['skip_quantif', 'skip-quantif', 'skipQuantif'].any { k ->
        params.containsKey(k) && params[k]?.toString()?.toLowerCase() == 'true'
    }
}

//
// True when only mapping must be skipped: the samplesheet `input` column then holds
// aligned BAM files. Accepts --skip_mapping and --skip-mapping (see above).
// --skip_quantif already skips mapping and starts later, so it takes precedence.
//
def skipMapping() {
    return !skipQuantif() && ['skip_mapping', 'skip-mapping', 'skipMapping'].any { k ->
        params.containsKey(k) && params[k]?.toString()?.toLowerCase() == 'true'
    }
}

//
// Position of a timepoint in the report: by number of hours (1h, 6h, 24h), then the others (FULL)
//
def timepointRank(timepoint) {
    def matcher = timepoint?.toString() =~ /^(\d+)h$/
    return matcher.matches() ? matcher.group(1).toInteger() : Integer.MAX_VALUE
}

// Parse a --downsamp value such as "1h" or "1h,2h,72h,FULL" into a list of
// [label, hours] pairs, e.g. [ ["1h", 1], ["2h", 2], ["72h", 72], ["FULL", "FULL"] ]
// The special token 'FULL' (case-insensitive) means: keep the complete,
// unfiltered set of reads for that sample alongside the timed subsets.
def parseDownsampParam(String downsampStr) {
    if (!downsampStr?.trim()) {
        return []
    }

    return downsampStr.split(',').collect { token ->
        token = token.trim()

        if (token.toUpperCase() == 'FULL') {
            return ['FULL', 'FULL']
        }

        def matcher = token =~ /^(\d+)h$/
        if (!matcher.matches()) {
            error "Invalid --downsamp value '${token}'. Only integer hours are supported (e.g. '1h,2h,72h,FULL')."
        }

        def hours = matcher[0][1].toInteger()
        [token, hours]
    }
}

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    input             //  string: Path to input samplesheet

    main:

    ch_versions = Channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //
    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Resolve a samplesheet value (ref_classif or gtf column) to an existing file.
    // The column may contain either a full path, or just a filename to be looked
    // up inside --ref_dir. Always required - no silent fallback.
    //
    def resolveRefFile = { value, label, meta ->
        if (!value) {
            throw new IllegalArgumentException(
                "${label} is required for sample '${meta.id}'"
            )
        }

        def direct = file(value)
        if (direct.exists()) {
            return direct
        }

        if (!params.ref_dir) {
            throw new IllegalArgumentException(
                "${label} '${value}' is not an existing path for sample '${meta.id}', " +
                "and --ref_dir is not set to look it up by filename"
            )
        }

        def in_ref_dir = file("${params.ref_dir}/${value}")
        if (!in_ref_dir.exists()) {
            throw new IllegalArgumentException(
                "${label} '${value}' was not found as a path, nor as a file named '${value}' " +
                "in --ref_dir (${params.ref_dir}) for sample '${meta.id}'"
            )
        }

        return in_ref_dir
    }

    //
    // Resolve an `input_file` value that may be either a single file or a directory
    // containing one or more fastq files (BAM files with --skip_mapping). Directories are searched
    // non-recursively and every matching file is returned, sorted by name so that
    // ordering (e.g. R1/R2, lane splits) is deterministic across runs.
    //
    def resolveReadsInput = { input_file, meta ->
        if (!input_file.isDirectory()) {
            return input_file
        }

        def regex = skipMapping() ? BAM_EXTENSIONS_REGEX : FASTQ_EXTENSIONS_REGEX
        def files = input_file
            .listFiles()
            ?.findAll { it.isFile() && it.name ==~ regex }
            ?.sort { it.name }

        if (!files) {
            throw new IllegalArgumentException(
                "No ${skipMapping() ? 'BAM files (.bam)' : 'fastq files (.fastq/.fq[.gz])'} found in directory " +
                "'${input_file}' for sample '${meta.id}'" +
                (skipMapping() ? '' : ' (aligned BAM files are only accepted with --skip_mapping)')
            )
        }

        return files
    }

    //
    // Parse samplesheet once and validate every row:
    //   - the input file (fastq file, fastq directory, or matrix) must exist
    //   - biotype must be 'cdna' or 'drna'
    //   - the input must match either a fastq file, a fastq directory, or a matrix file
    //   - ref_classif and gtf are mandatory and resolved to existing files
    //     (full path as given, or filename looked up in --ref_dir)
    // Expected columns: meta, biotype, tumor_type, input_file, ref_genome, ref_classif, gtf
    // `input_file` is either a fastq (raw reads: single file or directory of files)
    // or a quantification matrix (single file).
    //
    ch_samplesheet_raw = channel
        .fromList(samplesheetToList(params.input, "${projectDir}/assets/schema_input.json"))
        .map { meta, biotype, tumor_type, input_file, ref_genome, ref_classif, gtf ->

            if (!input_file.exists()) {
                throw new IllegalArgumentException(
                    "Input file not found for sample '${meta.id}': ${input_file}"
                )
            }

            if (!(biotype in VALID_BIOTYPES)) {
                throw new IllegalArgumentException(
                    "Invalid biotype '${biotype}' for sample '${meta.id}': must be one of ${VALID_BIOTYPES}"
                )
            }

            def is_dir    = input_file.isDirectory()
            def is_fastq  = is_dir || (input_file.name ==~ FASTQ_EXTENSIONS_REGEX)
            def is_matrix = !is_dir && (input_file.name ==~ MATRIX_EXTENSIONS_REGEX)
            def is_bam    = !is_dir && (input_file.name ==~ BAM_EXTENSIONS_REGEX)

            // --skip_mapping starts from aligned reads: every row must be a BAM file or
            // a directory of BAM files.
            if (skipMapping() && !is_dir && !is_bam) {
                throw new IllegalArgumentException(
                    "--skip_mapping is set but the input of sample '${meta.id}' is '${input_file.name}': " +
                    "provide an aligned BAM file (.bam) or a directory of BAM files instead"
                )
            }
            if (is_bam && !skipMapping()) {
                throw new IllegalArgumentException(
                    "Sample '${meta.id}' has BAM input '${input_file.name}', which is only accepted with --skip_mapping" +
                    (skipQuantif() ? " (and without --skip_quantif)" : "")
                )
            }

            if (!is_fastq && !is_matrix && !is_bam) {
                throw new IllegalArgumentException(
                    "Unsupported input file '${input_file.name}' for sample '${meta.id}': " +
                    "expected a fastq file/directory (.fastq/.fq[.gz]) or a matrix (.csv/.tsv[.gz])"
                )
            }

            // --skip_quantif starts at classification: every row must already be a
            // quantification file, and fastq rows would never be processed.
            if (skipQuantif() && is_fastq) {
                throw new IllegalArgumentException(
                    "--skip_quantif is set but sample '${meta.id}' has fastq input '${input_file.name}': " +
                    "provide a quantification file (.quant/.sf/.tsv/.results/.ctab) instead"
                )
            }

            // Fastq and BAM samples are always quantified by this pipeline with oarfish, so a
            // different `quantifier` value has no effect there.
            if ((is_fastq || is_bam) && meta.quantifier && meta.quantifier != 'oarfish') {
                log.warn("Sample '${meta.id}': quantifier '${meta.quantifier}' is ignored for fastq/BAM input " +
                    "(the pipeline quantifies with oarfish); it only applies with --skip_quantif")
            }

            // For a directory, expand to the list of fastq (or BAM) files it contains.
            // For a single file (fastq, BAM or matrix), pass it through unchanged.
            def resolved_input_file = is_dir ? resolveReadsInput(input_file, meta) : input_file

            // Classification reference (fasta) and its annotation (gtf) are a separate
            // reference from the alignment genome (ref_genome / genome_fasta below),
            // and are mandatory for every sample regardless of fastq/matrix.
            def resolved_ref_classif = resolveRefFile(ref_classif, 'ref_classif', meta)
            def resolved_gtf         = resolveRefFile(gtf, 'gtf', meta)

            return [ meta, biotype, tumor_type, resolved_input_file, ref_genome, resolved_ref_classif, resolved_gtf ]
        }

    //
    // Branch into fastq (needs alignment/quantification before classification)
    // vs matrix (already quantified, goes straight to classification). Extension
    // was already validated above, so this only routes. A resolved fastq directory
    // comes through as a List<File> (never true for a matrix), so that alone is
    // enough to route it to the fastq branch without re-checking extensions.
    // BAM input (--skip_mapping) follows the fastq branch: it needs the same
    // references, only the alignment itself is skipped.
    // ref_classif/gtf are kept in both branches; only ref_genome (alignment-only)
    // is dropped for matrix.
    //
    // Genome ID shown in output file names for matrix samples, which are never
    // aligned here: derived from the optional ref_genome column (path or ID),
    // using the same aliases as the alignment genome (e.g. hg38.fa -> hg38).
    def genomeLabel = { ref_genome ->
        if (!ref_genome) return null
        def name = file(ref_genome.toString()).name
        def alias = GENOME_ALIAS_MAP.find { k, v -> name.toLowerCase().contains(k.toLowerCase()) }
        return alias ? alias.value : name.replaceFirst(/\.(fa|fasta)(\.gz)?$/, '').replaceAll(/[._]/, '')
    }

    ch_samplesheet_raw
        .branch { meta, biotype, tumor_type, input_file, ref_genome, ref_classif, gtf ->
            fastq:  (input_file instanceof List) || (input_file.name ==~ FASTQ_EXTENSIONS_REGEX) || (input_file.name ==~ BAM_EXTENSIONS_REGEX)
                return [ meta, biotype, tumor_type, input_file, ref_genome, ref_classif, gtf ]
            matrix: true
                return [ meta + [ref_name: genomeLabel(ref_genome)], biotype, tumor_type, input_file, ref_classif, gtf ]
        }
        .set { ch_samplesheet_branched }

    ch_samplesheet_fastq  = ch_samplesheet_branched.fastq
    ch_samplesheet_matrix = ch_samplesheet_branched.matrix


    /*
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Alignment genome resolution - fastq samples only (matrix samples are already
    quantified and never need an alignment reference). This is independent from
    ref_classif/gtf above.

    Priority per sample:
      1. ref_genome column is an existing FASTA file path     -> used directly
      2. ref_genome column (or --genome) is a genome ID
         and --ref_dir is set                                 -> looked up by alias in --ref_dir
      3. neither set                                          -> fall back to --genome
         (default 'hg38'); looked up in --ref_dir if set,
         otherwise downloaded from the UCSC FTP mirror

    Missing .fai indexes are generated below with SAMTOOLS_FAIDX_GENOME.
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    */

    def faExts  = ['.fa', '.fasta', '.fa.gz', '.fasta.gz']
    def faiExts = ['.fa.fai', '.fasta.fai', '.fa.gz.fai', '.fasta.gz.fai']

    def findFa = { dir, aliases ->
        dir?.listFiles()?.find { f ->
            aliases.any { a -> f.name.toLowerCase().contains(a.toLowerCase()) } &&
            faExts.any { ext -> f.name.toLowerCase().endsWith(ext) }
        }
    }

    def findFai = { dir, aliases ->
        dir?.listFiles()?.find { f ->
            aliases.any { a -> f.name.toLowerCase().contains(a.toLowerCase()) } &&
            faiExts.any { ext -> f.name.toLowerCase().endsWith(ext) }
        }
    }

    def getReferenceName = { fa, genome_input ->
        if (genome_input && GENOME_ALIAS_MAP.containsKey(genome_input)) {
                return GENOME_ALIAS_MAP[genome_input]
        }

        def name = fa?.name ?: ''

        for (entry in GENOME_ALIAS_MAP) {
            if (name.toLowerCase().contains(entry.key.toLowerCase())) {
                return entry.value
            }
        }

        return name.replaceFirst(/\.fa(sta)?(\.gz)?$/, '')
    }

    ch_samplesheet_fastq
        .map { meta, _biotype, _tumor_type, _input_file, ref_genome, _ref_classif, _gtf ->

            def genome_input = ref_genome ?: params.genome
            def fa  = null
            def fai = null

            // CASE 1: explicit FASTA path
            if (genome_input && file(genome_input).exists()) {
                fa = file(genome_input)
                def fai_candidate = file("${fa}.fai")
                fai = fai_candidate.exists() ? fai_candidate : null
            }
            // CASE 2: genome ID -> lookup in --ref_dir
            else if (genome_input) {
                if (!params.ref_dir) {
                    throw new IllegalArgumentException(
                        "Genome '${genome_input}' provided for sample '${meta.id}' but --ref_dir is not set"
                    )
                }

                def canonical = GENOME_ALIAS_MAP[genome_input] ?: genome_input
                def aliases   = [canonical, genome_input]
                def ref_dir   = file(params.ref_dir)

                fa  = findFa(ref_dir, aliases)
                fai = findFai(ref_dir, aliases)

                if (!fa) {
                    throw new IllegalArgumentException(
                        "Could not find FASTA for genome '${genome_input}' in ${params.ref_dir} (sample: ${meta.id})"
                    )
                }
            }
            // CASE 3: no genome specified -> default genome, --ref_dir lookup, else UCSC download
            else {
                def fallback  = params.genome ?: DEFAULT_GENOME
                def canonical = GENOME_ALIAS_MAP[fallback] ?: fallback

                if (params.ref_dir) {
                    def ref_dir = file(params.ref_dir)
                    fa  = findFa(ref_dir, [canonical])
                    fai = findFai(ref_dir, [canonical])
                }

                if (!fa) {
                    log.warn("No matching genome found in --ref_dir -- staging default genome '${canonical}' from UCSC for sample '${meta.id}'")
                    if (!UCSC_ALLOWED_GENOMES.contains(canonical)) {
                        log.warn("Genome '${canonical}' may not exist on the UCSC FTP mirror")
                    }
                    fa  = file("ftp://hgdownload.cse.ucsc.edu/goldenPath/${canonical}/bigZips/${canonical}.fa.gz")
                    fai = null
                }
            }

            def ref = getReferenceName(fa, genome_input ?: params.genome)
            return tuple(meta, ref, fa, fai)

        }
        .set { ch_genome_ref }

    ch_genome_ref
        .branch { meta, ref, fa, fai ->
            needs_index: fai == null
                return [ meta, ref, fa ]
            has_index: true
                return [ meta, ref, fa, fai ]
        }
        .set { ch_genome_split }

    ch_genome_needs_index = ch_genome_split.needs_index
    ch_genome_with_index  = ch_genome_split.has_index


    SAMTOOLS_FAIDX_GENOME (
        ch_genome_needs_index.map { meta, ref, fa ->
            tuple(meta, fa)
        }
    )

    ch_versions = ch_versions.mix(SAMTOOLS_FAIDX_GENOME.out.versions.first())

    // The module copies/renames the fasta alongside the new .fai and emits both
    // together as (meta, fasta, fai) - use that directly, no join needed.
    ch_genome_indexed = ch_genome_needs_index
        .map { meta, ref, _fa ->
            tuple(meta, ref)
        }
        .join(SAMTOOLS_FAIDX_GENOME.out.fasta_index)
        .map { meta, ref, fasta, fai ->
            tuple(meta, ref, fasta, fai)
        }

    ch_genome_final = ch_genome_indexed.mix(ch_genome_with_index)


    /*
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Classification reference indexing - both fastq and matrix samples.
    ref_classif and gtf were already resolved to existing files above; only the
    .fai index may still be missing, and is generated here if so.
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    */

    ch_classif_raw = ch_samplesheet_fastq
        .map { meta, _biotype, _tumor_type, _input_file, _ref_genome, ref_classif, gtf -> [ meta, ref_classif, gtf ] }
        .mix(
            ch_samplesheet_matrix
                .map { meta, _biotype, _tumor_type, _input_file, ref_classif, gtf -> [ meta, ref_classif, gtf ] }
        )

    ch_classif_raw
        .branch { meta, ref_classif, gtf ->
            def fai_candidate = file("${ref_classif}.fai")
            needs_index: !fai_candidate.exists()
                return [ meta, ref_classif, gtf ]
            has_index: true
                return [ meta, ref_classif, gtf, fai_candidate ]
        }
        .set { ch_classif_split }

    ch_classif_needs_index = ch_classif_split.needs_index
    ch_classif_with_index  = ch_classif_split.has_index

    SAMTOOLS_FAIDX_CLASSIF (
        ch_classif_needs_index.map { meta, ref_classif, _gtf -> tuple(meta, ref_classif) }
    )

    ch_versions = ch_versions.mix(SAMTOOLS_FAIDX_CLASSIF.out.versions.first())

    // The module emits (meta, fasta, fai) but doesn't know about gtf - rejoin it
    // from the pre-indexing channel, keyed by meta, then reorder to (meta, fasta, gtf, fai).
    ch_classif_indexed = ch_classif_needs_index
        .map { meta, _ref_classif, gtf -> tuple(meta, gtf) }
        .join(SAMTOOLS_FAIDX_CLASSIF.out.fasta_index)
        .map { meta, gtf, fasta, fai -> tuple(meta, fasta, gtf, fai) }

    ch_classif_final = ch_classif_indexed.mix(ch_classif_with_index)


    //
    // Extract biotype per sample (both branches)
    //
    ch_biotype = ch_samplesheet_fastq
        .map { meta, biotype, _tumor_type, _input_file, _ref_genome, _ref_classif, _gtf -> [ meta, biotype ] }
        .mix(
            ch_samplesheet_matrix
                .map { meta, biotype, _tumor_type, _input_file, _ref_classif, _gtf -> [ meta, biotype ] }
        )


    emit:
    fastq                        = ch_samplesheet_fastq      // (meta, biotype, tumor_type, input_file, ref_genome, ref_classif, gtf) - fastq samples, or BAM samples with --skip_mapping
    matrix                       = ch_samplesheet_matrix     // (meta, biotype, tumor_type, input_file, ref_classif, gtf) - matrix samples only for skip_quantification entry
    genome_fasta                 = ch_genome_final           // (meta, ref, fasta, fai)        - alignment genome, fastq only
    ref_classif                  = ch_classif_final          // (meta, fasta, gtf, fai)   - classification reference, all samples
    biotype                      = ch_biotype                // (meta, biotype)           - biotype per sample
    versions                     = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    hook_url        //  string: hook URL for notifications

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")

    // params and workflow.start can't be read in workflow.onComplete
    def print_references = params.print_references
    def started          = System.currentTimeMillis()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                []
            )
        }

        completionSummary(monochrome_logs)
        if (print_references) {
            log.info referenceLocations(started)
        }
        if (hook_url) {
            imNotification(summary_params, hook_url)
        }
    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs: https://nf-co.re/docs/usage/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
//
// Location of all the reference files, for --print_references: those of the samplesheet, and those that
// the pipeline downloads to --reference_cache_dir. started: start of the run, in milliseconds
//
def referenceLocations(started) {
    def rows  = []
    def cache = file(params.reference_cache_dir)

    // From the samplesheet
    def samples = file(params.input).splitCsv(header: true, strip: true)
    [ref_genome: 'Genome', ref_rna: 'Transcriptome', gtf: 'Annotation'].each { column, label ->
        samples.collect { row -> row[column] }.findAll().unique().each { path -> rows << [label, path, 'samplesheet'] }
    }
    if (params.ref_dir)          rows << ['Directory of references', file(params.ref_dir), '--ref_dir']
    if (params.signature_models) rows << ['SIGNATURE models', file(params.signature_models), '--signature_models']

    // Given with an option, or downloaded: complete is the file made at the end of the download
    def origin = { complete -> complete.lastModified() >= started ? 'downloaded by this run' : 'downloaded by an earlier run' }
    def add = { label, option, dir ->
        if (params[option]) {
            rows << [label, file(params[option]), "--${option}"]
            return
        }
        def store  = file("${cache}/${dir}")
        def stored = (store.exists() ? store.toRealPath().listFiles() : [])    // listFiles does not follow links
            .findAll { f -> f.name.endsWith('.complete') || f.name == 'mitelman_fusions.tsv' }
            .sort { f -> f.name }
        stored.each { f -> rows << [label, f.toString().replaceFirst(/\.complete$/, ''), origin(f)] }
        if (!stored) rows << [label, '-', 'not downloaded: not needed by this run, or the download failed']
    }
    // Fusions are not detected with --skip_quantif
    if (!skipQuantif()) {
        if (!params.skip_jaffal)          add('JAFFAL', 'jaffal_refs', 'jaffal_refs')
        if (!params.skip_ctat_lr_fusion)  add('CTAT-LR-fusion', 'ctat_genome_lib', 'ctat_genome_lib')
        if (!params.skip_agfusion)        add('AGFusion', 'agfusion_refs', 'agfusion_refs')
        if (!params.skip_mitelman)        add('Mitelman database', 'mitelman_db', 'mitelman')
    }

    def width = rows.collect { row -> row[0].size() }.max()
    return (['Location of the reference files:'] + rows.collect { label, path, from -> "  ${label.padRight(width)}  ${path}  (${from})" }).join('\n')
}

//
// Check and validate pipeline parameters
//
def validateInputParameters() {
    genomeExistsError()
}

//
// Validate channels from input samplesheet
//
def validateInputSamplesheet(input) {
    def (metas, fastqs) = input[1..2]

    // Check that multiple runs of the same sample are of the same datatype i.e. single-end / paired-end
    def endedness_ok = metas.collect{ meta -> meta.single_end }.unique().size == 1
    if (!endedness_ok) {
        error("Please check input samplesheet -> Multiple runs of a sample must be of the same datatype i.e. single-end or paired-end: ${metas[0].id}")
    }

    return [ metas[0], fastqs ]
}
//
// Get attribute from genome config file e.g. fasta
//
def getGenomeAttribute(attribute) {
    if (params.genomes && params.genome && params.genomes.containsKey(params.genome)) {
        if (params.genomes[ params.genome ].containsKey(attribute)) {
            return params.genomes[ params.genome ][ attribute ]
        }
    }
    return null
}

//
// Exit pipeline if incorrect --genome key provided
//
def genomeExistsError() {
    if (params.genomes && params.genome && !params.genomes.containsKey(params.genome)) {
        def error_string = "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n" +
            "  Genome '${params.genome}' not found in any config files provided to the pipeline.\n" +
            "  Currently, the available genome keys are:\n" +
            "  ${params.genomes.keySet().join(", ")}\n" +
            "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
        error(error_string)
    }
}
//
// Generate methods description for MultiQC
//
def toolCitationText() {
    // TODO nf-core: Optionally add in-text citation tools to this list.
    // Can use ternary operators to dynamically construct based conditions, e.g. params["run_xyz"] ? "Tool (Foo et al. 2023)" : "",
    // Uncomment function in methodsDescriptionText to render in MultiQC report
    def citation_text = [
            "Tools used in the workflow included:",
            "FastQC (Andrews 2010),",
            "MultiQC (Ewels et al. 2016)",
            "."
        ].join(' ').trim()

    return citation_text
}

def toolBibliographyText() {
    // TODO nf-core: Optionally add bibliographic entries to this list.
    // Can use ternary operators to dynamically construct based conditions, e.g. params["run_xyz"] ? "<li>Author (2023) Pub name, Journal, DOI</li>" : "",
    // Uncomment function in methodsDescriptionText to render in MultiQC report
    def reference_text = [
            "<li>Andrews S, (2010) FastQC, URL: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/).</li>",
            "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics , 32(19), 3047–3048. doi: /10.1093/bioinformatics/btw354</li>"
        ].join(' ').trim()

    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = ""
    meta["tool_bibliography"] = ""

    // TODO nf-core: Only uncomment below if logic in toolCitationText/toolBibliographyText has been filled!
    // meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    // meta["tool_bibliography"] = toolBibliographyText()


    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}

//
// Function to modify metadata id field in a flexible way
// This is a generalized function that can handle various metadata transformations
//
def modifyMetaId(Map meta, String operation, String search_string = '', String replace_string = '', def suffix = '') {
    // Clone metadata and normalize to strings
    def new_meta = meta.collectEntries { k, v -> [k, v?.toString()] }

    switch(operation) {
        case 'remove_suffix':
            if (new_meta.id && suffix) {
                new_meta.id = new_meta.id.replaceFirst(suffix.toString(), '')
            }
            break

        case 'add_suffix':
            if (new_meta.id && suffix) {
                new_meta.id = new_meta.id + suffix
            }
            break

        case 'replace':
            if (new_meta.id && search_string) {
                new_meta.id = new_meta.id.replace(search_string, replace_string ?: '')
            }
            break

        case 'prefix':
            if (new_meta.id && suffix) {
                new_meta.id = suffix + new_meta.id
            }
            break
    }

    return new_meta
}

def getReferenceName = { fa, genome_input ->

    // First try explicit genome aliases
    if (genome_input && GENOME_ALIAS_MAP.containsKey(genome_input)) {
        return GENOME_ALIAS_MAP[genome_input]
    }

    def name = fa?.name ?: ''

    // Check whether filename contains a known alias
    for (entry in GENOME_ALIAS_MAP) {
        if (name.toLowerCase().contains(entry.key.toLowerCase())) {
            return entry.value
        }
    }

    // Fallback: strip fasta extensions
    return name
        .replaceFirst(/\.fa(sta)?(\.gz)?$/, '')
}