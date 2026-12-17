// The hich pipeline: every input file is prepared on its own, the run is merged and
// duplicate-marked once, alnbase calls methylation and alignment ends in one pass, and
// alnbase-agg builds contacts and the final files. See docs/architecture.md.
//
// Every setting is declared in the params block below and given in the params file
// (-params-file run.yaml). docs/config.md explains them.

nextflow.enable.types = true

include { Sample ; Partition                         } from './modules/local/types'
include { oneOf ; sqlArgs ; readSampleSheet          } from './workflows/inputs'
include { sheetEndedness ; hookFile ; conversionProblem } from './workflows/inputs'
include { declaredConversion ; runSummary            } from './workflows/inputs'
include { opposite                                   } from './workflows/inputs'
include { byName                                     } from './modules/local/common'
include { locateReference ; indexFiles               } from './workflows/reference'
include { fragmentsSuffix                            } from './workflows/reference'
include { FAIDX ; BWAMEM3_INDEX ; MINIBWA_INDEX ; AREF } from './modules/local/reference'
include { CACHE_REFERENCE                            } from './modules/local/reference'
include { CONVERSION_CHECK ; ConversionCheckSettings } from './modules/local/conversion_check'
include { PREP_FILE ; PrepFileSettings               } from './modules/local/prep_file'
include { MARKDUP                                    } from './modules/local/markdup'
include { ALNBASE_QUERY                              } from './modules/local/alnbase_query'
include { CONTACTS                                   } from './modules/local/contacts'
include { DIGEST                                     } from './modules/local/digest'
include { PAIRS_FILE                                 } from './modules/local/pairs_file'
include { HICTK                                      } from './modules/local/hictk'
include { SCOOL                                      } from './modules/local/scool'
include { MERGE_SCOOL                                } from './modules/local/merge_scool'
include { METH_BULK                                  } from './modules/local/meth_bulk'
include { METH_SC                                    } from './modules/local/meth_sc'
include { QC ; QcSettings                            } from './modules/local/qc'
include { FILTERED ; FilteredSettings                } from './modules/local/filtered'
include { QC_COMBINE                                 } from './modules/local/qc_combine'
include { RUN_SETTINGS                               } from './modules/local/run_settings'
include { REGIONS_MASK                               } from './modules/local/regions_mask'
include { NODE_CHECK                                 } from './modules/local/node_check'

params {
    // ---- the run ------------------------------------------------------------------------

    /** The sample sheet (TSV): one row per input file. See docs/config.md (Sample sheet). */
    input: Path

    /** What the libraries measure: `hic`, `methylation` or `hic_methylation`. */
    assay: String

    /** `bulk` or `single_cell`. */
    mode: String

    /** `paired` or `single`-end reads; a run is all one or the other. Unset: what the sample sheet's FASTQ rows show. */
    endedness: String?

    // ---- reference: the FASTA; hich finds or builds the rest -------------------------------

    /**
     * The reference FASTA. Every other reference file is taken from beside it (`<fasta>.fai`,
     * `<fasta>.aref`, the aligner's index and the restriction fragments), else from the
     * reference cache, else built and kept in the cache. See workflows/reference.nf and
     * docs/config.md (Reference).
     */
    reference_fasta: Path

    /**
     * Where hich keeps the reference files it builds, one folder per FASTA (named after its
     * content), and finds them in later runs. Unset: ~/.hich/references. `none`: keep
     * nothing, and publish what is built under `reference/` in the output directory instead.
     */
    reference_cache: String?

    /**
     * The bwa-mem3 index prefix (`bwa-mem3 index`), read with `aligner: bwa-mem3`: `<prefix>.amb`, `.ann`, `.pac` and
     * `.bwt.2bit.64`, or for CtoT `.amb`, `.ann`, `.pac` and the `<prefix>.meth.*` files
     * (`bwa-mem3 index --meth`). Unset: the FASTA's own, found or built.
     */
    reference_bwamem3_index: String?

    /**
     * The minibwa index prefix (`minibwa index`), read with `aligner: minibwa`: `<prefix>.l2b`
     * and `<prefix>.mbw`, or for CtoT `<prefix>.meth.mbw` (`minibwa index --meth`). Unset: the
     * FASTA's own, found or built.
     */
    reference_minibwa_index: String?

    /**
     * The aligner for FASTQ input: `bwa-mem3`, or `minibwa`, which is slower but builds a
     * human genome's index in about 8 GB (docs/decisions/0009-bwa-mem3.md).
     */
    aligner: String = 'bwa-mem3'

    // ---- conversion: methylation assays only ---------------------------------------------

    /** `CtoT` (unmodified C reads as T: bisulfite, EM-seq) or `mCtoT` (modified C reads as T: TAPS). */
    conversion_chemistry: String?

    /** Which conversion read 1 shows: `CT` (C-depleted) or `GA` (G-depleted). Unset: detected from the reads. */
    conversion_r1: String?

    /** Which conversion read 2 shows: `CT` or `GA`; paired-end only, never the same as r1. Unset: the opposite of r1. */
    conversion_r2: String?

    // ---- reads ---------------------------------------------------------------------------

    /**
     * Where each read's cell barcode comes from; required for single_cell. A built-in hook
     * (`read_name`: the read name's prefix before the first ':'; `tag`: a CB tag already on
     * aligned input; `file`: one cell per input file) or a Python file of your own with a
     * barcode(read) function (hooks/, docs/config.md Barcodes). Bulk runs need none: the
     * barcode is the library.
     */
    hook: String?

    // ---- methylation filters and outputs -------------------------------------------------

    /** Contexts written to the outputs; any of CG, CHG, CHH, CH. */
    methylation_contexts: List<String> = ['CG']

    /** Minimum base quality of a call. */
    methylation_min_base_quality: Integer = 20

    /** Minimum MAPQ of the record a call is on. */
    methylation_min_mapq: Integer = 30

    /** Bases ignored at the 5' end of read 1 (single-end reads use r1); choose from qc/mbias.tsv. */
    methylation_trim_r1_5p: Integer?

    /** Bases ignored at the 3' end of read 1. */
    methylation_trim_r1_3p: Integer?

    /** Bases ignored at the 5' end of read 2. */
    methylation_trim_r2_5p: Integer?

    /** Bases ignored at the 3' end of read 2. */
    methylation_trim_r2_3p: Integer?

    /** Conversion filter: a read fails if more than this fraction of its CH calls are methylated. Choose from qc/conversion.tsv. */
    methylation_max_ch_fraction: Float = 0.5

    /** Conversion filter: a read with fewer CH calls than this is not judged. */
    methylation_min_ch_calls: Integer = 3

    /**
     * Bases dropped at each restriction cut site (contacts_enzymes), where the fill-in before
     * ligation synthesizes the 5' overhang, so its calls report the nucleotides used, not the
     * genome. Unset: each enzyme's 5' overhang (DpnII 4, HinfI 3; blunt and 3' overhangs 0).
     * 0 for a protocol without fill-in. Check against qc/meth_cut_distance.tsv.
     */
    methylation_fill_in: Integer?

    // ---- contact filters -----------------------------------------------------------------

    /** Minimum MAPQ of a pair: least(mapq1, mapq2). */
    contacts_min_mapq: Integer = 30

    /**
     * A side whose alignment covers fewer read bases than this is a short piece, such as a
     * 20-50 bp 5' piece before a ligation junction. Short pieces need contacts_short_piece_min_mapq.
     * 0 turns the rule off.
     */
    contacts_short_piece_length: Integer = 50

    /** Minimum MAPQ of a short piece (see contacts_short_piece_length). */
    contacts_short_piece_min_mapq: Integer = 60

    /** Minimum cis distance (bp) of inward (+-) pairs; choose from qc/contact_distance.tsv. */
    contacts_cis_min_distance_inward: Integer = 1000

    /** Minimum cis distance (bp) of outward (-+) pairs. */
    contacts_cis_min_distance_outward: Integer = 1000

    /** Minimum cis distance (bp) of same-strand (++ and --) pairs. */
    contacts_cis_min_distance_same_strand: Integer = 0

    /**
     * Restriction enzymes of the digest, e.g. [DpnII] or [DpnII, HinfI] (Arima), as `cooler
     * digest` names them. Removes cis pairs with both sides on one restriction fragment.
     * Leave empty for digests without restriction sites, such as Micro-C.
     */
    contacts_enzymes: List<String> = []

    /**
     * An SQL file of your own, read after hich's contact filters, that redefines
     * `pairs_judged` to add a rule or replace them; assets/contacts_filter.sql shows how.
     */
    contacts_filter: Path?

    // ---- both modalities -----------------------------------------------------------------

    /** A BED of regions removed from both modalities (e.g. a blacklist). */
    mask: Path?

    /** A BED of the only regions kept in both modalities: everything else is removed, as the mask removes. Unset keeps the whole reference. */
    regions: Path?

    /** Contigs kept in both modalities' final files, e.g. [chr1, chr2]; unset keeps every contig. */
    chromosomes: List<String>?

    // ---- cells: single_cell mode only, all measured before any filter ----------------------

    /**
     * Minimum non-duplicate mapped read pairs (reads, if single-end) of a cell. Check it
     * against qc/summary.tsv (see docs/config.md, Stopping and resuming).
     */
    cells_min_reads: Integer = 10000

    /** Minimum UU contacts that are not duplicates. */
    cells_min_contacts: Integer?

    /** Minimum CG calls. */
    cells_min_cg_calls: Integer?

    /** Maximum fraction of CH calls methylated (conversion). */
    cells_max_ch_level: Float?

    /** A file of allowed barcodes, one per line. */
    cells_barcodes: Path?

    /**
     * Also write the bulk outputs over all the run's cells together (a pseudobulk): .mcool
     * and .hic, and a bedGraph per context, from the bulk settings (mcool_resolutions,
     * normalization, methylation_contexts). false: only the per-cell outputs.
     */
    pseudobulk: Boolean = true

    // ---- matrices --------------------------------------------------------------------------

    /** Bulk .mcool and .hic resolutions (bp). */
    mcool_resolutions: List<Integer> = [1000, 2000, 5000, 10000, 20000, 50000, 100000, 200000, 500000, 1000000, 2000000, 5000000]

    /** Single-cell .scool resolutions (bp); one file per resolution. */
    scool_resolutions: List<Integer> = [50000, 100000, 200000, 500000, 1000000]

    /** hictk balance methods stored in .mcool and .hic: SCALE, ICE, VC; [] for none. */
    normalization: List<String> = ['SCALE']

    // ---- tuning ------------------------------------------------------------------------------
    // CPUs and memory are set in nextflow.config (process withName), not here.

    /** alnbase query --shards-per-worker. */
    alnbase_shards_per_worker: Integer = 2

    // ---- run control -----------------------------------------------------------------------

    /** Write every QC table, then stop before any final file (to choose cell thresholds). */
    stop_after_qc: Boolean

    /** Run even though the input reads do not match the declared conversion. */
    force: Boolean
}

workflow {
    main:
    // ---- settings --------------------------------------------------------------------
    def assay  = oneOf('assay', params.assay, ['hic', 'methylation', 'hic_methylation'])
    def mode   = oneOf('mode', params.mode, ['bulk', 'single_cell'])
    def endedness = params.endedness ? oneOf('endedness', params.endedness, ['paired', 'single']) : sheetEndedness(params.input)
    def hic  = assay.contains('hic')
    def meth = assay.contains('methylation')
    def single_cell = mode == 'single_cell'
    // The conversion as declared; which read is CT may be left to the conversion check.
    def conversion = declaredConversion(meth, endedness, params.conversion_chemistry,
        params.conversion_r1, params.conversion_r2)
    def chemistry = conversion.chemistry

    def samples = readSampleSheet(params.input, endedness)
    def interleaved = samples.any { s -> s.interleaved }
    def problem = conversion.r1 ? conversionProblem(conversion.r1, endedness, hic, interleaved) : null
    if (problem)
        error problem
    if (single_cell && !params.hook)
        error "hich: a single_cell run needs a hook to find each read's cell barcode: hook: read_name " +
            "(the read name's prefix before the first ':'), tag (a CB tag already on aligned input), " +
            "file (one cell per input file), or a Python file of your own. See docs/config.md (Barcodes)."
    def hook = params.hook ? hookFile(params.hook, projectDir) : null

    // ---- reference: found beside the FASTA or in the cache, else built ------------------
    def fasta = params.reference_fasta
    if (fasta.name.endsWith('.gz'))
        error "hich: reference_fasta ${fasta} is compressed; decompress it first (gunzip ${fasta.name})"
    def aligning = samples.any { s -> s.kind == 'fastq' }
    def ctot = chemistry == 'CtoT'
    def aligner = oneOf('aligner', params.aligner, ['bwa-mem3', 'minibwa'])
    def enzymes: List<String> = hic ? params.contacts_enzymes.toSorted() : []
    def ref = locateReference(fasta, params.reference_cache, aligning, ctot, enzymes, aligner,
        aligner == 'minibwa' ? params.reference_minibwa_index : params.reference_bwamem3_index)
    def built: Channel<Path> = channel.empty()

    // ---- the node and the work directory, measured alongside the first tasks ----------
    def input_bytes = samples.sum { s -> s.reads.sum { r -> r.size() } } as Long
    NODE_CHECK().subscribe { measured ->
        def lines = NodeCheck.report(measured, "${workflow.workDir}", samples.size(), input_bytes,
            fasta.size(), aligning, chemistry, aligner)
        log.info lines[0]
        lines.subList(1, lines.size()).each { line -> log.warn line }
    }

    def fai = channel.value(ref.fai ?: fasta)
    if (!ref.fai) {
        fai = FAIDX(fasta)
        built = built.mix(fai)
    }
    def aref = channel.value(ref.aref ?: fasta)
    if (!ref.aref) {
        aref = AREF(fasta)
        built = built.mix(aref)
    }
    def no_files: List<Path> = []
    def index_files = channel.value(no_files)
    def index_name = ''
    if (aligning && ref.index_prefix) {
        index_files = channel.value(indexFiles(ref.index_prefix, ctot, aligner))
        index_name = file(ref.index_prefix).name
    } else if (aligning) {
        def index = aligner == 'minibwa' ? MINIBWA_INDEX(fasta, fai, ctot) : BWAMEM3_INDEX(fasta, ctot)
        index_files = index.map { fs -> byName(fs) }
        index_name = fasta.name
        built = built.mix(index.flatMap { fs -> fs })
    }
    // Without a digest, the contact filters read an empty table.
    def fragments = channel.value(ref.fragments ?: file("${projectDir}/assets/NO_FRAGMENTS"))
    if (enzymes && !ref.fragments) {
        fragments = DIGEST(fasta, fai, enzymes, file("${projectDir}/sql/fragment_bins.sql"))
        built = built.mix(fragments)
    }
    def caching = params.reference_cache != 'none'
    if (ref.building && caching) {
        // Later tasks read the cached copies, not the ones just built: the next run finds the
        // same copies in the cache, so those tasks see the same inputs and -resume reuses them.
        def cached = CACHE_REFERENCE(built.collect().map { fs -> byName(fs) }, ref.cache_dir)
        def prefix = "${ref.cache_dir}/${fasta.name}"
        if (!ref.fai)
            fai = cached.map { _c -> file("${prefix}.fai") }
        if (!ref.aref)
            aref = cached.map { _c -> file("${prefix}.aref") }
        if (aligning && !ref.index_prefix)
            index_files = cached.map { _c -> indexFiles(prefix, ctot, aligner) }
        if (enzymes && !ref.fragments)
            fragments = cached.map { _c -> file("${prefix}${fragmentsSuffix(enzymes)}") }
    }

    log.info runSummary(assay, mode, endedness, params.endedness != null, samples, conversion, fasta,
        ref.from_cache, ref.building, ref.cache_dir, caching, params.hook, params.cells_min_reads,
        "${workflow.outputDir}")
    // The SQL files one by one, not the directory: Nextflow notices an edited file, but not
    // a directory whose files were edited, so -resume would reuse outputs of the old SQL.
    def sql = byName(files("${projectDir}/sql/*.sql"))

    // ---- stage 1: per input file -----------------------------------------------------
    def sample_ch = channel.fromList(samples)
    def qc_files: Channel<Path> = channel.empty()
    def r1 = channel.value(conversion.r1)
    if (meth) {
        def checked = CONVERSION_CHECK(sample_ch, fasta, fai, record(
            chemistry: chemistry, r1: conversion.r1, r2: conversion.r2, endedness: endedness,
            force: params.force))
        qc_files = qc_files.mix(checked.map { c -> c.tsv })
        if (conversion.r1) {
            // Alignment waits for the check of its own file.
            sample_ch = checked.map { c -> samples.find { s -> s.id == c.id } }
        } else {
            // Detected: every file must show the same conversion, so alignment waits for all.
            r1 = checked.map { c -> c.r1 }.collect().map { found ->
                def shown = found.toSet()
                if (shown.size() != 1)
                    error "hich: the input files show different conversions (read 1: ${shown}); declare conversion_r1 in the params file, or run them separately. See qc/*.conversion_check.tsv."
                def detected = shown.toList()[0]
                log.info "hich: the reads show conversion_r1 = ${detected}."
                def detected_problem = conversionProblem(detected, endedness, hic, interleaved)
                if (detected_problem)
                    error detected_problem
                detected
            }
            sample_ch = r1.flatMap { _r1 -> samples }
        }
    }
    // Every setting, and what the run made of them, for qc/run_settings.json.
    def libraries = samples.collect { s -> s.library }.toSet().toSorted()
    def settings_file = RUN_SETTINGS(r1.map { found -> RunSettings.json([
        run: [hich: workflow.manifest.version,
              name: workflow.runName, command: workflow.commandLine, launch_dir: workflow.launchDir,
              output_dir: workflow.outputDir, nextflow: "${nextflow.version}"],
        settings: params,
        resolved: [
            endedness: endedness, endedness_from: params.endedness ? 'params' : 'sample sheet',
            conversion_r1: found ?: null,
            conversion_r2: found && endedness == 'paired' ? opposite(found) : null,
            conversion_from: !meth ? null : conversion.r1 ? 'params' : 'reads',
            reference: ref.sources, hook: hook,
            input_files: samples.size(), libraries: libraries]]) })
    qc_files = qc_files.mix(settings_file)

    def prepped = PREP_FILE(sample_ch, fasta, fai, index_files, hook, r1.map { found -> record(
        hic: hic, chemistry: chemistry, r1: found, endedness: endedness, aligner: aligner, index: index_name) as PrepFileSettings })
    qc_files = qc_files.mix(prepped.flatMap { p -> [p.hook_stats, p.overlap_stats].findAll { f -> f != null } })

    // ---- stage 2: per run ------------------------------------------------------------
    def markdup = MARKDUP(prepped.map { p -> p.bam }.collect().map { bams -> byName(bams) })
    qc_files = qc_files.mix(markdup.map { m -> m.stats })

    // ---- stage 3: extraction ---------------------------------------------------------
    def query_files: List<Path> = []
    if (meth) query_files = query_files + [file("${projectDir}/assets/query/${chemistry.toLowerCase()}.toml")]
    if (hic)  query_files = query_files + [file("${projectDir}/assets/query/alnbase/pairs.toml")]
    // bwa-mem3's strand tags (--meth: XR, XG) are not read, and minibwa writes none; for
    // directional libraries alnbase takes the strand from the mate and the alignment's orientation.
    def strand = chemistry == 'none' ? 'unconverted' : 'directional'
    def query = ALNBASE_QUERY(markdup.map { m -> m.bam }, markdup.map { m -> m.index }, aref, query_files,
        file("${projectDir}/assets/query/alnbase/${strand}.toml"), single_cell,
        params.alnbase_shards_per_worker)
    def partitions = query.flatMap { q -> q.partitions }

    // ---- stage 4: QC, then the final files ------------------------------------------
    // The SQL reads an empty file where there is no mask or barcode list. With regions, the
    // mask also covers everything outside them.
    def mask = channel.value(params.mask ?: file("${projectDir}/assets/NO_MASK"))
    if (params.regions)
        mask = REGIONS_MASK(mask, params.regions, fai, sql)
    def contact_args = sqlArgs([
        min_mapq: params.contacts_min_mapq,
        short_piece_length: params.contacts_short_piece_length,
        short_piece_min_mapq: params.contacts_short_piece_min_mapq,
        min_distance_in: params.contacts_cis_min_distance_inward,
        min_distance_out: params.contacts_cis_min_distance_outward,
        min_distance_same: params.contacts_cis_min_distance_same_strand,
        chromosomes: params.chromosomes])
    def methylation_args = sqlArgs([
        min_mapq: params.methylation_min_mapq,
        min_base_quality: params.methylation_min_base_quality,
        max_ch_fraction: params.methylation_max_ch_fraction,
        min_ch_calls: params.methylation_min_ch_calls,
        trim_r1_5p: params.methylation_trim_r1_5p, trim_r1_3p: params.methylation_trim_r1_3p,
        trim_r2_5p: params.methylation_trim_r2_5p, trim_r2_3p: params.methylation_trim_r2_3p,
        single_end: endedness == 'single' ? true : null,
        fill_in: params.methylation_fill_in,
        chromosomes: params.chromosomes])
    def contacts_filter = params.contacts_filter ?: file("${projectDir}/assets/contacts_filter.sql")
    def barcodes = params.cells_barcodes ?: file("${projectDir}/assets/NO_BARCODES")
    // The cell thresholds; an unset one is left out, so the SQL does not apply it.
    def cell_args = sqlArgs([
        min_reads: params.cells_min_reads,
        min_contacts: params.cells_min_contacts,
        min_cg_calls: params.cells_min_cg_calls,
        max_ch_level: params.cells_max_ch_level,
        use_barcodes: params.cells_barcodes ? true : null])

    // What each final file records about how it was made: the hich version and the settings
    // that shape that file, so a change to another setting does not rerun its task.
    def version = workflow.manifest.version
    def shared = ['assay', 'mode', 'endedness', 'reference_fasta', 'conversion_', 'hook', 'mask', 'regions', 'chromosomes']
    def cell_keys = single_cell ? ['cells_', 'pseudobulk'] : []
    def mcool_record = RunSettings.provenance(version, params, shared + cell_keys + ['contacts_', 'mcool_resolutions', 'normalization'])
    def scool_record = RunSettings.provenance(version, params, shared + ['contacts_', 'cells_', 'scool_resolutions'])
    // The enzymes place the fill-in bases the methylation filter drops.
    def bedgraph_record = RunSettings.provenance(version, params, shared + cell_keys + ['methylation_', 'contacts_enzymes'])
    def h5_record = RunSettings.provenance(version, params, shared + ['methylation_', 'cells_', 'contacts_enzymes'])

    // stop_after_qc: every QC table, then stop before any final file.
    def finals = !params.stop_after_qc
    if (!finals)
        log.info "hich: stopping after QC (stop_after_qc); no final files are written."
    def per_cell = finals && single_cell
    // The bulk outputs: a bulk run's, over every library, or a single-cell run's pseudobulk.
    def bulk_outputs = finals && (!single_cell || params.pseudobulk)

    def pairs: Channel<Path> = channel.empty()
    if (hic)
        pairs = CONTACTS(partitions, fai, sql, endedness)
    // Each partition's hits with its contacts; a methylation-only run has none.
    def hits_by_id = partitions.map { h -> record(id: h.baseName.replaceFirst('hits_', ''), hits: h) }
    def parts = hic
        ? hits_by_id
            .join(pairs.map { p -> record(id: p.baseName.replaceFirst('pairs_', ''), pairs: p) }, by: 'id')
            .map { r -> record(id: r.id, hits: r.hits, pairs: r.pairs) as Partition }
        : hits_by_id.map { r -> record(id: r.id, hits: r.hits, pairs: null) as Partition }
    def qc_tables = QC(parts, fragments, sql, record(hic: hic, endedness: endedness))
    def filtered_tables = FILTERED(parts, fai, mask, fragments, sql, contacts_filter, record(
        hic: hic, meth: meth, contact_args: contact_args, methylation_args: methylation_args))
    def all_tables = qc_tables.mix(filtered_tables)
        .flatMap { fs -> fs }
        .collect()
        .map { fs -> byName(fs) }
    def combined = QC_COMBINE(all_tables, byName(files("${projectDir}/assets/qc_empty/*.tsv")), barcodes, sql, mode, cell_args)
    qc_files = qc_files.mix(combined.flatMap { c -> c.tables })
    // The cells (qc/cells.tsv). `with_cells` holds one item if there are any and none
    // otherwise; the per-cell steps' inputs are combined with it, so with no cells they do
    // not run. That most likely means the thresholds suit the data badly.
    def cells = combined.map { c -> c.cells }
    def with_cells = combined.flatMap { c ->
        def found = c.cells.readLines().size() > 1
        if (single_cell && !found)
            log.warn "hich: no barcode passed the cell thresholds (cells_min_reads = ${params.cells_min_reads}), " +
                "so no per-cell file or pseudobulk is written. Compare the thresholds with " +
                "${workflow.outputDir}/qc/summary.tsv, change them in the params file and run again with -resume."
        found ? [true] : []
    }
    // The bulk outputs read cells.tsv too: every library in a bulk run, the cells otherwise.
    def cells_found = with_cells.combine(cells).map { _found, c -> c }

    def matrices: Channel<Path> = channel.empty()
    if (hic) {
        if (bulk_outputs) {
            def pairs_file = PAIRS_FILE(pairs.collect().map { ps -> byName(ps) },
                fai, mask, fragments, cells_found, sql, contacts_filter, contact_args)
            def hictk = HICTK(pairs_file, fai, params.mcool_resolutions, params.normalization, mcool_record)
            matrices = matrices.mix(hictk.flatMap { h -> [h.mcool, h.hic] })
        }
        if (per_cell) {
            def per_resolution = pairs.combine(channel.fromList(params.scool_resolutions))
                .combine(with_cells).map { p, r, _found -> tuple(p, r) }
            def scools = SCOOL(per_resolution,
                fai, mask, fragments, cells, sql, contacts_filter, contact_args)
            matrices = matrices.mix(MERGE_SCOOL(scools.groupBy(), scool_record))
        }
    }

    def methylation: Channel<Path> = channel.empty()
    if (meth) {
        def all_hits = query.map { q -> byName(q.partitions) }
        if (bulk_outputs) {
            methylation = methylation.mix(
                METH_BULK(all_hits, fai, mask, fragments, cells_found, sql, params.methylation_contexts, methylation_args, bedgraph_record).flatMap { fs -> fs })
        }
        if (per_cell) {
            def sc = METH_SC(with_cells.combine(all_hits).map { _found, hits -> hits }, fai, mask, fragments, cells, sql, params.methylation_contexts, methylation_args, h5_record)
            methylation = methylation.mix(sc.flatMap { m -> [m.h5, m.cellinfo] })
        }
    }

    publish:
    qc = qc_files
    bam = markdup.flatMap { m -> [m.bam, m.index] }
    hits = query.flatMap { q -> byName(q.partitions) + [q.manifest] }
    pairs = pairs
    matrices = matrices
    methylation = methylation
    reference = caching ? channel.empty() : built
}

// Published outputs, by what they are, under the output directory (-output-dir, `results`
// by default). Intermediates (prepared per-file BAMs, the per-partition .scool files and
// .pairs) stay in the work directory.
output {
    /** QC tables: conversion check, hook and overlap stats, markdup stats, and the combined tables. */
    qc: Channel<Path> {
        path 'qc'
    }
    /** The run's merged, duplicate-marked BAM and its index. */
    bam: Channel<Path> {
        path 'bam'
    }
    /** alnbase's partitioned hit tables and their manifest (written under hits/ by the task). */
    hits: Channel<Path> {
        path '.'
    }
    /** Every contact of each partition, unfiltered. */
    pairs: Channel<Path> {
        path 'pairs'
    }
    /** .mcool and .hic (bulk, and a single-cell run's pseudobulk), and one .scool per resolution (single-cell). */
    matrices: Channel<Path> {
        path 'matrices'
    }
    /** bedGraph per context (bulk, and a single-cell run's pseudobulk), and Amethyst H5 and cellInfo (single-cell). */
    methylation: Channel<Path> {
        path 'methylation'
    }
    /** Reference files hich built because it did not find them (see the params block's reference settings). */
    reference: Channel<Path> {
        path 'reference'
    }
}
