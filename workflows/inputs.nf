// Checks of the run's settings and sample sheet that the params block cannot express:
// allowed values, settings required only for some assays, and the sample sheet's rows.

nextflow.enable.types = true

include { Sample ; Conversion } from '../modules/local/types'

/**
 * Returns `value` if it is one of `allowed`; stops the run otherwise, naming the setting.
 */
def oneOf(name: String, value: String?, allowed: List<String>) -> String {
    if (value == null || value == '')
        error "hich: '${name}' must be set in the params file (see docs/config.md)"
    if (!(value in allowed))
        error "hich: '${name}' is '${value}'; it must be one of ${allowed}"
    return value
}

/**
 * Settings as alnbase-agg `-s name=value` arguments: lists joined by commas, unset ones left
 * out so the SQL takes its default.
 */
def sqlArgs(values: Map) -> String {
    return values.keySet()
        .findAll { k -> values[k] != null && values[k] != [] }
        .collect { k -> "-s ${k}=${values[k] instanceof List ? (values[k] as List).join(',') : values[k]}" }
        .join(' ')
}

/**
 * The hook file: one of the built-in hooks by name, or the user's own Python file.
 */
def hookFile(hook: String, projectDir: Path) -> Path {
    def builtin = [read_name: 'barcode_from_read_name.py', tag: 'barcode_from_tag.py',
                   file: 'barcode_from_file.py']
    if (hook in builtin.keySet())
        return file("${projectDir}/hooks/${builtin[hook]}")
    def f = file(hook)
    if (!f.exists())
        error "hich: hook '${hook}' is neither a built-in hook (${builtin.keySet().toSorted().join(', ')}) nor an existing file"
    return f
}

/**
 * A sample-sheet path: absolute, or relative to the sample sheet. Stops the run if the file
 * does not exist.
 */
def resolvePath(value: String, sheet: Path) -> Path {
    def f = value.startsWith('/') ? file(value) : file("${file("${sheet}").parent}/${value}")
    if (!f.exists())
        error "hich: input file ${value} does not exist"
    return f
}

/**
 * The sample sheet's rows. Stops the run if it has none, or if a column hich reads is
 * missing but a common other spelling of it is there (nf-core's `fastq_1`, `sample`, ...).
 */
def sheetRows(sheet: Path) -> List<Map<String,String>> {
    def rows = sheet.splitCsv(header: true, sep: '\t')
    if (!rows)
        error "hich: the sample sheet ${sheet} has no rows"
    def columns = (rows[0] as Map<String,String>).keySet()
    def spellings = [fastq_1: 'fastq1', fastq_2: 'fastq2', R1: 'fastq1', R2: 'fastq2', r1: 'fastq1',
                     r2: 'fastq2', read1: 'fastq1', read2: 'fastq2', fastq: 'fastq1',
                     sample: 'library', lib: 'library', Library: 'library', BAM: 'bam', CRAM: 'cram']
    def misspelled = spellings.keySet().toSorted().findAll { other -> other in columns && !(spellings[other] in columns) }
    if (misspelled) {
        def other = misspelled.toList()[0]
        def meant = spellings[other]
        error "hich: the sample sheet ${sheet} has a column '${other}' but no '${meant}'; did you mean '${meant}'? Columns hich reads: library, fastq1, fastq2, interleaved, bam, cram (see docs/config.md, Sample sheet)."
    }
    return rows.collect { row -> row as Map<String,String> }.toList()
}

/**
 * The endedness the sample sheet's FASTQ rows show: `paired` if every one has a fastq2 or
 * is interleaved, `single` if none does. Stops the run on a mix, or when every row is a
 * BAM or CRAM, whose endedness the sheet does not show.
 */
def sheetEndedness(sheet: Path) -> String {
    def fastq = sheetRows(sheet).findAll { row -> row.fastq1 }
    if (!fastq)
        error "hich: every sample-sheet row is a BAM or CRAM; set endedness (paired or single) in the params file"
    def paired = fastq.findAll { row -> row.fastq2 || (row.interleaved ?: '').toLowerCase() in ['true', 'yes', '1'] }
    if (paired && paired.size() != fastq.size())
        error "hich: the sample sheet mixes paired-end rows (with fastq2, or interleaved) and single-end rows; a run is all paired-end or all single-end, so run them separately"
    return paired ? 'paired' : 'single'
}

/**
 * The sample sheet's rows as Samples, checked: each row names a library and exactly one
 * input (FASTQ, or an aligned BAM/CRAM), with a fastq2 exactly when the endedness needs one.
 */
def readSampleSheet(sheet: Path, endedness: String) -> List<Sample> {
    def rows = sheetRows(sheet)
    def samples = rows.withIndex().collect { row, i ->
        def cells = row as Map<String,String>
        def n = i + 1
        def library = cells.library
        def fastq1 = cells.fastq1
        def fastq2 = cells.fastq2
        def aligned = cells.bam ?: cells.cram
        if (!library)
            error "hich: sample-sheet row ${n} has no library"
        if (aligned && fastq1)
            error "hich: sample-sheet row ${n} gives both FASTQ and an aligned file"
        if (!aligned && !fastq1)
            error "hich: sample-sheet row ${n} gives no input file (columns hich reads: fastq1, fastq2, bam, cram)"
        def interleaved = (cells.interleaved ?: '').toLowerCase() in ['true', 'yes', '1']
        def reads: List<Path> = []
        if (aligned) {
            reads = [resolvePath(aligned, sheet)]
        } else if (endedness == 'paired' && !interleaved) {
            if (!fastq2)
                error "hich: sample-sheet row ${n} has no fastq2, but endedness is paired"
            reads = [resolvePath(fastq1, sheet), resolvePath(fastq2, sheet)]
        } else {
            if (fastq2)
                error "hich: sample-sheet row ${n} has a fastq2, but endedness is ${endedness}"
            reads = [resolvePath(fastq1, sheet)]
        }
        record(
            id: "${library}_${n}",
            index: n,
            library: library,
            kind: aligned ? 'bam' : 'fastq',
            interleaved: interleaved,
            path: aligned ?: fastq1,
            row: cells,
            reads: reads
        ) as Sample
    }
    return samples.toList()
}

/**
 * Why the conversion read 1 shows (declared or detected) cannot be used with the run's
 * endedness and inputs, or null if it can. The caller stops the run with it: `error` raised
 * inside an included function called from an operator loses its message.
 */
def conversionProblem(r1: String, endedness: String, hic: Boolean, interleaved: Boolean) -> String? {
    if (endedness == 'single' && r1 == 'GA' && hic)
        return "hich: single-end GA reads cannot be used for Hi-C: reverse-complementing them for the aligner reverses their contacts. See docs/architecture.md (Alignment)."
    if (r1 == 'GA' && interleaved)
        return "hich: interleaved FASTQ with conversion_r1 = GA is not supported; give the reads as fastq1 and fastq2"
    return null
}

/**
 * The conversion a run declares. Methylation runs need conversion_chemistry; which read is
 * CT may be declared or left for the conversion check to detect from the reads. Paired reads
 * always have one CT and one GA read, so declaring either declares both.
 */
def declaredConversion(meth: Boolean, endedness: String, chemistry: String?, r1: String?, r2: String?) -> Conversion {
    if (!meth)
        return record(chemistry: 'none', r1: '', r2: '') as Conversion
    def chem = oneOf('conversion_chemistry', chemistry, ['CtoT', 'mCtoT'])
    def d1 = r1 ? oneOf('conversion_r1', r1, ['CT', 'GA']) : ''
    if (r2 && endedness == 'single')
        error "hich: conversion_r2 is set, but endedness is single"
    def d2 = r2 ? oneOf('conversion_r2', r2, ['CT', 'GA']) : ''
    if (d1 && d1 == d2)
        error "hich: conversion_r1 and conversion_r2 are both ${d1}; paired reads always have one CT and one GA read"
    if (endedness == 'paired' && d1 && !d2)
        d2 = opposite(d1)
    if (endedness == 'paired' && d2 && !d1)
        d1 = opposite(d2)
    return record(chemistry: chem, r1: d1, r2: d2) as Conversion
}

/** The other read's conversion: paired reads always have one CT and one GA read. */
def opposite(conversion: String) -> String {
    return conversion == 'CT' ? 'GA' : 'CT'
}

/** What the run will do, in a few lines, printed before anything starts. */
def runSummary(assay: String, mode: String, endedness: String, endedness_given: Boolean, samples: List<Sample>,
               conversion: Conversion, fasta: Path, from_cache: List<String>, building: List<String>,
               cache_dir: String, caching: Boolean, hook: String?, cells_min_reads: Integer,
               output_dir: String) -> String {
    def files = samples.size()
    def libraries = samples.collect { s -> s.library }.toSet().size()
    def conversion_text = conversion.chemistry == 'none' ? 'none (Hi-C only)'
        : conversion.r1 ? "${conversion.chemistry}, read 1 ${conversion.r1}${endedness == 'paired' ? ', read 2 ' + conversion.r2 : ''} (declared)"
        : "${conversion.chemistry}, which read is CT detected from the reads"
    def lines = [
        "hich: ${assay}, ${mode}, ${endedness}-end${endedness_given ? '' : ' (from the sample sheet)'}",
        "  inputs:      ${files} file${files == 1 ? '' : 's'} in ${libraries} librar${libraries == 1 ? 'y' : 'ies'}; duplicates are marked within each library",
        "  conversion:  ${conversion_text}",
        "  reference:   ${fasta}"]
    if (from_cache)
        lines = lines + ["  from cache:  ${from_cache.join(', ')}", "               (${cache_dir})"]
    if (building)
        lines = lines + ["  building:    ${building.join(', ')}"]
    if (building && caching)
        lines = lines + ["               (not found beside the FASTA or in the reference cache; kept in",
                         "               ${cache_dir} for later runs)"]
    if (building && !caching)
        lines = lines + ["               (not found beside the FASTA; published to ${output_dir}/reference,",
                         "               since reference_cache is none)"]
    lines = lines + ["  barcodes:    ${hook ? 'hook ' + hook : 'the library (bulk)'}"]
    if (mode == 'single_cell')
        lines = lines + ["  cells:       at least ${cells_min_reads} non-duplicate read pairs (cells_min_reads)"]
    lines = lines + ["  settings:    ${output_dir}/qc/run_settings.json"]
    return lines.join('\n') + '\n'
}
