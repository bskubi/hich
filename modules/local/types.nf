// Record types shared by the entry workflow and the modules.

nextflow.enable.types = true

/**
 * One row of the sample sheet: one input file (FASTQ, interleaved FASTQ, BAM or CRAM).
 * `reads` are staged into a task that takes a Sample; `path` is the file as the sample
 * sheet names it, kept for messages and the read group's DS field.
 */
record Sample {
    id: String
    index: Integer              // the row's number in the sheet, from 1; suffixes its read names
    library: String
    kind: String                // 'fastq' or 'bam' (BAM or CRAM)
    interleaved: Boolean
    path: String
    row: Map<String,String>     // every sample-sheet column, for the hook (ctx.row)
    reads: List<Path>
}

/** One alnbase partition: its hit table, and its contacts table in a Hi-C run (null otherwise). */
record Partition {
    id: String
    hits: Path
    pairs: Path?
}

/**
 * Where each reference file a run needs comes from (workflows/reference.nf). A path is a file
 * found beside the FASTA, given by a setting, or in the reference cache; null means it is built.
 */
record ReferencePlan {
    cache_dir: String           // the FASTA's reference-cache folder, or '' when not looked up
    fai: Path?
    aref: Path?
    index_prefix: String?       // the aligner's index prefix, when found; null when built (or not aligning)
    fragments: Path?            // the binned restriction fragments, when found
    sources: Map<String,String> // file -> where it came from ('built' if built), for run_settings.json
    from_cache: List<String>    // labels, for the startup summary
    building: List<String>
}

/** The conversion a methylation run declares (r1, r2 empty when it is to be detected). */
record Conversion {
    chemistry: String           // CtoT, mCtoT, or none (Hi-C only)
    r1: String                  // CT, GA, or ''
    r2: String
}
