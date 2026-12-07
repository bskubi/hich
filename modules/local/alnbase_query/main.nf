// One alnbase run over the whole run's BAM, for both modalities: methylation calls and the
// alignment ends contacts are built from. Output is partitioned: by barcode for single-cell
// runs, so each cell (and each read pair) is in one file; by read name for bulk runs.

nextflow.enable.types = true

process ALNBASE_QUERY {
    input:
    bam: Path
    index: Path
    aref: Path
    query_files: List<Path>     // the chemistry's query file and/or pairs.toml
    strand_file: Path
    single_cell: Boolean        // partition by barcode (CB), not by read name
    shards_per_worker: Integer

    output:
    record(partitions: files('hits/hits_*.parquet'), manifest: file('hits/hits.manifest.json'))

    script:
    def queries = query_files.collect { f -> "--query-file ${f}" }.join(' ')
    // The record fields the SQL reads, the barcode (CB) and alnbase overlap's fragment length (XL).
    def fields = 'qname,is_first_in_template,mapq,is_reverse,is_unmapped,is_secondary,' +
        'is_supplementary,is_duplicate,is_qc_fail,CB:Z,XL:i'
    def partition = single_cell ? '--partition-by CB:Z' : ''
    """
    mkdir hits
    alnbase query --parquet ${queries} --query-file ${strand_file} \\
      -F ${fields} ${partition} \\
      -@ ${task.cpus} --shards-per-worker ${shards_per_worker} \\
      ${bam} ${aref} hits/hits.parquet
    """
}
