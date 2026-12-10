// Every partition's QC tables summed into one tidy TSV each, then one row per barcode
// (summary.tsv), the cells (cells.tsv) and what the filters kept (filtered.tsv). See sql/qc_summary.sql.

nextflow.enable.types = true

include { aggRun ; cleanTemp } from '../common'

process QC_COMBINE {
    input:
    parts: List<Path>
    empty: List<Path>
    barcodes: Path
    sql: List<Path>
    mode: String                // bulk or single_cell
    cell_args: String           // the cell thresholds (and use_barcodes), as alnbase-agg -s arguments

    stage:
    stageAs empty, 'empty/*'
    stageAs sql, 'sql/*'

    output:
    record(tables: files('*.tsv'), cells: file('cells.tsv'))

    script:
    def agg = aggRun(task.cpus, task.memory.toMega())
    """
    ${cleanTemp()}
    # One table per name: <partition>.<table>.parquet.
    for table in \$(ls *.parquet | awk -F. '{print \$(NF-1)}' | grep -v '^filtered_' | sort -u); do
      ${agg} sql/qc_sum.sql -s "parts=*.\${table}.parquet" -s out=\${table}.tsv
    done
    ${agg} sql/qc_sum.sql -s "parts=*.filtered_*.parquet" -s out=filtered_counts.tsv
    # A run without contacts or methylation has no such table; the summary reads an empty one.
    have() { [ -e \$1.tsv ] && echo \$1.tsv || echo empty/\$1.tsv; }
    ${agg} sql/qc_summary.sql -s reads=reads.tsv -s contact_cis=\$(have contact_cis) \\
      -s meth_calls=\$(have meth_calls) -s filtered=filtered_counts.tsv -s mode=${mode} \\
      -s barcodes=${barcodes} ${cell_args}
    rm filtered_counts.tsv
    """
}
