// One 4DN .pairs file from the selected contacts of every partition, for hictk: every
// library of a bulk run, or the cells of a single-cell run (its pseudobulk).

nextflow.enable.types = true

include { aggRun ; cleanTemp } from '../common'

process PAIRS_FILE {
    input:
    pairs: List<Path>
    fai: Path
    mask: Path
    fragments: Path
    cells: Path                 // qc/cells.tsv: the barcodes written
    sql: List<Path>
    contacts_filter: Path       // the run's own contact rule, or assets/contacts_filter.sql
    contact_args: String        // the contact filters, as alnbase-agg -s arguments

    stage:
    stageAs sql, 'sql/*'
    stageAs contacts_filter, 'contacts_filter/contacts_filter.sql'

    output:
    file('run.pairs')

    script:
    def agg = aggRun(task.cpus, task.memory.toMega())
    """
    ${cleanTemp()}
    ${agg} -I contacts_filter sql/contacts_pairs.sql \\
      -s pairs='pairs_*.parquet' -s fai=${fai} -s mask=${mask} -s fragments=${fragments} -s cells=${cells} ${contact_args} \\
      -s out=run.pairs
    """
}
