// One 4DN .pairs file from the selected contacts of every partition, for hictk.

nextflow.enable.types = true

include { aggRun } from '../common'

process PAIRS_FILE {
    input:
    pairs: List<Path>
    fai: Path
    mask: Path
    fragments: Path
    sql: List<Path>
    contact_args: String        // the contact filters, as alnbase-agg -s arguments

    stage:
    stageAs sql, 'sql/*'

    output:
    file('run.pairs')

    script:
    def agg = aggRun(task.cpus, task.memory)
    """
    ${agg} sql/contacts_pairs.sql \\
      -s pairs='pairs_*.parquet' -s fai=${fai} -s mask=${mask} -s fragments=${fragments} ${contact_args} \\
      -s out=run.pairs
    """
}
