// One .scool from one partition's selected contacts, at one resolution. Each cell is in one
// partition, so the files hold whole cells and are merged afterwards. Only the run's cells
// (qc/cells.tsv) are written.

nextflow.enable.types = true

include { aggRun ; cleanTemp } from '../common'

process SCOOL {
    tag "${pairs.baseName}:${resolution}"

    input:
    tuple(pairs: Path, resolution: Integer)
    fai: Path
    mask: Path
    fragments: Path
    cells: Path
    sql: List<Path>
    contacts_filter: Path       // the run's own contact rule, or assets/contacts_filter.sql
    contact_args: String        // the contact filters, as alnbase-agg -s arguments

    stage:
    stageAs sql, 'sql/*'
    stageAs contacts_filter, 'contacts_filter/contacts_filter.sql'

    output:
    tuple(resolution, file("${pairs.baseName}.${resolution}.scool"))

    script:
    def agg = aggRun(task.cpus, task.memory.toMega())
    """
    ${cleanTemp()}
    ${agg} -I contacts_filter sql/contacts_scool.sql \\
      -s pairs=${pairs} -s fai=${fai} -s mask=${mask} -s fragments=${fragments} -s cells=${cells} \\
      -s resolution=${resolution} ${contact_args} \\
      -s out=${pairs.baseName}.${resolution}.scool
    """
}
