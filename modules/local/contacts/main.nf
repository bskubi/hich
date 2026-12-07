// Contacts from one alnbase partition: one row per contact, flipped and sorted, unfiltered.

nextflow.enable.types = true

include { aggRun } from '../common'

process CONTACTS {
    tag "${hits.baseName}"

    input:
    hits: Path
    fai: Path
    sql: List<Path>
    layout: String              // paired or single

    stage:
    stageAs sql, 'sql/*'

    output:
    file("${hits.baseName.replaceFirst('hits', 'pairs')}.parquet")

    script:
    def agg = aggRun(task.cpus, task.memory)
    """
    ${agg} sql/contacts.sql \\
      -s hits=${hits} -s fai=${fai} -s layout=${layout} \\
      -s out=${hits.baseName.replaceFirst('hits', 'pairs')}.parquet
    """
}
