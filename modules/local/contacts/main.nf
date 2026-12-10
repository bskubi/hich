// Contacts from one alnbase partition: one row per contact, flipped and sorted, unfiltered.

nextflow.enable.types = true

include { aggRun ; cleanTemp } from '../common'

process CONTACTS {
    tag "${hits.baseName}"

    input:
    hits: Path
    fai: Path
    sql: List<Path>
    endedness: String              // paired or single

    stage:
    stageAs sql, 'sql/*'

    output:
    file("${hits.baseName.replaceFirst('hits', 'pairs')}.parquet")

    script:
    def agg = aggRun(task.cpus, task.memory.toMega())
    """
    ${cleanTemp()}
    ${agg} sql/contacts.sql \\
      -s hits=${hits} -s fai=${fai} -s endedness=${endedness} \\
      -s out=${hits.baseName.replaceFirst('hits', 'pairs')}.parquet
    """
}
