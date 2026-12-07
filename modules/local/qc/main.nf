// QC counts of one partition, before any filter: from its hits, and from its contacts in a
// Hi-C run. Takes no filter settings, so changing a filter never reruns it.

nextflow.enable.types = true

include { aggRun } from '../common'

include { Partition } from '../types'

record QcSettings {
    hic: Boolean
    layout: String
}

process QC {
    tag "${part.id}"

    input:
    part: Partition
    sql: List<Path>
    settings: QcSettings

    stage:
    stageAs sql, 'sql/*'

    output:
    files("${part.id}.*.parquet")

    script:
    def agg = aggRun(task.cpus, task.memory)
    def contacts = settings.hic ? "${agg} sql/qc_pairs.sql -s pairs=${part.pairs} -s out=${part.id}" : ''
    """
    ${agg} sql/qc_hits.sql -s hits=${part.hits} -s layout=${settings.layout} -s out=${part.id}
    ${contacts}
    """
}
