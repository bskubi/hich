// QC counts of one partition, before any filter: from its hits, and from its contacts in a
// Hi-C run. Takes no filter settings, so changing a filter never reruns it. The restriction
// digest (a reference file) places methylation calls by their distance from a cut site.

nextflow.enable.types = true

include { aggRun ; cleanTemp } from '../common'

include { Partition } from '../types'

record QcSettings {
    hic: Boolean
    endedness: String
}

process QC {
    tag "${part.id}"

    input:
    part: Partition
    fragments: Path             // the binned digest, or assets/NO_FRAGMENTS
    sql: List<Path>
    settings: QcSettings

    stage:
    stageAs sql, 'sql/*'

    output:
    files("${part.id}.*.parquet")

    script:
    def agg = aggRun(task.cpus, task.memory.toMega())
    def contacts = settings.hic ? "${agg} sql/qc_pairs.sql -s pairs=${part.pairs} -s out=${part.id}" : ''
    """
    ${cleanTemp()}
    ${agg} sql/qc_hits.sql -s hits=${part.hits} -s endedness=${settings.endedness} \\
      -s fragments=${fragments} -s out=${part.id}
    ${contacts}
    """
}
