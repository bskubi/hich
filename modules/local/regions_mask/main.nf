// The mask of a run with `regions`: the run's mask plus everything outside the regions
// (sql/regions_mask.sql). Every filter reads only the mask, so this is all `regions` needs.

nextflow.enable.types = true

include { aggRun ; cleanTemp } from '../common'

process REGIONS_MASK {
    input:
    mask: Path
    regions: Path
    fai: Path
    sql: List<Path>

    stage:
    stageAs sql, 'sql/*'

    output:
    file('regions_mask.bed')

    script:
    """
    ${cleanTemp()}
    ${aggRun(task.cpus, task.memory.toMega())} sql/regions_mask.sql \\
      -s mask=${mask} -s regions=${regions} -s fai=${fai} -s out=regions_mask.bed
    """
}
