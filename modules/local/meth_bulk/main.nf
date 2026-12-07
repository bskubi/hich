// Bulk methylation: one bedGraph per selected context, from every partition's calls.

nextflow.enable.types = true

include { aggRun } from '../common'

process METH_BULK {
    input:
    hits: List<Path>
    fai: Path
    mask: Path
    sql: List<Path>
    contexts: List<String>          // e.g. [CG, CH]
    methylation_args: String        // the methylation filters, as alnbase-agg -s arguments

    stage:
    stageAs sql, 'sql/*'

    output:
    files('run.*.bedGraph')

    script:
    def agg = aggRun(task.cpus, task.memory)
    def runs = contexts.collect { ctx ->
        "${agg} sql/meth_bedgraph.sql \${common} -s relation=m${ctx} -s out=run.${ctx}.bedGraph"
    }.join('\n')
    """
    common="-s hits=hits_*.parquet -s fai=${fai} -s mask=${mask} \\
      ${methylation_args}"
    ${runs}
    """
}
