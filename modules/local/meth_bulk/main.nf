// Bulk methylation: one bedGraph per selected context, from every partition's calls: every
// library of a bulk run, or the cells of a single-cell run (its pseudobulk).

nextflow.enable.types = true

include { aggRun ; cleanTemp ; recordSettings } from '../common'

process METH_BULK {
    input:
    hits: List<Path>
    fai: Path
    mask: Path
    fragments: Path                 // the binned digest, for the fill-in bases; or assets/NO_FRAGMENTS
    cells: Path                     // qc/cells.tsv: the barcodes written
    sql: List<Path>
    contexts: List<String>          // e.g. [CG, CH]
    methylation_args: String        // the methylation filters, as alnbase-agg -s arguments
    provenance: String              // recorded in each bedGraph (lib/RunSettings.groovy)

    stage:
    stageAs sql, 'sql/*'

    output:
    files('run.*.bedGraph')

    script:
    def agg = aggRun(task.cpus, task.memory.toMega())
    def runs = contexts.collect { ctx ->
        "${agg} sql/meth_bedgraph.sql \${common} -s relation=m${ctx} -s out=run.${ctx}.bedGraph"
    }.join('\n')
    """
    ${cleanTemp()}
    common="-s hits=hits_*.parquet -s fai=${fai} -s mask=${mask} -s fragments=${fragments} -s cells=${cells} \\
      ${methylation_args}"
    ${runs}
    ${recordSettings(provenance, 'run.*.bedGraph')}
    """
}
