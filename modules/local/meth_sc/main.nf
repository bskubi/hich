// Single-cell methylation: one Amethyst H5 file holding every selected context, and the
// cellInfo table, for the run's cells (qc/cells.tsv).

nextflow.enable.types = true

include { aggRun ; cleanTemp ; recordSettings } from '../common'

process METH_SC {
    input:
    hits: List<Path>
    fai: Path
    mask: Path
    fragments: Path                 // the binned digest, for the fill-in bases; or assets/NO_FRAGMENTS
    cells: Path
    sql: List<Path>
    contexts: List<String>          // e.g. [CG, CH]
    methylation_args: String        // the methylation filters, as alnbase-agg -s arguments
    provenance: String              // recorded in the .h5 (lib/RunSettings.groovy)

    stage:
    stageAs sql, 'sql/*'

    output:
    record(h5: file('run.h5'), cellinfo: file('run.cellInfo.txt'))

    script:
    def agg = aggRun(task.cpus, task.memory.toMega())
    // Each run replaces only its own context's group, so the contexts are written into the
    // same file one after another.
    def runs = contexts.collect { ctx ->
        "${agg} sql/meth_amethyst.sql \${common} -s relation=m${ctx} -s context=${ctx} -s out=run.h5"
    }.join('\n')
    """
    ${cleanTemp()}
    common="-s hits=hits_*.parquet -s fai=${fai} -s mask=${mask} -s fragments=${fragments} -s cells=${cells} \\
      ${methylation_args}"
    ${runs}
    ${recordSettings(provenance, 'run.h5')}
    ${agg} sql/meth_cellinfo.sql \${common} -s out=run.cellInfo.txt
    """
}
