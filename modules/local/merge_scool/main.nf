// The per-partition .scool files of one resolution, combined into one file.

nextflow.enable.types = true

include { recordSettings } from '../common'

process MERGE_SCOOL {
    tag "${resolution}"

    input:
    tuple(resolution: Integer, scools: Bag<Path>)
    provenance: String              // recorded in the .scool (lib/RunSettings.groovy)

    output:
    file("run.${resolution}.scool")

    script:
    """
    alnbase-agg merge-scool run.${resolution}.scool ${scools.join(' ')}
    ${recordSettings(provenance, "run.${resolution}.scool")}
    """
}
