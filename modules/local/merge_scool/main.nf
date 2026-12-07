// The per-partition .scool files of one resolution, combined into one file.

nextflow.enable.types = true

process MERGE_SCOOL {
    tag "${resolution}"

    input:
    tuple(resolution: Integer, scools: Bag<Path>)

    output:
    file("run.${resolution}.scool")

    script:
    """
    alnbase-agg merge-scool run.${resolution}.scool ${scools.join(' ')}
    """
}
