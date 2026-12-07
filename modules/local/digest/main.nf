// The restriction fragments of the reference, for the same-fragment contact filter, as a
// reference file: built once per reference and set of enzymes, then found beside the FASTA
// or in the reference cache (`<fasta>.<enzymes>.fragments.parquet`). One `cooler digest`
// per enzyme, concatenated (the union of their cut sites is used), binned by 1 kb with
// sql/fragment_bins.sql so the contact filters only read it.

nextflow.enable.types = true

include { aggRun } from '../common'

process DIGEST {
    tag "${enzymes.join('+')}"

    input:
    fasta: Path
    fai: Path                   // staged beside the FASTA, so cooler does not index it again
    enzymes: List<String>       // sorted; the file name lists them in this order
    bins_sql: Path              // sql/fragment_bins.sql

    output:
    file("${fasta.name}.${enzymes.join('+')}.fragments.parquet")

    script:
    def out = "${fasta.name}.${enzymes.join('+')}.fragments.parquet"
    """
    set -o pipefail
    cut -f 1,2 ${fai} > chrom.sizes
    ( ${enzymes.collect { e -> "cooler digest chrom.sizes ${fasta} ${e}" }.join(' && ')} ) > fragments.bed
    ${aggRun(task.cpus, task.memory)} \\
      ${bins_sql} -s fragments=fragments.bed -s out=${out}
    """
}
