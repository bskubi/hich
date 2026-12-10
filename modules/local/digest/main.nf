// The restriction fragments of the reference, for the same-fragment contact filter, as a
// reference file: built once per reference and set of enzymes, then found beside the FASTA
// or in the reference cache (`<fasta>.<enzymes>.digest.parquet`). One `cooler digest`
// per enzyme, concatenated (the union of their cut sites is used), each fragment with the
// enzyme's fill-in length (its 5' overhang, from Biopython; 0 for blunt and 3' overhangs),
// binned by 1 kb with sql/fragment_bins.sql so the filters only read it.

nextflow.enable.types = true

include { aggRun ; cleanTemp } from '../common'

process DIGEST {
    tag "${enzymes.join('_')}"

    input:
    fasta: Path
    fai: Path                   // staged beside the FASTA, so cooler does not index it again
    enzymes: List<String>       // sorted; the file name lists them in this order
    bins_sql: Path              // sql/fragment_bins.sql

    output:
    file("${fasta.name}.${enzymes.join('_')}.digest.parquet")

    script:
    def out = "${fasta.name}.${enzymes.join('_')}.digest.parquet"
    def digests = enzymes.collect { e ->
        "fill=\$(python -c 'from Bio.Restriction import ${e}; print(max(-${e}.ovhg, 0))')" +
        " && cooler digest chrom.sizes ${fasta} ${e} | awk -v fill=\$fill -v OFS='\\t' '{print \$0, fill}'"
    }
    """
    ${cleanTemp()}
    set -o pipefail
    cut -f 1,2 ${fai} > chrom.sizes
    ( ${digests.join(' && ')} ) > fragments.bed
    ${aggRun(task.cpus, task.memory.toMega())} \\
      ${bins_sql} -s fragments=fragments.bed -s out=${out}
    """
}
