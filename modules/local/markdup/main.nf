// The one step that sees the whole run: merge every input file's prepared BAM and mark
// duplicates, barcode-aware. Duplicates are marked, not removed. -c clears duplicate flags an
// input BAM already carries, so they are decided again for the whole run.

nextflow.enable.types = true

process MARKDUP {
    // CPUs and memory from nextflow.config (withName: MARKDUP).

    input:
    prepped: List<Path>

    output:
    record(bam: file('run.bam'), index: file('run.bam.csi'), stats: file('markdup.txt'))

    script:
    """
    set -o pipefail
    samtools merge -@ ${task.cpus} -u -o - ${prepped.join(' ')} \\
      | samtools markdup -@ ${task.cpus} -c -S --barcode-tag CB \\
          -s -f markdup.txt --write-index -T markdup_tmp - run.bam
    """
}
