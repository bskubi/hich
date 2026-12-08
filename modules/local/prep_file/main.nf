// One input file, one pipe: align (FASTQ) or add a read group and group by read name
// (BAM/CRAM); run the hook (or, without one, label the records with hich tag) and make read
// names unique across the run (`:f<row>` appended); resolve mate overlap (paired-end), fix
// mate fields and sort by coordinate. See docs/decisions/0001-alignment-and-bam-prep.md.

nextflow.enable.types = true

include { Sample } from '../types'

record PrepFileSettings {
    hic: Boolean                // split alignments are kept for contacts (--hic)
    chemistry: String           // CtoT, mCtoT or none
    r1: String                  // CT, GA, or '' for Hi-C only
    endedness: String              // paired or single
    index: String               // the staged minibwa index prefix's file name, or ''
}

process PREP_FILE {
    tag "${sample.id}"
    // CPUs and memory from nextflow.config (withName: PREP_FILE): the aligner's, plus
    // samtools sort's at the end of the same pipe (see the script).

    input:
    sample: Sample
    fasta: Path
    fai: Path
    index_files: List<Path>         // minibwa's index files: .l2b, and .mbw (.meth.mbw for CtoT)
    hook: Path?                     // the user hook; null without one (bulk)
    settings: PrepFileSettings

    output:
    record(
        id: sample.id,
        bam: file("${sample.id}.prepped.bam"),
        hook_stats: file("${sample.id}.hook.tsv"),
        overlap_stats: file("${sample.id}.overlap.tsv", optional: true)
    )

    script:
    def reads = sample.reads
    def threads = task.cpus
    // samtools sort: half the task's CPUs, and the task's memory left after minibwa's index
    // (its files' size, which minibwa holds) and 3 GB for minibwa's read batches (about 1.8 GB
    // on hg38) and the rest of the pipe, split between the sort threads: 256 MB to 2 GB each.
    // samtools sort spills to temporary files past that, so a smaller share is slower, never
    // a failure.
    def sort_threads = threads > 1 ? threads.intdiv(2) : 1
    def task_mb = task.memory ? task.memory.toMega() : 0
    def rg = "@RG\\tID:${sample.id}\\tSM:${sample.library}\\tLB:${sample.library}\\tDS:${sample.path}"
    def first = ''

    // The read declared CT goes first: minibwa --meth converts read 1 C->T and read 2 G->A,
    // and alnbase's directional strand file takes read 1 as the converted strand. Single-end
    // GA reads are reverse-complemented into CT reads (methylation-only runs; the workflow
    // refuses them for Hi-C). Interleaved FASTQ needs no option: minibwa detects the pairs.
    def fastqs = ''
    if (sample.kind == 'fastq') {
        if (settings.endedness == 'single') {
            fastqs = settings.r1 == 'GA' ? "<(seqtk seq -r ${reads[0]})" : "${reads[0]}"
        } else if (sample.interleaved) {
            fastqs = "${reads[0]}"
        } else {
            fastqs = settings.r1 == 'GA' ? "${reads[1]} ${reads[0]}" : "${reads[0]} ${reads[1]}"
        }
    }

    if (sample.kind == 'bam') {
        def reference = sample.path.endsWith('.cram') ? "--reference ${fasta}" : ''
        // Pre-aligned files are grouped by read name here: their order is unknown.
        first = "samtools addreplacerg ${reference} -m overwrite_all -w -r '${rg}' -u -o - ${reads[0]} " +
                "| samtools collate -O -u - collate_tmp"
    } else {
        // One command for every modality (docs/decisions/0007-minibwa.md):
        //   --meth          CtoT: align in three letters, read 1 C->T and read 2 G->A
        //   --hic           Hi-C: -5P, the 5'-most piece primary, no pairing or mate rescue
        //   -5              otherwise: the 5'-most piece primary, pairing kept
        //   -s 20 -m 20     paired-end Hi-C: align 5' pieces of 20-30 bp before a junction,
        //                   which the defaults (-s 30 -m 25) drop, leaving the read placed by
        //                   the piece after the junction. The contact filter on short pieces
        //                   removes the ones placed with an unwarranted MAPQ. Single-end Hi-C
        //                   keeps the defaults: its contacts come from every consecutive pair
        //                   of pieces, and each piece is judged by the read's primary MAPQ, so
        //                   a spurious short piece would give two contacts no filter can see,
        //                   while a dropped one only loses a junction.
        def meth = settings.chemistry == 'CtoT' ? '--meth' : ''
        def mode = !settings.hic ? '-5' : (settings.endedness == 'paired' ? '--hic -s 20 -m 20' : '--hic')
        // minibwa writes every record of a read pair together, in input order, so its output
        // goes on without samtools collate, whose reading everything before writing anything
        // held the rest of the pipe back until alignment ended. hich edit stops if a read name
        // comes back after other reads. samtools view turns the SAM into BAM in its own process.
        first = "minibwa map ${meth} ${mode} -t ${threads} -R '${rg}' ${settings.index} ${fastqs} " +
                "| samtools view -u -"
    }

    // With a hook, hich edit runs it; without one (bulk), hich tag writes the library as the
    // barcode. Both append the read-name suffix, check the grouping and write the counts.
    def label = hook != null ? "hich edit --hook ${hook}" : 'hich tag'
    def overlap = settings.endedness == 'paired'
        ? "| alnbase overlap --contained flag --split-secondary --keep r1 --stats ${sample.id}.overlap.tsv - -"
        : ''
    def row = groovy.json.JsonOutput.toJson(sample.row).replace("'", "'\\''")
    """
    set -o pipefail
    printf '%s\\n' '${row}' > row.json
    index_mb=\$(stat -L -c %s /dev/null ${index_files.join(' ')} | awk '{ n += \$1 } END { print int(n / 1048576) }')
    sort_mb=\$(( (${task_mb} - index_mb - 3072) / ${sort_threads} ))
    if [ ${task_mb} -eq 0 ]; then sort_mb=768; fi
    if [ \$sort_mb -lt 256 ]; then sort_mb=256; elif [ \$sort_mb -gt 2048 ]; then sort_mb=2048; fi

    ${first} \\
      | ${label} --row row.json --path '${sample.path}' \\
          --stats ${sample.id}.hook.tsv \\
          --read-suffix ':f${sample.index}' \\
      ${overlap} \\
      | samtools fixmate -m -u - - \\
      | samtools sort -@ ${sort_threads} -m \${sort_mb}M -T sort_tmp -o ${sample.id}.prepped.bam -
    """
}
