// Checks one methylation input's conversion before anything is aligned, or finds it when the
// params file does not declare it.
//
// Counts bases in the first 100,000 reads of each read (R1, and R2 if paired) and decides
// which conversion each shows (bin/conversion_composition.awk explains the rules). Declared:
// a mismatch stops the run unless --force is given; for mCtoT (TAPS) a read that shows
// neither conversion (little CpG methylation) is reported as unclear, not stopped. Not declared: the
// reads must show it clearly (one CT and one GA read, if paired), or the run stops and asks
// for it to be declared.

nextflow.enable.types = true

include { Sample } from '../types'

record ConversionCheckSettings {
    chemistry: String           // CtoT or mCtoT
    r1: String                  // CT or GA, or '' to detect it
    r2: String                  // CT or GA, or '' to detect it or for single-end
    endedness: String              // paired or single
    force: Boolean              // report a mismatch but do not stop
}

process CONVERSION_CHECK {
    tag "${sample.id}"

    input:
    sample: Sample
    fasta: Path                     // for CRAM input
    fai: Path
    settings: ConversionCheckSettings

    output:
    // r1: the conversion read 1 shows, as declared or as detected
    record(id: sample.id, tsv: file("${sample.id}.conversion_check.tsv"), r1: eval('cat conversion_r1'))

    script:
    // Each read file as a stream of sequences in sequencing orientation.
    def reads = sample.reads
    def streams: Map<String,String>
    if (sample.kind == 'bam') {
        def reference = sample.path.endsWith('.cram') ? "--reference ${fasta}" : ''
        streams = settings.endedness == 'paired'
            ? [R1: "samtools fastq ${reference} -f 0x40 -F 0x900 ${reads[0]}",
               R2: "samtools fastq ${reference} -f 0x80 -F 0x900 ${reads[0]}"]
            : [R1: "samtools fastq ${reference} -F 0x900 ${reads[0]}"]
    } else if (sample.interleaved) {
        streams = [R1: "zcat -f ${reads[0]} | paste - - - - - - - - | cut -f 1-4 | tr '\\t' '\\n'",
                   R2: "zcat -f ${reads[0]} | paste - - - - - - - - | cut -f 5-8 | tr '\\t' '\\n'"]
    } else if (settings.endedness == 'paired') {
        streams = [R1: "zcat -f ${reads[0]}", R2: "zcat -f ${reads[1]}"]
    } else {
        streams = [R1: "zcat -f ${reads[0]}"]
    }
    def declared = [R1: settings.r1, R2: settings.r2]
    def tsv = "${sample.id}.conversion_check.tsv"
    def counts = streams.keySet().toSorted().collect { read ->
        "{ ${streams[read]} || true; } | head -n 400000 | conversion_composition.awk -v input='${sample.path}' " +
        "-v read=${read} -v declared=${declared[read]} -v chemistry=${settings.chemistry} >> ${tsv}"
    }.join('\n    ')
    def paired = settings.endedness == 'paired'
    """
    set -o pipefail
    printf 'input_file\\tread\\tchemistry\\tdeclared\\tC\\tG\\tT\\tA\\tCG\\tTG\\tCA\\tcpg_converted\\tdetected\\tverdict\\n' > ${tsv}
    ${counts}

    if [ -n "${settings.r1}" ]; then
        # Declared: check it.
        if grep -q 'fail\$' ${tsv} && [ "${settings.force}" != "true" ]; then
            echo "hich: the reads in ${sample.path} do not match the declared conversion" >&2
            echo "(conversion_r1 = ${settings.r1}, conversion_r2 = ${settings.r2}). Measured composition:" >&2
            column -t ${tsv} >&2
            ${settings.chemistry == 'CtoT'
                ? 'echo "The CT read should have far fewer C than G; the GA read far fewer G than C." >&2'
                : 'echo "cpg_converted (the fraction of CpGs converted) should be positive in the CT read, negative in the GA read." >&2'}
            echo "Leave conversion_r1 and conversion_r2 out of the params file to have hich detect them." >&2
            echo "See docs/config.md (Conversion). Pass --force to run anyway." >&2
            exit 1
        fi
        echo ${settings.r1} > conversion_r1
    else
        # Not declared: detect it. (No early `exit 0`: Nextflow reads the r1 output after the script.)
        r1=\$(awk -F '\\t' '\$2 == "R1" { print \$13 }' ${tsv})
        r2=\$(awk -F '\\t' '\$2 == "R2" { print \$13 }' ${tsv})
        case "${paired}:\$r1:\$r2" in
            true:CT:GA|true:GA:CT|false:CT:|false:GA:) ;;
            *)
                echo "hich: cannot tell the conversion of ${sample.path} from its reads" >&2
                echo "(read 1 shows: \$r1${paired ? ', read 2 shows: \$r2' : ''}). Measured composition:" >&2
                column -t ${tsv} >&2
                echo "Check that conversion_chemistry (${settings.chemistry}) is right, or declare the conversion" >&2
                echo "with conversion_r1${paired ? ' and conversion_r2' : ''} in the params file. See docs/config.md (Conversion)." >&2
                exit 1 ;;
        esac
        echo \$r1 > conversion_r1
    fi
    """
}
