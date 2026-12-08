// Bulk contact matrices: .mcool at every resolution, and .hic. Raw counts are kept; each
// normalisation in `normalization` is stored alongside as weights (per chromosome,
// hictk's --mode cis, named e.g. SCALE). hictk convert copies the weights into the .hic.

nextflow.enable.types = true

include { recordSettings } from '../common'

process HICTK {
    input:
    pairs: Path
    fai: Path                       // contig names and sizes (its first two columns)
    resolutions: List<Integer>
    normalization: List<String>     // hictk balance methods; [] for none
    provenance: String              // recorded in the .mcool; a .hic has no place for it

    output:
    record(mcool: file('run.mcool'), hic: file('run.hic'))

    script:
    def base = resolutions.min()
    // hictk takes 1-20 threads (load and convert 2-20) and refuses any other count, so the
    // task's CPUs are clamped to that range. vc has no threads option.
    def threads = Math.min(Math.max(task.cpus as Integer, 1), 20)
    def threads2 = Math.max(threads, 2)
    def balance = normalization.collect { m ->
        def t = m.toLowerCase() == 'vc' ? '' : "--threads ${threads}"
        "hictk balance ${m.toLowerCase()} --mode cis ${t} run.mcool"
    }.join('\n')
    """
    set -o pipefail
    cut -f 1,2 ${fai} > chrom.sizes
    hictk load -f 4dn --chrom-sizes chrom.sizes --bin-size ${base} --assume-sorted \\
      --threads ${threads2} ${pairs} run.${base}.cool
    hictk zoomify --threads ${threads} --resolutions ${resolutions.join(' ')} \\
      run.${base}.cool run.mcool
    ${balance}
    ${recordSettings(provenance, 'run.mcool')}
    hictk convert --threads ${threads2} run.mcool run.hic
    """
}
