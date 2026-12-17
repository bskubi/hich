// Where the run's reference files come from. Each is taken from the setting that names it,
// else from beside the FASTA under a fixed name, else from the reference cache; what is
// still missing is built by the workflow (modules/local/reference, modules/local/digest) and
// copied into the cache for later runs. See docs/config.md (Reference).
//
//   <fasta>.fai                              the FASTA index
//   <fasta>.aref                             the alnbase index
//   <fasta>.amb + .ann + .pac + .bwt.2bit.64 bwa-mem3's index (reference_bwamem3_index names another prefix);
//                                            CtoT: <fasta>.meth.amb, .meth.ann, .meth.pac and
//                                            .meth.bwt.2bit.64 in place of .bwt.2bit.64
//   <fasta>.l2b + .mbw (CtoT: + .meth.mbw)   minibwa's index, with aligner: minibwa
//                                            (reference_minibwa_index names another prefix)
//   <fasta>.<enzymes>.digest.parquet         the binned restriction fragments (Hi-C with contacts_enzymes)

nextflow.enable.types = true

include { ReferencePlan } from '../modules/local/types'

/**
 * Which reference files are found where, and which must be built. `cache` is the
 * reference_cache setting (unset: ~/.hich/references; 'none': no cache). The cache folder is
 * looked up only when something is not beside the FASTA, since naming it hashes the FASTA.
 */
def locateReference(fasta: Path, cache: String?, aligning: Boolean, ctot: Boolean,
                    enzymes: List<String>, aligner: String, index: String?) -> ReferencePlan {
    // The aligner's index: a prefix the setting gives must be complete; the FASTA's own may not be.
    def setting = aligner == 'minibwa' ? 'reference_minibwa_index' : 'reference_bwamem3_index'
    def prefix = index ?: "${fasta}"
    def missing = indexFiles(prefix, ctot, aligner).findAll { f -> !f.exists() }.collect { f -> f.name }
    if (aligning && missing && index)
        error "hich: the ${aligner} index ${prefix} is incomplete; missing ${missing.toList()}. Build it (${aligner} index${ctot ? ' --meth' : ''}), or leave ${setting} out to have hich find or build one (see docs/config.md, Reference)."

    // Beside the FASTA.
    def fragments_suffix = fragmentsSuffix(enzymes)
    def fai_beside = besideFasta(fasta, '.fai')
    def aref_beside = besideFasta(fasta, '.aref')
    def fragments_beside = enzymes ? besideFasta(fasta, fragments_suffix) : null
    def index_beside = aligning && !missing
    def complete = fai_beside && aref_beside && (!enzymes || fragments_beside) && (!aligning || index_beside)

    // Else in the cache.
    def cache_dir = cache != 'none' && !complete ? ReferenceCache.folder(cache ?: ReferenceCache.defaultRoot(), fasta) : ''
    def fai = fai_beside ?: inCache(cache_dir, fasta, '.fai')
    def aref = aref_beside ?: inCache(cache_dir, fasta, '.aref')
    def fragments = !enzymes ? null : fragments_beside ?: inCache(cache_dir, fasta, fragments_suffix)
    def index_prefix: String? = null
    if (aligning && index_beside)
        index_prefix = prefix
    else if (aligning && cache_dir && indexFiles("${cache_dir}/${fasta.name}", ctot, aligner).every { f -> f.exists() })
        index_prefix = "${cache_dir}/${fasta.name}"

    // What each came from, for the startup summary and qc/run_settings.json.
    def from_cache: List<String> = []
    def building: List<String> = []
    def sources: Map<String,String> = [fasta: "${fasta}", fai: fai ? "${fai}" : 'built', aref: aref ? "${aref}" : 'built']
    if (!fai) building = building + ['the FASTA index']
    else if (!fai_beside) from_cache = from_cache + ['the FASTA index']
    if (!aref) building = building + ['the alnbase index']
    else if (!aref_beside) from_cache = from_cache + ['the alnbase index']
    if (aligning) {
        def label = ctot ? "${aligner}'s methylation index" : "the ${aligner} index"
        sources = sources + [(aligner == 'minibwa' ? 'minibwa_index' : 'bwamem3_index'): index_prefix ?: 'built']
        if (!index_prefix) building = building + [label]
        else if (!index_beside) from_cache = from_cache + [label]
    }
    if (enzymes) {
        def label = "the restriction fragments (${enzymes.join(', ')})"
        sources = sources + [fragments: fragments ? "${fragments}" : 'built']
        if (!fragments) building = building + [label]
        else if (!fragments_beside) from_cache = from_cache + [label]
    }
    return record(cache_dir: cache_dir, fai: fai, aref: aref, index_prefix: index_prefix,
                  fragments: fragments, sources: sources, from_cache: from_cache,
                  building: building) as ReferencePlan
}

/** The binned restriction fragments' suffix: the enzymes, sorted and joined by `_`. */
def fragmentsSuffix(enzymes: List<String>) -> String {
    return ".${enzymes.toSorted().join('_')}.digest.parquet"
}

/**
 * The files of bwa-mem3's index with this prefix: the packed genome, its contig tables and
 * the FM-index, or for CtoT (`ctot`) those of the converted genome beside the packed original
 * (`bwa-mem3 index --meth`; `--meth-only` leaves out the original's FM-index, which a CtoT
 * run never reads). For minibwa: the 2-bit genome and the FM-index, or for CtoT the
 * three-letter genome's FM-index (`minibwa index --meth`).
 */
def indexFiles(prefix: String, ctot: Boolean, aligner: String) -> List<Path> {
    if (aligner == 'minibwa')
        return [file("${prefix}.l2b"), file("${prefix}${ctot ? '.meth.mbw' : '.mbw'}")]
    def plain = ['.amb', '.ann', '.pac']
    def suffixes = ctot ? plain + ['.meth.amb', '.meth.ann', '.meth.pac', '.meth.bwt.2bit.64'] : plain + ['.bwt.2bit.64']
    return suffixes.collect { s -> file("${prefix}${s}") }.toList()
}

/** `<fasta><suffix>`, a reference file kept beside the FASTA, if it exists. */
def besideFasta(fasta: Path, suffix: String) -> Path? {
    def f = file("${fasta}${suffix}")
    return f.exists() ? f : null
}

/**
 * `<folder>/<fasta name><suffix>`, a reference file in the reference cache, if it exists.
 * `folder` is '' when the cache is not used.
 */
def inCache(folder: String, fasta: Path, suffix: String) -> Path? {
    if (!folder)
        return null
    def f = file("${folder}/${fasta.name}${suffix}")
    return f.exists() ? f : null
}
