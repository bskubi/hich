// Reference files a run needs but did not find (workflows/reference.nf): the FASTA index,
// minibwa's index and the alnbase index (the restriction fragments are modules/local/digest).
// What they build is copied into the reference cache (CACHE_REFERENCE), or, with
// reference_cache: none, published under reference/ in the output directory, named so that
// a later run finds them when they sit beside the FASTA.

nextflow.enable.types = true

/** The FASTA index: `<fasta>.fai`. */
process FAIDX {
    tag "${fasta.name}"

    input:
    fasta: Path

    output:
    file("${fasta.name}.fai")

    script:
    """
    samtools faidx ${fasta}
    """
}

/**
 * minibwa's index, with the FASTA's name as its prefix: `<fasta>.l2b` (the 2-bit genome) and
 * `<fasta>.mbw` (its FM-index), plus `<fasta>.meth.mbw` (the three-letter genome's) with
 * `meth`, for CtoT runs. libsais builds the BWT fast but needs about 20 bytes per base (40
 * with --meth); when the task's memory is short of that, the low-memory algorithm (-l)
 * is used instead: about 46 min and 8.4 GB for hg38 without --meth.
 */
process MINIBWA_INDEX {
    tag "${meth ? 'meth ' : ''}${fasta.name}"

    input:
    fasta: Path
    fai: Path
    meth: Boolean

    output:
    files("${fasta.name}.*")

    script:
    def bytes = task.memory ? task.memory.toBytes() : 0
    def per_base = meth ? 40 : 20
    """
    bases=\$(awk '{ n += \$2 } END { print n }' ${fai})
    if [ \$(( bases * ${per_base} )) -le ${bytes} ]; then algorithm="-t ${task.cpus}"; else algorithm="-l"; fi
    minibwa index ${meth ? '--meth' : ''} \$algorithm ${fasta} ${fasta.name}
    """
}

/** The alnbase index: `<fasta>.aref`. */
process AREF {
    tag "${fasta.name}"

    input:
    fasta: Path

    output:
    file("${fasta.name}.aref")

    script:
    """
    alnbase index ${fasta} ${fasta.name}.aref
    """
}

/**
 * Copies the reference files a run built into the reference cache (see lib/ReferenceCache.groovy),
 * where later runs on the same FASTA find them. Each file is copied under a temporary name
 * and renamed, so a run reading the cache never sees half a file. A file already in the cache
 * is left as it is: when two runs build the same reference at once, the first to finish fills
 * the cache, and the other does not change the files (or their modification times, which
 * -resume of the first run depends on). The temporary name is the task's own, so two such
 * copies never write to one file. Runs on the machine that
 * launched the run, which sees the cache, and never from Nextflow's task cache, so a deleted
 * cache folder is filled again. When it is done, the run's later tasks read the cached copies
 * (main.nf), as the next run will, so -resume reuses those tasks.
 */
process CACHE_REFERENCE {
    tag "${folder}"
    executor 'local'
    cache false

    input:
    built: List<Path>
    folder: String

    output:
    stdout()

    script:
    def names = built.collect { f -> f.name }.toSorted()
    """
    set -euo pipefail
    mkdir -p '${folder}'
    for f in ${names.join(' ')}; do
        [ -e '${folder}'/"\$f" ] && continue
        partial='${folder}'/".\$f.\$(hostname).\$\$.partial"
        cp -L "\$f" "\$partial"
        # No overwrite: another run may have put the file there while this one was copying.
        mv --no-clobber "\$partial" '${folder}'/"\$f"
        rm -f "\$partial"
    done
    echo "${names.size()} files"
    """
}
