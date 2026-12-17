import nextflow.Global
import nextflow.util.MemoryUnit

/**
 * What NODE_CHECK measured, compared with what the run asks for: one line for the log, and a
 * warning for each thing that looks too small or too slow. A class in lib/ because typed
 * Nextflow code cannot read the config. Every limit is a rough guide (docs/resources.md).
 */
class NodeCheck {
    /** Under this, the work directory is slow: MB/s writing, and ms to make a small file. */
    static final int SLOW_MB_S = 100
    static final double SLOW_MS_PER_FILE = 0.5
    /**
     * The work directory ends up about this many times the inputs' size: a co-assay run on
     * gzipped FASTQ came to 8x (alnbase's hits 3x, the prepared and the deduplicated BAMs
     * 1.7x each).
     */
    static final int DISK_PER_INPUT = 8
    /** Inputs under this run quickly on any CPUs, so their CPUs are not checked. */
    static final long SMALL_INPUT_BYTES = 1_000_000_000L
    /**
     * bwa-mem3's index in memory, bytes per base, taken from its index files' sizes: 19.1 GB
     * for a mouse genome's methylation index (2.73 Gb); the plain one is taken as half.
     */
    static final double INDEX_BYTES_PER_BASE = 3.5
    static final double METH_INDEX_BYTES_PER_BASE = 7.0
    /** minibwa's: about 7 GB for hg38, 13.3 GB with --meth. */
    static final double MINIBWA_INDEX_BYTES_PER_BASE = 2.3
    static final double MINIBWA_METH_INDEX_BYTES_PER_BASE = 4.3

    /**
     * `measured`: NODE_CHECK's line, "<filesystem> <MB/s> <ms per file> <free GB> <CPUs> <memory GB>".
     * `files`: the number of input files, each aligned by its own PREP_FILE task.
     * `inputBytes`: their total size. `genomeBytes`: the FASTA's size, about its bases.
     * Returns [info line, warnings...].
     */
    static List<String> report(String measured, String workDir, int files, long inputBytes,
                               long genomeBytes, boolean aligning, String chemistry, String aligner) {
        def f = measured.trim().tokenize('\t')
        def fs = f[0]
        def mbS = f[1] as int
        def ms = f[2] as double
        def freeGb = f[3] as double
        def nodeCpus = f[4] as int
        def nodeGb = f[5] as double
        def request = request('PREP_FILE', chemistry, aligner)
        def executor = "${Global.session?.config?.process?.executor ?: 'local'}"
        def node = executor == 'local' ? 'this machine' : "the ${executor} node NODE_CHECK ran on"

        def lines = ["hich: the work directory (${workDir}, ${fs}) writes ${mbS} MB/s, makes a small file in " +
            "${String.format('%.2f', ms)} ms and has ${gb(freeGb)} free; ${node} has ${nodeCpus} CPUs and ${gb(nodeGb)}. " +
            "Each alignment (PREP_FILE) asks for ${request.cpus} CPUs and ${request.memory_gb == null ? 'no set memory' : gb(request.memory_gb as double)}."]

        if (mbS < SLOW_MB_S || ms > SLOW_MS_PER_FILE)
            lines << "hich: the work directory is slow (under ${SLOW_MB_S} MB/s, or over ${SLOW_MS_PER_FILE} ms per small file), " +
                "and every task reads and writes its files there. Is there a faster scratch drive? " +
                "Point the work directory there with -w <path>, or workDir in your config. See docs/resources.md."

        def needGb = DISK_PER_INPUT * inputBytes / 1e9
        if (freeGb < needGb)
            lines << "hich: the work directory's drive has ${gb(freeGb)} free, and this run may need about ${gb(needGb)} " +
                "(${DISK_PER_INPUT}x the inputs' ${gb(inputBytes / 1e9)}). Free space there, or point the work directory " +
                "at a larger drive with -w <path>. See docs/resources.md."

        def cpus = request.cpus as int
        if (inputBytes >= SMALL_INPUT_BYTES && files * cpus < nodeCpus / 2)
            lines << (files == 1 ? "hich: the one alignment task (PREP_FILE) asks for ${cpus} of the node's ${nodeCpus} CPUs. "
                : "hich: the ${files} alignment tasks (PREP_FILE) ask for ${cpus} CPUs each, at most ${files * cpus} of the node's ${nodeCpus}. ") +
                "Alignment takes most of a run: give PREP_FILE more CPUs and memory in your config. See docs/resources.md."
        if (executor == 'local' && cpus > nodeCpus)
            lines << "hich: PREP_FILE asks for ${cpus} CPUs, more than this machine's ${nodeCpus}; it cannot start. Lower it in your config."

        if (request.memory_gb != null) {
            def memory = request.memory_gb as double
            def perBase = aligner == 'minibwa'
                ? (chemistry == 'CtoT' ? MINIBWA_METH_INDEX_BYTES_PER_BASE : MINIBWA_INDEX_BYTES_PER_BASE)
                : (chemistry == 'CtoT' ? METH_INDEX_BYTES_PER_BASE : INDEX_BYTES_PER_BASE)
            def need = (aligning ? genomeBytes * perBase / 1e9 : 0) + 3 + 0.25 * Math.max(1, cpus.intdiv(2))
            if (memory < need)
                lines << "hich: PREP_FILE asks for ${gb(memory)}, and ${aligning ? 'aligning to this genome with ' : ''}" +
                    "${cpus} CPUs needs about ${gb(need)}: it may run out and be retried with more, or sort slowly. " +
                    "Give it more memory in your config. See docs/resources.md."
            if (executor == 'local' && memory > nodeGb)
                lines << "hich: PREP_FILE asks for ${gb(memory)}, more than this machine's ${gb(nodeGb)}; it cannot start. Lower it in your config."
        }
        return lines
    }

    private static String gb(double value) {
        return value >= 1000 ? String.format('%.1f TB', value / 1000) : String.format('%.0f GB', value)
    }

    /**
     * The CPUs and memory (GB) a process asks for on its first attempt, as the run's config
     * sets them. Approximate: the generic `process` settings and `withName` selectors (later
     * ones win), a closure evaluated with task.attempt = 1 and the run's chemistry and aligner, capped at
     * resourceLimits. withLabel and the process's own directives are not read.
     */
    static Map request(String process, String chemistry, String aligner) {
        def config = (Global.session?.config?.process ?: [:]) as Map
        def cpus = config.cpus
        def memory = config.memory
        config.each { key, value ->
            def selector = "${key}"
            if (selector.startsWith('withName:') && value instanceof Map
                    && process ==~ selector.substring('withName:'.length())) {
                if (value.cpus != null) cpus = value.cpus
                if (value.memory != null) memory = value.memory
            }
        }
        def context = [task: [attempt: 1], settings: [chemistry: chemistry, aligner: aligner]]
        def n = (evaluate(cpus, context) ?: 1) as int
        def memoryValue = evaluate(memory, context)
        def gb = memoryValue == null ? null : new MemoryUnit("${memoryValue}").toMega() / 1024.0
        def limits = (config.resourceLimits ?: [:]) as Map
        if (limits.cpus != null)
            n = Math.min(n, limits.cpus as int)
        if (gb != null && limits.memory != null)
            gb = Math.min(gb, new MemoryUnit("${limits.memory}").toMega() / 1024.0)
        return [cpus: n, memory_gb: gb]
    }

    private static Object evaluate(Object value, Map context) {
        if (!(value instanceof Closure))
            return value
        try {
            def closure = (Closure) ((Closure) value).clone()
            closure.resolveStrategy = Closure.DELEGATE_FIRST
            closure.delegate = context
            return closure.call()
        } catch (Exception ignored) {
            return null
        }
    }
}
