// Helpers shared by the modules and the entry workflow.

nextflow.enable.types = true

/**
 * `alnbase-agg run` given this task's CPUs and memory: DuckDB uses that many threads, keeps
 * under that memory, and spills past it into the task directory.
 */
def aggRun(cpus: Integer, memory: MemoryUnit) -> String {
    return "alnbase-agg run -q --threads ${cpus} --memory-limit ${memory.toMega()}MB --temp-dir duckdb_tmp"
}

/**
 * Files sorted by name: a task's inputs (and so its cache key) then do not depend on which
 * upstream task finished first.
 */
def byName(fs: Iterable<Path>) -> List<Path> {
    return fs.toSorted { f -> f.name }
}
