// Measures the node and the work directory, as a task of its own that runs first, alongside
// the others, so it sees what the tasks see (on a cluster, a compute node). lib/NodeCheck.groovy
// compares what it finds with what the run asks for, and warns about what looks too small or
// too slow.
//
// - The work directory's speed: it writes 256 MB of random data and forces it to disk (random,
//   so a compressing filesystem such as ZFS cannot shrink it), then makes 500 small files, as
//   Nextflow does for every task.
// - The free space on the work directory's drive. A quota is not seen.
// - The node's CPUs and memory: all of the node's, not only what this task was given.
//
// It runs again on every run, -resume or not, and takes a few seconds.

nextflow.enable.types = true

process NODE_CHECK {
    cache false
    scratch false       // in the work directory itself, whatever the config says
    cpus 1
    memory 512.MB

    output:
    // <filesystem> <MB/s writing> <ms per small file> <free GB> <node CPUs> <node memory GB>
    eval('cat node_check.tsv')

    script:
    """
    set -euo pipefail
    fs=\$(stat -f -c %T . 2>/dev/null || echo unknown)
    free_kb=\$(df -Pk . | awk 'NR == 2 { print \$4 }')
    node_cpus=\$(getconf _NPROCESSORS_ONLN)
    node_kb=\$(awk '/^MemTotal:/ { print \$2 }' /proc/meminfo)
    head -c 32M /dev/urandom > chunk
    now() { date +%s%N; }

    start=\$(now)
    for i in 1 2 3 4 5 6 7 8; do cat chunk; done | dd of=big bs=1M iflag=fullblock conv=fdatasync 2>/dev/null
    write_ns=\$(( \$(now) - start ))

    mkdir small
    start=\$(now)
    for i in \$(seq 500); do echo x > small/\$i; done
    rm -r small
    small_ns=\$(( \$(now) - start ))

    rm -f chunk big
    awk -v fs="\$fs" -v w=\$write_ns -v s=\$small_ns -v free=\$free_kb -v cpus=\$node_cpus -v mem=\$node_kb \\
        'BEGIN { printf "%s\\t%.0f\\t%.3f\\t%.1f\\t%d\\t%.1f\\n", fs, 256 / (w / 1e9), s / 1e6 / 500, free * 1024 / 1e9, cpus, mem * 1024 / 1e9 }' > node_check.tsv
    """
}
