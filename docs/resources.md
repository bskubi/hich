# Set CPUs and memory

Set hich's CPUs and memory before a full-size run on a server or cluster. You can skip this
page for the quick start, test data, or a small run on a laptop: pass `-profile small`
instead, which caps every task at 2 CPUs and 4 GB.

**hich will not tune itself to your machine.** Its defaults are sized to run almost anywhere,
not to use a big machine well. Left as they are on a 64-core server, a run uses a fraction of
it and takes many times longer than it needs to.

The steps:

1. **Write a config for your machine** and pass it with `-c my.config`. Start from the
   example for [one machine](#on-one-machine-without-a-scheduler) or for
   [a SLURM cluster](#on-a-slurm-cluster).
2. **Size alignment to your inputs.** Alignment runs once per input file. One large FASTQ
   pair gets one task, so give that task most of the machine. Lane-split files share it.
3. **Check on a small run first.** Run a few million read pairs with
   `-with-report report.html`, and confirm the long tasks use the CPUs they were given. See
   [Check that a run used its resources](#check-that-a-run-used-its-resources).

CPUs and memory are not params-file settings. They are set per process, as in any Nextflow
pipeline, in a config file of your own.

## On one machine, without a scheduler

```groovy
// my.config: hich run -params-file run.yaml -c my.config -resume
executor { cpus = 56; memory = 220.GB }              // what hich may use on this machine
process {
    resourceLimits = [cpus: 56, memory: 220.GB]      // no task asks for more than this
    // One large FASTQ pair: one PREP_FILE task, so give it most of the machine.
    // With N lane files, use about 56 / N CPUs each instead.
    withName: PREP_FILE     { cpus = 48; memory = { 48.GB * task.attempt } }
    withName: MARKDUP       { cpus = 8;  memory = { 8.GB * task.attempt } }
    withName: ALNBASE_QUERY { cpus = 16 }            // 32 partitions for the steps after it
}
```

This example is for a 64-core, 256 GB server. Nextflow's local executor runs as many tasks at
once as fit in the machine's CPUs and memory, by default all of them. To share the machine
with others, set what hich may use, as the `executor` line does.

`PREP_FILE`'s memory covers bwa-mem3's index and 3 GB for its read batches and the pipe.
samtools sort gets what is left, 256 MB to 2 GB per sort thread. Here, on hg38, each of the 24
sort threads gets about 1.4 GB: (48 − 11 − 3) / 24. For CtoT, add about 11 GB for the
methylation index to keep the same.

## On a SLURM cluster

```
hich run -params-file run.yaml -c slurm.config -resume              # on a login node, in tmux
sbatch slurm-launch.sh run.yaml                                      # or as a job
```

The executor, queue and time limits go in a config of your own.
[`examples/configs/slurm.config`](https://github.com/bskubi/hich/blob/main/examples/configs/slurm.config)
is one for SLURM to copy and fill in. It sets:

- the partition and account;
- wall times that grow on retry;
- the largest node a request may grow to (`resourceLimits`);
- a gentle submission rate;
- commented lines for a scratch work directory and a shared reference cache.

Launch Nextflow from inside hich's environment, because tasks inherit its `PATH`.
`examples/configs/slurm-launch.sh` runs the Nextflow head job as a SLURM job of its own, so a
run outlives the login session.

Size each task to the nodes of the partition. `sinfo -N -o "%N %P %c %m"` lists each node's
CPUs and memory. Set `resourceLimits` to the largest node, so a retried task never asks for
more than any node has.

## Put the work directory on fast storage

```
hich run -params-file run.yaml -c my.config -w /mnt/scratch/$USER/hich-work -resume
```

The work directory holds every task's files: the aligned BAMs, the partitions, and the
small files Nextflow writes for each task. Put it on a fast drive with room to spare. By
default it is `work/` in the folder you launch from. You can set it in two ways:

- **On the command line**, with `-w <path>`, as above.
- **In your config**, with a line such as `workDir = '/mnt/scratch/me/hich-work'`.

A cluster's scratch filesystem is usually the right place. A network home or group
directory, often NFS, is usually slow for this. `findmnt -T <path> -o TARGET,SOURCE,FSTYPE`
tells you which filesystem a path is on.

You can move the work directory between runs. `-resume` still reuses the tasks that finished
in the old one, and puts new tasks in the new one. Keep the old work directory until you no
longer resume from it. A task that was interrupted in the old one and finished in the new one
runs again if the old one is deleted.

## What hich checks when a run starts

hich runs a small task, `NODE_CHECK`, at the start of every run, alongside the first steps.
It prints one line such as:

```
hich: the work directory (/mnt/scratch/me/hich-work, zfs) writes 790 MB/s, makes a small file in 0.06 ms and has 7.0 TB free; the slurm node NODE_CHECK ran on has 64 CPUs and 256 GB. Each alignment (PREP_FILE) asks for 8 CPUs and 32 GB.
```

It warns, and lets the run go on, when something looks too small or too slow:

| Warning | When | What to do |
|---|---|---|
| The work directory is slow | It writes under 100 MB/s, or takes over 0.5 ms per small file | [Move the work directory](#put-the-work-directory-on-fast-storage) to a faster drive |
| Too little free space | The drive has less free than 8 times the inputs' size | Free space, or move the work directory |
| Alignment uses little of the node | The alignment tasks together ask for under half the node's CPUs, and the inputs are over 1 GB | Give `PREP_FILE` more CPUs and memory in [your config](#on-one-machine-without-a-scheduler) |
| Alignment has too little memory | `PREP_FILE`'s memory is under its estimated need | Give `PREP_FILE` more memory |
| A task cannot start | On one machine, `PREP_FILE` asks for more CPUs or memory than the machine has | Lower it in your config |

These are rough guides. A warning you have checked can be ignored.

## How a run's work is divided

Use this table to decide which processes to give more CPUs and memory.

| Process | Default | Runs | What it does, and how it uses more resources |
|---|---|---|---|
| `PREP_FILE` | 8 CPUs; 16 GB, or 32 GB for CtoT (with `aligner: minibwa`, 12 and 20 GB) | once per input file, in parallel | Alignment, then read editing and sorting. The largest share of a bulk run. Memory: bwa-mem3's index (about 11 GB for a human genome, 22 GB for the methylation index, estimated from a mouse index's files) and 3 GB for its read batches and the pipe. samtools sort gets the rest, split between its threads (half the CPUs), 256 MB to 2 GB each, and spills to disk past that. |
| `MARKDUP` | 4 CPUs, 4 GB | once per run | samtools merge and markdup. |
| `ALNBASE_QUERY` | 4 CPUs, 4 GB | once per run | Writes CPUs × `alnbase_shards_per_worker` partitions (8 by default). Every later step runs once per partition, so more CPUs here give later steps more to run in parallel. |
| `CONTACTS`, `FILTERED`, `QC`, `SCOOL` | 4 CPUs, 8 GB | once per partition, in parallel | DuckDB jobs: 1.6× faster on 4 threads than on 2, 2.8× on 4 than on 1. They spill to disk past their memory, which slows them. |
| `METH_BULK`, `METH_SC`, `PAIRS_FILE` | 8 CPUs, 12 GB | once per run | One DuckDB job over every partition. |
| `HICTK` | 4 CPUs, 4 GB | once per run (bulk) | `.mcool` and `.hic`. `convert` is fastest at 4 threads and slower at 8. `balance` uses one thread. |
| `BWAMEM3_INDEX` | 8 CPUs; 26 bytes per base of the FASTA, or 52 for the methylation index, and 8 GB at least (about 80 and 160 GB for a human genome) | only when the index is built | bwa-mem3 builds its index in memory and has no smaller-memory way. Its own estimate for a mouse methylation index was 122 GiB, built in 5 minutes on 32 CPUs. Given less than it needs, it stops at once and says how much that is. On a machine without that much, build the index elsewhere and set `reference_bwamem3_index`, or set `aligner: minibwa`. |
| `MINIBWA_INDEX` | 2 CPUs; 8 GB, doubled on each retry up to 64 GB | only when the index is built, with `aligner: minibwa` | minibwa uses its fast algorithm when the memory holds about 20 bytes per base (40 for the methylation index: 64 and 128 GB for a human genome), else its low-memory one (8.4 GB and 46 min for hg38). |
| `AREF` | 2 CPUs, 8 GB | only when the index is built | The alnbase index. |
| everything else | 2 CPUs, 4 GB | | Small jobs. |

Two things follow:

- **Alignment runs once per input file.** A library given as one large FASTQ pair is aligned
  by a single `PREP_FILE` task, so give that task most of the machine. A library split by
  lane into several files is aligned in parallel, so split the CPUs between them.
- **Everything after `ALNBASE_QUERY` runs once per partition.** On a large machine, raise
  `ALNBASE_QUERY`'s CPUs (or `alnbase_shards_per_worker`), so there are at least as many
  partitions as the machine can run at once.

## Check that a run used its resources

```
hich run -params-file run.yaml -c my.config -resume -with-report report.html -with-trace
```

The report's resource plots and the trace's `%cpu` and `peak_rss` columns show, per task, what
was used against what was asked for. The usual signs that the config needs changing:

- under-used CPUs on a long `PREP_FILE`;
- several cores idle while few partitions run.

Tune the config on a run of a few million read pairs before the full one.

## Measure how each step scales on your machine

```
python tests/scaling.py run.yaml scaling --cpus 1,2,4,8,16 -c my.config
```

`tests/scaling.py` runs hich from scratch at several CPU levels. Every process gets the same
number of CPUs, and one task runs at a time. It reports per step how its time and memory
change with CPUs.

`scaling/summary.tsv` gives, for each step:

- its speedup;
- its serial fraction (Amdahl's law);
- the knee: the most CPUs at which it still uses at least 70% of them;
- its peak memory.

A step's knee is the most CPUs worth giving it. A step that runs once per partition is better
given its knee and run several at once.

Run it on a few million read pairs, on a machine like the one the real runs use. The machine
should not be shared with other work, so on a cluster run it inside a whole-node allocation.

## Details

- **Retries.** A task killed for running out of memory runs again with its memory multiplied
  by its attempt number, twice at most. On a cluster, running out of time counts too: exit
  statuses 130-145 and 104. So does a DuckDB step that stops at its memory limit with `Out of
  Memory Error`, because DuckDB's limit is the task's memory. The index builds double their memory, up to three times (8, 16,
  32, 64 GB). Any other failure stops the run.
- **Why deleting an old work directory can rerun a task.** Nextflow names a task's folder by
  its hash. When `-resume` finds an unfinished attempt of a task, it moves on to a second
  hash, and the task runs again under that. Later, `-resume` looks up the first hash. If its
  folder is gone, Nextflow runs the task again under it, without checking the second hash.
  Tested with Nextflow 26.10.7.
- **How `NODE_CHECK` measures.** It runs in the work directory, as the other tasks do, so on
  a cluster it measures a compute node. It writes 256 MB of random data and forces it to
  disk, then makes 500 small files. It counts all of the node's CPUs and memory, not only
  what its own task was given. It runs on every run, `-resume` or not, and takes a few
  seconds.
- **What `NODE_CHECK` cannot see.** A disk quota is not free space it can measure. On a
  cluster, other nodes can differ from the one it ran on.
- **How the limits were set.** A co-assay run's work directory came to 8 times its gzipped
  FASTQ: alnbase's hits 3 times, the prepared and the deduplicated BAMs 1.7 times each.
  `PREP_FILE`'s memory need is bwa-mem3's index (3.5 bytes per base, or 7 for the
  methylation index; minibwa's is 2.3 and 4.3), 3 GB for read batches, and 256 MB per sort thread. hich reads
  `PREP_FILE`'s request from `withName` selectors and generic `process` settings in your
  config, as on a first attempt, and does not read `withLabel`.
- **Scratch the DuckDB steps use while they run.** A step that counts or sorts more than
  fits in its memory writes the rest to a `duckdb_tmp` folder in its task folder and removes
  it when it ends. On 200 million single-cell CH calls (2.2 GB of hits) the Amethyst file
  peaked at 1.8 GB, the cellInfo at 1.9 GB and the bedGraph at 1.1 GB, so allow about the
  size of the hits for each methylation step that runs at once. The free-space check above
  does not count this.
- **What a resource change reruns under `-resume`.** Changing `PREP_FILE`'s CPUs reruns it,
  because its sort thread count is in its command. Changing `ALNBASE_QUERY`'s CPUs reruns
  everything after it, because the partitions change.
