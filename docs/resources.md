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
// my.config: nextflow run hich -params-file run.yaml -c my.config -resume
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

`PREP_FILE`'s memory covers minibwa's index and 3 GB for its read batches and the pipe.
samtools sort gets what is left, 256 MB to 2 GB per sort thread. Here, on hg38, each of the 24
sort threads gets about 1.6 GB: (48 − 7 − 3) / 24. For CtoT, add about 6 GB for the
methylation index to keep the same.

## On a SLURM cluster

```
nextflow run hich -params-file run.yaml -c slurm.config -resume     # on a login node, in tmux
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

## How a run's work is divided

Use this table to decide which processes to give more CPUs and memory.

| Process | Default | Runs | What it does, and how it uses more resources |
|---|---|---|---|
| `PREP_FILE` | 8 CPUs; 12 GB, or 20 GB for CtoT | once per input file, in parallel | Alignment, then read editing and sorting. The largest share of a bulk run. minibwa scales well with threads. Memory: minibwa's index (about 7 GB for a human genome, 13.3 GB for the methylation index) and 3 GB for its read batches and the pipe. samtools sort gets the rest, split between its threads (half the CPUs), 256 MB to 2 GB each, and spills to disk past that. |
| `MARKDUP` | 4 CPUs, 4 GB | once per run | samtools merge and markdup. |
| `ALNBASE_QUERY` | 4 CPUs, 4 GB | once per run | Writes CPUs × `alnbase_shards_per_worker` partitions (8 by default). Every later step runs once per partition, so more CPUs here give later steps more to run in parallel. |
| `CONTACTS`, `FILTERED`, `QC`, `SCOOL` | 4 CPUs, 8 GB | once per partition, in parallel | DuckDB jobs: 1.6× faster on 4 threads than on 2, 2.8× on 4 than on 1. They spill to disk past their memory, which slows them. |
| `METH_BULK`, `METH_SC`, `PAIRS_FILE` | 8 CPUs, 12 GB | once per run | One DuckDB job over every partition. |
| `HICTK` | 4 CPUs, 4 GB | once per run (bulk) | `.mcool` and `.hic`. `convert` is fastest at 4 threads and slower at 8. `balance` uses one thread. |
| `MINIBWA_INDEX`, `AREF` | 8 GB | only when an index is built | minibwa: its fast algorithm with about 20 bytes per base (64 GB for a human genome, 128 GB for the methylation index), else its low-memory one (8.4 GB and 46 min for hg38, about twice for the methylation index). |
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
nextflow run hich -params-file run.yaml -c my.config -resume -with-report report.html -with-trace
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
  statuses 130-145 and 104. The index builds double their memory, up to three times (8, 16,
  32, 64 GB). Any other failure stops the run.
- **What a resource change reruns under `-resume`.** Changing `PREP_FILE`'s CPUs reruns it,
  because its sort thread count is in its command. Changing `ALNBASE_QUERY`'s CPUs reruns
  everything after it, because the partitions change.
