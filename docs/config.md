# hich configuration

This is a draft of everything a user supplies to a hich run: one params file,
one sample sheet, and a few command-line options. It goes with
[`architecture.md`](architecture.md), which explains what each step does.
Values marked *proposed* are defaults still to be confirmed.

Every setting is declared, with its type, default and a one-line description, in the
`params` block of `main.nf`. That block is the reference; this document explains the
settings. Nextflow checks the params file against the block before any work starts: an
unknown setting, a value of the wrong type, a missing required setting or an input file
that does not exist stops the run with a message naming it. `main.nf` then checks what
the block cannot express (allowed values, settings required only for some assays) and
`workflows/inputs.nf` the sample sheet.

In the editor, the Nextflow VS Code extension shows each setting's type, default and
description on hover, completes `params.` names, and marks a misspelled or mistyped
setting before a run.

## Command line

```
nextflow run hich -params-file run.yaml [-profile small] [--force] [--stop_after_qc] [-output-dir DIR] [-resume]
```

| Option | Meaning |
|---|---|
| `-params-file` | the run's settings, below. `examples/params/` has a starting file for common library types |
| `-profile small` | cap every task at 2 CPUs and 4 GB, for a laptop and small data (see [Resources](#resources)) |
| `--stop_after_qc` | write every QC table, then stop before any final file (see [Stopping and resuming](#stopping-and-resuming)) |
| `-output-dir` | Nextflow's own option: where the outputs are published; `results` in the launch directory by default |
| `-resume` | Nextflow's own option: reuse every finished task whose inputs did not change |
| `--force` | run even though the input reads do not match the declared conversion (see [Conversion check](#conversion-check)). The mismatch is still reported in the QC tables. |

When it starts, a run prints what it will do: the assay, mode and layout, how many files
and libraries, the conversion (declared, or to be detected), the reference files it builds,
where barcodes come from and the cell threshold. Everything it ran with is written to
`qc/run_settings.json`: every setting, defaults included, and what hich found for itself
(the layout, the detected conversion, where each reference file came from).

## Sample sheet

One row per input file. Every row belongs to the run's one condition. `hich samplesheet`
writes one from folders of reads (see [Writing the sheet](#writing-the-sheet)).

| Column | Required | Meaning |
|---|---|---|
| `library` | yes | the library the file came from. Duplicates are marked only within a library, so files of one library (lanes, re-sequencing) share its name. |
| `fastq1` | one input per row | reads (single-end), or read 1 |
| `fastq2` | | read 2 (paired-end) |
| `interleaved` | | `true` if `fastq1` holds both mates |
| `bam` / `cram` | one input per row | aligned reads, used as they are (not realigned) |
| any other column | | available to the hook as `ctx.row` |

A row gives FASTQ or an aligned file, never both. An aligned file's contigs must be the
reference FASTA's, since hich uses its alignments as they are. A CRAM that stores its reads
as differences from a reference (the usual kind) is decoded with the run's FASTA, so it must
have been written with that FASTA (htslib checks each slice's checksum, so a different
FASTA stops the run rather than giving wrong bases); one that stores its sequences
(`no_ref`) or embeds its reference (`embed_ref`) decodes from the file, whatever FASTA is
given. Without the FASTA, [`hich cram-reference`](#cram-input-without-its-fasta) rebuilds it
from the CRAMs' headers. A misspelled column that hich recognises (`fastq_1`, `sample`, `R1`, …)
stops the run with the name it expects.

The layout (`paired` or `single`) is what the FASTQ rows show: paired if every one has a
`fastq2` or is interleaved, single if none does. A sheet that mixes them stops the run. A
sheet of BAM or CRAM rows only needs `layout` in the params file.

hich appends `:f<row>` to every read name, after the hook has seen it, so that names are
unique across the run's files: hich groups records by read name when it partitions and
builds contacts. The names in `run.bam`, the hit tables and the pairs carry it.

### Writing the sheet

```
hich samplesheet fastq/ [more files or folders] --pattern PATTERN [--library TEMPLATE]
                 [-o samples.tsv] [--reference ref.fa] [--skip-unmatched] [--force]
```

It finds every FASTQ (`.fastq`, `.fq`, optionally `.gz`), BAM and CRAM under the paths,
and writes one row per input, with paths relative to the sheet when they are under its
folder. It then prints the rows per library and anything to check.

**Libraries are yours to give.** Duplicates are marked within a library, so a wrong library
column marks real reads as duplicates (two libraries under one name) or leaves duplicates
unmarked (one library under two names); hich does not guess it. Without a library for every
row it stops, says why, and suggests a pattern from the first file's name.

`--pattern` says how the file names give the library, in the syntax of Python's
[`parse`](https://pypi.org/project/parse/) library (`str.format` in reverse):

```
--pattern '{library}_S{}_L{lane}_R{read}_001.fastq.gz'                  # Illumina (bcl2fastq, BCL Convert)
--pattern '{library}_{read}.fq.gz'                                      # SRR123_1.fq.gz
--pattern '{plate}/{well}_R{read}.fq.gz' --library '{plate}_{well}'     # one library per well
--library lib1                                                          # one library for every file
```

- `{library}` is the library. `--library` instead builds it from other fields
  (`'{plate}_{well}'`), or names one library for every file.
- `{read}` is `1` or `2` (or `R1`, `R2`): FASTQ whose other fields all agree are read 1
  and read 2 of one row, and must be in one folder unless the pattern has a `/`. Without
  `{read}`, each FASTQ is single-end, or interleaved if its first two records are mates.
  Paired and single-end FASTQ together stop it.
- `{}` matches anything and is not kept. Any other field (`{lane}`, `{well}`) becomes a
  sheet column, which the hook sees in `ctx.row`. `{lane:d}` matches digits only.
- Fields match as little as they can, up to the text that follows them, and the pattern
  must match the whole file name (`{library}` may hold `_`). With a `/`, it matches the
  path below the folder given (`'R{read}/{library}.fq.gz'` pairs mates kept in `R1/` and
  `R2/`).
- Index reads (`I1`, `I2`) are skipped. A FASTQ the pattern does not match stops it, unless
  `--skip-unmatched`.
- Without `--pattern`, `--library NAME` gives every file one library, and FASTQ whose
  names differ only in a read token (`R1`/`R2` or `1`/`2`, set off by `_`, `.` or `-`) are
  paired.

**BAM and CRAM** take their library from the pattern (`'{library}.cram'`) or `--library`,
or else from the header's read groups when they name one library (`LB`). They must be
aligned; an unaligned one stops it, with the `samtools fastq` command that turns it into
FASTQ. It reports each file's layout (a sheet of aligned files only needs `layout` in the
params file) and whether the records carry `CB` tags (`hook: tag`). With `--reference`,
every file's contigs are checked against the FASTA's, by name, length and checksum
(`@SQ M5`), and CRAMs are decoded with it.

### Barcodes

Single-cell runs need a `hook` that puts each read's cell barcode in the `CB` tag. A
built-in one by name, or a Python file:

| `hook` | The barcode |
|---|---|
| `read_name` | the read name's prefix before the first `:` (`cell0:...`), as `<library>:<prefix>` |
| `tag` | a `CB` tag already on every record of aligned input |
| `file` | the input file's name without extension, as `<library>:<name>`: one cell per file |
| a `.py` file | whatever its `edit(records, ctx)` sets; `hooks/` has the built-in ones to copy |

A bulk run needs no hook: each library is its one barcode.

## Params file

The params file is flat: one setting per line, named as in `main.nf`'s params block.
Settings that belong together share a prefix (`conversion_`, `methylation_`,
`contacts_`, `cells_`, …). `nextflow_schema.json` lists the same settings with
their allowed values and ranges, for launch forms such as Seqera Platform's.

### Required

```yaml
input: samples.tsv                     # the sample sheet (below)
assay: hic+methylation                 # hic | methylation | hic+methylation
mode: single_cell                      # bulk | single_cell
hook: read_name                        # single_cell only: where barcodes come from (see Barcodes)

# Reference: the FASTA; hich finds or builds the rest (see Reference, below).
reference_fasta: ref/mm10.fa

# Conversion: methylation assays only.
conversion_chemistry: CtoT             # CtoT | mCtoT  (see below)
```

### Reference

Only the FASTA is required. hich looks for each other file it needs beside the FASTA, named
after it, then in the reference cache; otherwise it builds it and keeps it in the reference
cache for later runs (`workflows/reference.nf`):

| File | Beside the FASTA | Needed |
|---|---|---|
| the FASTA index | `<fasta>.fai` | always |
| the alnbase index | `<fasta>.aref` | always |
| minibwa's index | `<fasta>.l2b` and `<fasta>.mbw` (CtoT: `<fasta>.meth.mbw`, from `minibwa index --meth`) | when a sample-sheet row gives FASTQ |
| the restriction fragments, binned | `<fasta>.<enzymes>.digest.parquet` (`contacts_enzymes` sorted, joined by `+`, e.g. `hg38.fa.DpnII+HinfI.digest.parquet`) | Hi-C with `contacts_enzymes` |

```yaml
reference_minibwa_index:               # another minibwa index prefix, e.g. a lab's shared one
reference_cache:                       # unset: ~/.hich/references; none: no cache
```

Each file is built only when the run needs it: contig sizes for Hi-C assays only, and
minibwa's index only when a sample-sheet row gives FASTQ. minibwa is hich's only aligner
([decision 0007](decisions/0007-minibwa.md)). A CtoT run needs its methylation index
(`minibwa index --meth`, which also writes the plain one); every other run needs the plain
one. A `reference_minibwa_index` that is set but incomplete stops the run rather than being
rebuilt.

The run says what it takes from the cache and what it builds when it starts. hich builds
minibwa's index with its fast algorithm when the task's memory holds about 20 bytes per
base (40 for the methylation index), else with its low-memory one: for a human genome about
46 minutes and 8.4 GB, roughly twice that for the methylation index (see
[Resources](#resources)). It is built once and found in the cache from then on.

#### CRAM input without its FASTA

CRAM headers usually record each contig's checksum (`@SQ M5`), the MD5 of its sequence.
When the FASTA the CRAMs were written with is not at hand, rebuild it from those checksums
before the run, and give it as `reference_fasta`:

```
hich cram-reference samples.tsv -o genome.fa [--source TEMPLATE ...] [--cache DIR]
```

It reads the headers of the sheet's CRAMs (and BAMs), and stops unless every CRAM contig has
a checksum and every contig has one length and checksum across the files: files written
against different references cannot share a run. It then fetches each contig by checksum,
by default from the EBI's CRAM reference registry (`https://www.ebi.ac.uk/ena/cram/md5/%s`;
needs internet, about 3 GB for a human genome), checks it against the checksum, and writes
the FASTA, contigs in header order, with its `.fai`. `--source` gives other places to look,
tried in order: a URL or path in which `%s` is the checksum and `%2s` its next two
characters, as in htslib's `REF_PATH` (e.g. a site's local store, `/data/refs/%2s/%2s/%s`).

Contigs the registry does not hold (custom contigs, spike-ins such as lambda or pUC19,
patched or masked sequences) stop it, listed, and nothing is written; what it fetched is
kept in `<output>.download/`, so a second try only fetches the rest. `--cache DIR` keeps
fetched sequences for good, in htslib's `REF_CACHE` layout. The FASTA is upper case: the
checksums are of the upper-case sequence, so soft-masking is not recoverable.

**The reference cache** holds one folder per FASTA, `<fasta name>-<hash>`, named after the
FASTA's content (SHA-256), with the files under the names hich looks for beside the FASTA.
A copy of the FASTA elsewhere finds the same folder; an edited FASTA gets a new one. Hashing
a genome takes seconds, and is done only when something is missing from the settings and
the FASTA's folder, and only once per FASTA: `fingerprints.tsv` in the cache remembers it by
path, size and modification time. The copy into the cache runs on the machine that launched
the run.

`reference_cache` moves it, for example to project space a lab shares (cluster home
directories often have small quotas, and a human genome's indexes take 10-20 GB);
`~/` is your home directory. `reference_cache: none` keeps no cache: what a run builds is
published to `reference/` in the output directory instead. Deleting a folder, or the
whole cache, only means the next run builds its files again.

**Conversion**, stated as what the chemistry does to the reads, not by
protocol name. `conversion_chemistry` must be given. Which read shows which conversion is
detected from the reads unless declared (see [Conversion check](#conversion-check)):

```yaml
conversion_r1:                         # CT | GA: which conversion read 1 shows; unset: detected
conversion_r2:                         # CT | GA: read 2 (paired only); unset: the opposite of r1
```


| Setting | Meaning |
|---|---|
| `conversion_chemistry: CtoT` | unmodified C is read as T: bisulfite, EM-seq |
| `conversion_chemistry: mCtoT` | modified C is read as T: TAPS |
| `conversion_r1: CT` | read 1 is C-depleted and T-enriched (it carries C→T conversions) |
| `conversion_r1: GA` | read 1 is G-depleted and A-enriched (it is the complement of a converted strand) |

Paired-end reads always have one `CT` read and one `GA` read. Examples, for
the documentation only, since hich never infers settings from a protocol
name:

| Library | `conversion_r1` | `conversion_r2` |
|---|---|---|
| directional bisulfite or EM-seq (most WGBS kits) | `CT` | `GA` |
| PBAT-like, including snmC-seq and snm3C-seq | `GA` | `CT` |
| directional TAPS | `CT` | `GA` |

hich checks this itself: it counts C, T, G and A in the first 100,000 reads of each
FASTQ. The `CT` read has far fewer C than G, and the `GA` read far fewer G than C. For
TAPS the shift is small and shows mainly at CpG dinucleotides.

What hich does with it:

| Chemistry | minibwa | Read order given to minibwa | alnbase strand file | alnbase query file |
|---|---|---|---|---|
| `CtoT` | `--meth` (three-letter index) | the `CT` read first | `directional.toml` | CG/CH, read C = methylated |
| `mCtoT` | plain | the `CT` read first | `directional.toml` | CG/CH, read T = methylated (from the asTair validation `taps.toml`) |
| none (Hi-C only) | plain | natural order | `unconverted.toml` | contacts only |

With Hi-C, minibwa also gets `--hic -s 20 -m 20`, or `--hic` alone for single-end reads (see [architecture: Alignment](architecture.md#alignment)).

Pre-aligned BAM/CRAM input (for example Ultima's own alignment of sciMET
data) is not realigned. Its strand file is `directional.toml`, which is
right for directional libraries whose FLAG follows the SAM specification.
The conversion check (below) confirms that.

Single-end `GA` reads (`layout: single`, `conversion_r1: GA`) are reverse-complemented
before alignment, so minibwa sees `CT` reads. That is allowed for
`assay: methylation` only. A Hi-C co-assay with single-end `GA` reads is
refused, because reversing a read reverses its contact orientations.

### Optional, with defaults

A setting shown without a value has no default: leave it out to leave it unset.

```yaml
layout:                                # paired | single; unset: from the sample sheet

# Methylation.
methylation_contexts: [CG]             # contexts written to outputs; any of CG, CHG, CHH, CH
methylation_min_base_quality: 20       # proposed
methylation_min_mapq: 30               # proposed; each record's own MAPQ
methylation_trim_r1_5p:                # read-end trimming: bases ignored at each end of each mate
methylation_trim_r1_3p:                # (single-end reads use r1); choose from qc/mbias.tsv.
methylation_trim_r2_5p:                # Unset ignores none.
methylation_trim_r2_3p:
methylation_max_ch_fraction: 0.5       # conversion filter (below); proposed; choose from qc/conversion.tsv
methylation_min_ch_calls: 3            # proposed; a read with fewer CH calls is not judged
methylation_fill_in:                   # bases dropped at each restriction cut site (fill-in, below);
                                       # unset: each enzyme's 5' overhang; 0 keeps them

# Contacts.
contacts_min_mapq: 30                  # proposed; per pair, least(mapq1, mapq2)
contacts_short_piece_length: 50        # proposed; a side aligned over fewer read bases is a short piece;
                                       # 0 turns the rule off
contacts_short_piece_min_mapq: 60      # proposed; minimum MAPQ of a short piece
contacts_cis_min_distance_inward: 1000      # +- pairs, bp; proposed; choose from qc/contact_distance.tsv
contacts_cis_min_distance_outward: 1000     # -+ pairs
contacts_cis_min_distance_same_strand: 0    # ++ and -- pairs
contacts_enzymes: []                   # restriction digests only, e.g. [DpnII] or [DpnII, HinfI] (Arima):
                                       # removes cis pairs with both sides on one restriction fragment
contacts_filter:                       # an SQL file of your own: a contact rule added to these, or
                                       # replacing them (see Custom contact rule, below)

# Both modalities.
mask:                                  # BED of regions removed from both modalities (e.g. a blacklist)
regions:                               # BED of the only regions kept in both modalities; unset keeps
                                       # the whole reference
chromosomes:                           # contigs kept in both modalities' final files, e.g. [chr1, chr2];
                                       # unset keeps every contig

# Cells: single_cell mode only; all measured before any filter.
cells_min_reads: 10000                 # non-duplicate mapped read pairs (reads, if single-end);
                                       # check it against qc/summary.tsv
cells_min_contacts:                    # UU contacts that are not duplicates
cells_min_cg_calls:                    # CG calls
cells_max_ch_level:                    # fraction of CH calls methylated (conversion)
cells_barcodes:                        # a file of allowed barcodes, one per line
pseudobulk: true                       # also the bulk outputs over all the cells together; false: only
                                       # the per-cell outputs (see Pseudobulk, below)

# Matrices.
mcool_resolutions: [1000, 2000, 5000, 10000, 20000, 50000, 100000, 200000, 500000, 1000000, 2000000, 5000000]
scool_resolutions: [50000, 100000, 200000, 500000, 1000000]
normalization: [SCALE]                 # hictk balance methods for .mcool/.hic: SCALE, ICE, VC; [] for none

# Tuning.
alnbase_shards_per_worker: 2           # alnbase query --shards-per-worker
```

List settings (`contacts_enzymes`, `chromosomes`, the resolutions, …) can only be given
in the params file: `--contacts_enzymes DpnII` on the command line stops the run, since a
list cannot be given as one word.

### Resources

**Set these before a real run.** hich's defaults are sized to run almost anywhere, not to
use a big machine well. Left as they are on a 64-core server, a run uses a fraction of it
and takes many times longer than it needs to. Tuning is a few lines in a config file of
your own, passed with `-c my.config`. CPUs and memory are not params-file settings: they
are set per process, as in any Nextflow pipeline.

#### How a run's work is divided

| Process | Default | Runs | What it does, and how it uses more resources |
|---|---|---|---|
| `PREP_FILE` | 8 CPUs; 12 GB, or 20 GB for CtoT | once per input file, in parallel | Alignment, then read editing and sorting. The largest share of a bulk run. minibwa scales well with threads. Memory: minibwa's index (about 7 GB for a human genome, 13.3 GB for the methylation index) and 3 GB for its read batches and the pipe; samtools sort gets the rest, split between its threads (half the CPUs), 256 MB to 2 GB each, and spills to disk past that. |
| `MARKDUP` | 4 CPUs, 4 GB | once per run | samtools merge and markdup. |
| `ALNBASE_QUERY` | 4 CPUs, 4 GB | once per run | Writes CPUs × `alnbase_shards_per_worker` partitions (8 by default). Every later step runs once per partition, so more CPUs here give later steps more to run in parallel. |
| `CONTACTS`, `FILTERED`, `QC`, `SCOOL` | 4 CPUs, 8 GB | once per partition, in parallel | DuckDB jobs: 1.6× faster on 4 threads than on 2, 2.8× on 4 than on 1. They spill to disk past their memory, which slows them. |
| `METH_BULK`, `METH_SC`, `PAIRS_FILE` | 8 CPUs, 12 GB | once per run | One DuckDB job over every partition. |
| `HICTK` | 4 CPUs, 4 GB | once per run (bulk) | `.mcool` and `.hic`. `convert` is fastest at 4 threads and slower at 8; `balance` uses one thread. |
| `MINIBWA_INDEX`, `AREF` | 8 GB | only when an index is built | minibwa: its fast algorithm with about 20 bytes per base (64 GB for a human genome; 128 GB for the methylation index), else its low-memory one (8.4 GB and 46 min for hg38, about twice for the methylation index). |
| everything else | 2 CPUs, 4 GB | | small jobs |

Two things follow:

- **Alignment runs once per input file.** A library given as one large FASTQ pair is aligned by a single `PREP_FILE` task, so give that task most of the machine. A library split by lane into several files is aligned in parallel, so split the CPUs between them.
- **Everything after `ALNBASE_QUERY` runs once per partition.** On a large machine, raise `ALNBASE_QUERY`'s CPUs (or `alnbase_shards_per_worker`), so there are at least as many partitions as the machine can run at once.

#### On one machine, without a scheduler

Nextflow's local executor runs as many tasks at once as fit in the machine's CPUs and
memory, by default all of them. To share the machine with others, set what hich may use.
For example, for a 64-core, 256 GB server:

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

`PREP_FILE`'s memory covers minibwa's index and 3 GB for its read batches and the pipe; samtools
sort gets what is left, 256 MB to 2 GB per sort thread. Here, on hg38, each of the 24 sort
threads gets about 1.6 GB: (48 − 7 − 3) / 24. For CtoT, add about 6 GB for the methylation
index to keep the same. On a workstation or laptop with little data, `-profile
small` caps every request at 2 CPUs and 4 GB, which is enough for the quick start and the
test datasets.

#### On a SLURM cluster

The executor, queue and time limits go in a config of your own.
`examples/configs/slurm.config` is one for SLURM to copy and fill in: partition, account,
wall times that grow on retry, the largest node a request may grow to (`resourceLimits`),
a gentle submission rate, and commented lines for a scratch work directory and a shared
reference cache. Launch Nextflow from inside hich's environment: tasks inherit its `PATH`.
`examples/configs/slurm-launch.sh` runs the Nextflow head job as a SLURM job of its own,
so a run outlives the login session:

```
nextflow run hich -params-file run.yaml -c slurm.config -resume     # on a login node, in tmux
sbatch slurm-launch.sh run.yaml                                      # or as a job
```

Size each task to the nodes of the partition: `sinfo -N -o "%N %P %c %m"` lists each node's
CPUs and memory. Set `resourceLimits` to the largest node, so a retried task never asks for
more than any node has.

#### Retries

A task killed for running out of memory (or, on a cluster, time: exit statuses 130-145 and
104) runs again with its memory multiplied by its attempt number, twice at most. The index
builds double theirs, up to three times (8, 16, 32, 64 GB). Any other failure stops the
run. Changing `PREP_FILE`'s CPUs reruns it under `-resume`, because its sort thread count
is in its command; changing `ALNBASE_QUERY`'s CPUs reruns everything after it, because the
partitions change.

#### Checking that a run used its resources

```
nextflow run hich -params-file run.yaml -c my.config -resume -with-report report.html -with-trace
```

The report's resource plots and the trace's `%cpu` and `peak_rss` columns show, per task,
what was used against what was asked for. Under-used CPUs on a long `PREP_FILE`, or several
cores idle while few partitions run, are the usual signs that the config needs changing.
Tune it on a run of a few million read pairs before the full one.

#### Measuring how each step scales on your machine

`tests/scaling.py` runs hich from scratch at several CPU levels, every process given the
same number of CPUs and one task at a time, and reports per step how its time and memory
change with CPUs:

```
python tests/scaling.py run.yaml scaling --cpus 1,2,4,8,16 -c my.config
```

`scaling/summary.tsv` gives each step's speedup, its serial fraction (Amdahl's law), the
knee (the most CPUs at which it still uses at least 70% of them) and its peak memory. A
step's knee is the most CPUs worth giving it; a step that runs once per partition is better
given its knee and run several at once. Run it on a few million read pairs, on a machine
like the one the real runs use and not shared with other work (inside a whole-node
allocation on a cluster).

### Notes on the settings

Duplicates are always removed, and matrices hold `UU` pairs only.

**Restriction fragments.** `contacts_enzymes` takes enzyme names as
`cooler digest` knows them (Biopython's names). hich digests the reference
once per enzyme and removes a cis pair whose two sides are on one fragment.
Leave it unset for digests without restriction sites, such as Micro-C. The
cis distance filter removes most of these pairs anyway; the fragment filter
catches the ones longer than the distance minimums.

**Fill-in.** Before ligation, most Hi-C protocols fill in the 5' overhang
each enzyme leaves (Klenow, often with biotin-dCTP). Those bases are made in
the tube, so their methylation calls report the nucleotides used (usually
unmethylated, methylated with 5-methyl-dCTP), not the genome. For DpnII the
junction reads `GATC|GATC`, and the C of the CpG it creates is a filled-in
base on both strands. With `contacts_enzymes` set, a co-assay drops every
call on `[cut, cut + overhang)` of each cut site, on both strands: 4 bases
for DpnII and MboI, 3 for HinfI and DdeI, none for blunt cutters and 3'
overhangs (NlaIII), which are not filled in. A site that was not cut loses
those calls too, about 1.5% of positions for a 4-cutter. `methylation_fill_in`
sets another width for every cut site, and 0 keeps them, for a protocol
without fill-in. `qc/meth_cut_distance.tsv` shows the effect before any
filter: methylation by distance from the nearest cut site, where filled-in
bases show as a dip (or a rise) at 0 to the overhang. The aligner can push a
junction a base or two into the duplicated site, so some filled-in bases land
just outside the window; the table shows how many.

**Contexts.** `methylation_contexts` sets what the outputs contain. CG is
the default. The CH queries run whenever the conversion filter is on, even
for a CG-only output, because the filter is computed from CH calls. Only
the selected contexts are written.

**Conversion filter.** This filter catches reads whose chemistry did not
behave. It is written once and means the same for both chemistries,
because alnbase-agg counts "methylated" by meaning, not by read base. A read
fails if it has at least `min_ch_calls` CH calls and the fraction called
methylated exceeds `max_ch_fraction`; a read with fewer is not judged. In mammalian cells non-CG
methylation is low outside neurons, so a high CH level marks a technical
failure:

- `CtoT` (bisulfite, EM-seq): CH read as C means unconverted, so a high
  fraction is **under-conversion**.
- `mCtoT` (TAPS): CH read as T means converted although unmodified, so a high
  fraction is **over-conversion** or damage.

It uses alnbase-agg's `read_fails('mCH', 'ratio', '>', t)`.

**Cells.** All barcodes are called and stored, and all are listed in the QC
tables. The `cells` thresholds decide which barcodes are written to
`.scool`, Amethyst H5 and cellInfo: a cell reaches `min_reads` and passes
every other threshold that is set, all read from `qc/summary.tsv`, so all
measured before any filter. `qc/cells.tsv` lists the cells. `min_reads` defaults to 10,000, a
starting point: sensible values differ by protocol and depth, so check it
against `qc/summary.tsv`, which lists every barcode, and change it if the
cells and the background are not separated there (see below). A run in which no barcode
passes says so and writes no per-cell file.

**Mask.** `mask` is a BED file (0-based, half open, as every BED is) of
regions to remove: contacts with either side in a region, and calls in a
region, are filtered out. Columns after the
third and comment lines are ignored; intervals may overlap.

**Regions.** `regions` is a BED, read as the mask is, of the only regions
kept: hich adds everything outside them to the mask, so a contact is kept only
if both sides are in a region, and a call only if it is in one. A contig
with no region is removed whole. With both set, what is kept is inside the
regions and outside the mask.

**Custom contact rule.** `contacts_filter` names an SQL file of your own,
read after hich's contact filters (`sql/contacts_selected.sql`). It redefines
the view `pairs_judged` from `pairs_judged_hich`: every stored contact, with
the columns of `pairs/*.parquet`, and hich's verdict in `kept`. Every count in
`qc/` and every matrix reads `pairs_judged`, so they follow the rule.
[`assets/contacts_filter.sql`](../assets/contacts_filter.sql) is the default,
which changes nothing, and the example to copy. To add a rule:

```sql
CREATE OR REPLACE VIEW pairs_judged AS
SELECT * REPLACE (kept AND least(mapq1, mapq2) >= 40 AS kept)
FROM pairs_judged_hich;
```

Setting `kept` outright, without `kept AND`, replaces hich's filters.

**Pseudobulk.** A single-cell run also writes the bulk outputs over all its
cells together: `run.mcool` and `run.hic`, and a `run.<context>.bedGraph` per
context, beside the per-cell files. They are made as a bulk run's are, from the
same settings (`mcool_resolutions`, `normalization`, `methylation_contexts`) and
the same filters, from the cells in `qc/cells.tsv`; barcodes that are not cells
are left out. `pseudobulk: false` writes only the per-cell outputs.

**Resolutions.** Matrices use the 1–2–5 series. Bulk `.mcool` and `.hic` go
from 1 kb to 5 Mb. `.scool` is coarser, from 50 kb to 1 Mb, with one file
per resolution, because single cells have few contacts per bin.

**Filter defaults are fixed.** hich never derives thresholds from a run's
own data; `cells_min_reads` too is a fixed number. The QC tables show the
distributions each threshold acts on, so a user can choose different values
and re-run from the stored pairs and hits.

## Conversion check

Before alignment, hich measures the conversion of every methylation input. For each FASTQ,
or for the reads of a pre-aligned file restored to sequencing orientation with
`samtools fastq`, it counts bases in the first 100,000 reads of each read and decides
which conversion each shows:

- `CtoT`: a `CT` read is C-depleted relative to G (fewer than 0.9 C per G), a `GA` read
  G-depleted relative to C.
- `mCtoT`: only methylated C is converted, so the overall composition barely moves. A
  converted CpG reads `TG` in a `CT` read and `CA` in a `GA` read, while unconverted DNA has
  as many `TG` as `CA`. The `TG` excess over `CA` counts converted CpGs and the `CG` left
  counts unconverted ones, so `cpg_converted = (TG - CA) / (|TG - CA| + CG)` estimates the
  fraction of CpGs converted: positive in a `CT` read, negative in a `GA` read. At least
  0.3 is a `CT` read, at most -0.3 a `GA` read. Mammalian DNA, with 60-80% of CpGs
  methylated, gives about ±0.7; a sample with under about a third methylated is `unclear`
  and must declare its conversion. The threshold is set a priori for mammals and is to be
  checked on the first real TAPS data.

What hich does with it:

- **Not declared** (`conversion_r1` and `conversion_r2` left out): every read must show a
  conversion clearly, paired reads one `CT` and one `GA`, and every input file the same
  one. hich then uses it and says so (`the reads show conversion_r1 = GA`). Otherwise the
  run stops before alignment, gives the measured composition and asks for the conversion to
  be declared; that usually means `conversion_chemistry` is wrong, or the reads are not
  converted at all.
- **Declared**: on a mismatch, the run stops before any alignment, giving the measured and
  expected composition. `--force` lets the run continue. For `mCtoT`, a read that shows
  neither conversion is `unclear`, not a mismatch: the run continues, and the table says so.

Either way, the measured composition and what each read showed are written to
`qc/<input>.conversion_check.tsv`. Declaring either of `conversion_r1` and `conversion_r2`
declares both, since paired reads always have one of each.

## Stopping and resuming

Some settings can only be chosen after seeing the run's own QC: the cell
threshold, and possibly different filter values. hich supports this by
stopping and resuming, which is how Nextflow handles pauses. A run cannot
wait for input mid-way.

| Stop point | Stops after | Before | Used to decide |
|---|---|---|---|
| `stop_after_qc: true` | calling, contact extraction and all QC tables, combined across partitions | any final file (`.mcool`, `.hic`, `.scool`, bedGraph, Amethyst H5) | `cells_min_reads`, and any filter values to change |

`stop_after_qc` writes every QC table and no final file. For a first single-cell run of
a new protocol, stopping after QC and reading `qc/summary.tsv` shows whether the default
`cells_min_reads` (10,000) separates the cells from the background.

To continue, edit the params file and run the same command again with
`-resume`. Nextflow reruns only the tasks whose inputs changed, so changing
the cell threshold or a filter value reruns only the final-output steps.
This works because each setting is passed only to the processes that use
it. Alignment never sees a filter value, and calling never sees the cell
threshold.

`-resume` needs the run's Nextflow work directory. Once it is cleaned up,
a rerun starts over, so keep it until the settings are final.

## What each final file records

Each final file records the hich version and the settings that shaped it, as JSON with
the keys `hich` (the version) and `settings`. The settings are the run's own (assay, mode,
layout, reference, conversion, hook, mask, regions, chromosomes) and the file's: the contact
settings for matrices, the methylation settings for methylation files, and the cell
thresholds for per-cell files. Paths are recorded, not file contents.

| File | Where |
|---|---|
| `.mcool` | cooler's `metadata` attribute of each resolution, under `hich`: `cooler info run.mcool::resolutions/10000` |
| `.scool` | cooler's `metadata` attribute of the file and of each cell, under `hich` |
| Amethyst `.h5` | the root attribute `hich` |
| bedGraph | the first line, `#hich {...}`; bedGraphToBigWig, bedtools and IGV skip it |
| `.hic` | nowhere: the format has no place for it. The `.mcool` beside it has the record |

`qc/run_settings.json` holds every setting of the run, the version and what the run
detected.

## Outputs the user manages

The per-partition hit tables and pairs tables
are kept in the output directory (`hits/`, `pairs/`). Nothing in the run needs them after
the final files are written, so a user who will not re-filter can delete
them once the run is complete. hich never deletes them itself.

## Not hich's responsibility

- Choosing whether alt, random or unplaced contigs are in the reference.
- Adapter or quality trimming. hich does no trimming. Read-end bias in
  methylation calls is handled by `methylation_trim_*`.
