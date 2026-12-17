# 0001. Alignment and BAM preparation

Status: Accepted. The aligner (bwa, bwa-mem2, bwameth) is superseded by [0007](0007-minibwa.md) and [0009](0009-bwa-mem3.md); the BAM preparation stands.
Date: 2026-10-20

## Context

Inputs are FASTQ (single-end, paired-end or interleaved) or already aligned
BAM/CRAM. Reads may be unconverted (Hi-C only), `CtoT` (bisulfite, EM-seq)
or `mCtoT` (TAPS), and the assay may or may not include Hi-C. Every input has
to end up in one BAM per run that is edited, overlap-resolved,
coordinate-sorted and duplicate-marked, ready for QC and extraction.

The earlier design split the merged reads into N shards (`hich shard`)
before editing and duplicate marking. That split existed so pairtools could
parse in parallel. Contacts now come from alnbase, which already partitions
its output: `alnbase query --partition-by FIELD` sends all records sharing
the key to the same output file within a run (`src/partition.rs`: `slot =
hash(key) % (n_workers * shards_per_worker)`). Partitioning by the barcode
tag keeps each cell, and so each read pair, in one file. The default,
partitioning by read name, keeps each read pair in one file. That is all
later steps need.

Facts this depends on, read from bwameth 0.2.10's source
(`~/.local/micromamba/envs/aligners/bin/bwameth.py`):

- bwameth always runs `bwa mem -T 40 -B 2 -L 10 -CM`, adding `-U 100 -p` for
  paired input (`bwa_mem()`, lines 405–416). It passes options it does not
  recognise to bwa after its own (`parse_known_args`, line 598). `-M` is
  therefore always on.
- It converts the first FASTQ C→T and the second G→A (`convert_and_write_read`,
  `read_i % 2`). Single-end reads are always converted C→T.
- Without `--do-not-penalize-chimeras`, a read whose longest match is under
  44% of its length gets QC-fail (`0x200`), loses proper-pair, and has MAPQ
  capped at 1. All records of that read pair are then set QC-fail and
  un-paired (`handle_reads`, lines 485–508).
- It keeps only the read name (`read_name`, line 106) and uses the FASTQ
  comment for its own `YS`/`YC` tags, so any comment in the input FASTQ is
  lost.
- It uses bwa or bwa-mem2 according to which index exists (lines 380–398),
  not according to an option.
- It writes `YD:Z:f|r`, the converted genome hit, which alnbase's
  `bwameth.toml` uses for the strand.
- Its scoring loses junction evidence that Hi-C needs
  (`hich_planning/aligner_edge_cases/bwameth_missing_split`). `-T 40` means
  a 30–39 bp split piece can never be aligned; `-T 30` restores 83% of the
  missing split alignments near the mate. `-B 2 -L 10` makes bwa align
  junction tails up to about 12 bp straight through as mismatches, placing
  those bases, and their methylation calls, at wrong positions.
- bwa keeps the last value of a repeated option: `bwa mem -T 40 -T 30` aligns
  a 35 bp split piece exactly as `-T 30` does (checked with bwa 0.7.19 on a
  synthetic read). So options passed after bwameth's own override them.
- bwameth's own argument parser treats a separate option value as an input
  file: `-T 30` makes it read a FASTQ called `30` and pass `-T` to bwa with
  the next file name as its value. Pass-through options must therefore be
  single tokens: `-T30`, `-5SPM`. (Found running bwameth 0.2.10 on the
  smoke data, 2026-10-20.)

## Decision

### 1. No sharding step

`hich shard`, the `XK` shard-key tag, its `key_bin` setting and the shard
count are removed. Parallelism comes from three places:

- **Per input file:** everything before duplicate marking, below.
- **Inside the tools:** `samtools sort` and `markdup` use threads, and so does
  `alnbase query`.
- **Per alnbase output partition:** contacts and per-cell outputs run once
  per partition file, in parallel.

### 2. Per input file: alignment and preparation

One task per input file, one pipe, ending in a coordinate-sorted
`prepped_i.bam`:

```
<aligner, or addreplacerg for BAM/CRAM input>
  | samtools collate -O -u -                                              # explicit name grouping, every input
  | hich edit [--hook hook.py]
  | alnbase overlap --contained flag --split-secondary --keep r1 --stats overlap_i.tsv - -   # paired-end only
  | samtools fixmate -m -u - -
  | samtools sort -o prepped_i.bam -
```

- **Name grouping is explicit and unconditional.** Aligner output is
  normally grouped by read name already, but hich does not rely on that. Every
  input goes through `samtools collate` before `hich edit`, whatever its
  header says. Grouping is all that `hich edit`, `alnbase overlap` and
  `fixmate` need, and `collate` is cheaper than a full `samtools sort -n`.
  `collate -f` is never used, because it keeps only primary alignments and
  would drop split pieces.
- **Everything up to sorting works on one input file.** A read pair never
  spans two files, so editing, overlap and `fixmate`, which all work one
  read pair at a time, need nothing from other files. They run in parallel
  across files.
- **The hook sees one file at a time,** so `ctx.filename` and `ctx.row`
  (the file's sample-sheet row) are plain values. There is no read-group
  lookup. The barcode can be built from anything the hook can see, because
  no earlier step needs it.
- **`alnbase overlap` runs before `fixmate`,** because it rewrites mate
  fields that `fixmate -m` must then see.
- **The only branch** is overlap, which paired-end runs include and
  single-end runs skip.

### 3. Aligner and flags

hich adds `-5M` to every alignment, plus `-SP` when the assay includes Hi-C.
`-M` is already set inside bwameth; passing it again is harmless.

| Chemistry | Assay | Command |
|---|---|---|
| none | Hi-C | `bwa mem` or `bwa-mem2 mem` `-5SPM` `[-p]` |
| `CtoT` | methylation | `bwameth.py --do-not-penalize-chimeras -5M -T30 -B4 -L5` |
| `CtoT` | Hi-C + methylation | `bwameth.py --do-not-penalize-chimeras -5SPM -T30 -B4 -L5` |
| `mCtoT` | methylation | `bwa mem` or `bwa-mem2 mem` `-5M` `[-p]` |
| `mCtoT` | Hi-C + methylation | `bwa mem` or `bwa-mem2 mem` `-5SPM` `[-p]` |

- Amended 2026-11-16: bwa and bwa-mem2 also take `-T 20 -c 50` when the assay includes Hi-C, chosen by a settings sweep. See [Alignment](../architecture.md#alignment).
- `[-p]` is for interleaved FASTQ. bwameth takes `--interleaved` instead.
- Single-end runs use the same commands with one FASTQ. `-S` and `-P` only
  affect read pairs.
- **bwameth input order:** the FASTQ declared `CT` is passed first. For
  single-end `GA` reads (methylation-only runs), reads are reverse-complemented
  first, for example with `seqtk seq -r`.
- **`--do-not-penalize-chimeras` is always passed to bwameth,** for every
  assay. Hi-C contacts are chimeric reads. For methylation-only runs, chimeric
  reads are left to the methylation filters, not silently QC-failed.
- **bwameth's scoring is replaced with bwa's defaults** (`-T30 -B4 -L5`), so
  a co-assay aligns junctions as a Hi-C-only run does: split pieces of 30 bp
  or more are found, and short junction tails are clipped rather than
  aligned through as mismatches. (Amended 2026-10-20, after the test
  datasets showed 600–1,000 methylation calls per co-assay dataset placed at
  wrong positions under bwameth's `-B 2 -L 10`.)
- **bwa versus bwa-mem2 for bwameth** follows the index the user built. The
  input checks confirm that the index matching `aligner` exists.
- **Read group:** one `@RG` per input file, recording the file name, path and
  sample-sheet row. It is set by the aligner (`-R` for bwa or bwa-mem2,
  `--read-group` for bwameth), or by `samtools addreplacerg` for BAM/CRAM
  input. It is kept for provenance and QC strata.

### 4. BAM and CRAM input

`samtools addreplacerg`, then the same pipe as FASTQ input from
`samtools collate` onwards. Records are not realigned. A pre-aligned file may flag split pieces
as supplementary rather than secondary; everything downstream handles both
(see 7).

### 5. Per run: merge and mark duplicates

One task per run:

```
samtools merge -u - prepped_*.bam
  | samtools markdup -c -S --barcode-tag CB -s -f markdup.txt --write-index - run.bam
```

- **This is the one step that sees the whole run.** It streams, and both
  tools use threads.
- **The barcode reaches duplicate marking through `markdup --barcode-tag`**
  (the `barcode_tag` setting, `CB` by default), reading the tag `hich edit`
  wrote. `fixmate` has no barcode option and needs none: it fixes mate fields
  and adds the mate score within one read pair.
- **Duplicate marking is exact,** for bulk and for single-cell alike. The
  earlier design's approximations for bulk (missed duplicates at shard-key
  bin edges) and its risk of a barcode split across shards both disappear.
- `run.bam` is coordinate-sorted and indexed. It is the input to global QC
  and to `alnbase query`.

### 6. Partitioning for extraction

`alnbase query` partitions its output:

- **Single-cell:** `--partition-by CB:Z`. Each cell, and so each read pair,
  is in one file.
- **Bulk:** the default, read name. Each read pair is in one file.

`contacts.sql` and contact and methylation QC run once per partition file.
The partition count is `--threads × --shards-per-worker`. The per-cell
outputs differ:

- **`.scool`:** one file per partition, then `alnbase-agg merge-scool`.
- **Amethyst H5:** one alnbase-agg run reads every partition file through a
  glob. DuckDB aggregates and sorts the sites per cell across all
  partitions, and alnbase-agg's writer streams the cells one at a time into
  a single H5 file. This needs no change to alnbase-agg. Its writer replaces
  the context group on each run, so writing one partition at a time into the
  same file would not work without a change. A single run avoids that.

### 7. Split alignments and duplicates

Because `-M` is always on, split pieces of a read are flagged secondary
(`0x100`), not supplementary. Pre-aligned input may use supplementary
instead. So:

- **A record is primary** if it is neither secondary nor supplementary. That
  is already the paired-end contact rule.
- **Duplicate status is taken per read, from its primary record,** in SQL,
  for contacts and for methylation hits alike. `samtools markdup -S` marks
  supplementary records of duplicates but not secondary ones, so the
  `is_duplicate` flag on a split piece cannot be trusted under `-M`. This
  follows the same rule as single-end MAPQ: judge the read by its primary.

### 8. Overlap and split pieces (amended 2026-10-20)

`alnbase overlap` leaves secondary records out of resolution, because by the
SAM specification a secondary is an alternative placement of the same bases.
bwa's `-M` labels the pieces of a split read secondary, although the
specification calls them supplementary. The test datasets showed the result:
when mates overlap across a ligation junction, the overlap was not resolved,
and 1,700–2,200 calls per co-assay dataset were counted from both mates.

alnbase overlap gained `--split-secondary`: a secondary record with an `SA`
tag is resolved as a supplementary, and written back as secondary. hich
passes it. This keeps the fix inside the tool that needs it, at its speed,
and leaves `hich edit` for user-facing dataset adaptation. Relabelling the
pieces in `hich edit` was the alternative; it was not chosen, so the
published `run.bam` keeps bwa's labels.

## Consequences

- **Fewer parts:** no `hich shard`, no `XK` tag, no `shard` or `key_bin`
  settings, no `unprocessed_k.bam`, and none of the sharding rules or
  risks. hich's own Python tools drop to `hich edit` and `hich qc bam`.
- **One shared path from `hich edit` onwards,** whatever the input. FASTQ
  and BAM inputs differ only in their first command.
- **One `run.bam` per run** instead of N shard BAMs. Restarting from stored
  outputs starts from `run.bam`.
- **The reads are stored twice:** once as the per-file `prepped_i.bam`
  files, and once as `run.bam`. This is accepted, because the only way to
  avoid it is to align every input file in one task, which gives up parallel
  alignment. `prepped_i.bam` lives only in Nextflow's work directory and is
  never published. It can be removed with `nextflow clean` once the run is
  complete and no `-resume` is needed.
- **Barcodes must be in the read name, a tag, or the file,** never in a FASTQ
  comment, because bwameth discards comments. The docs must say this.
- **Single-end `GA` with Hi-C stays refused** (unchanged).
- **Superseded earlier decisions:** "shard before editing and duplicate
  marking", "shard key: barcode / `XK`", and "hook runs per shard" (see the
  [decision log](README.md#decisions-made-before-this-log)).
- **Changes to existing documents, once accepted:**
  - `architecture.md`: replace Stages 1–3 with sections 2–5 above. Remove
    Sharding, the `XK` tag, the shard-related risks, and the claim that
    `markdup -S` stops duplicate contacts leaking through split alignments.
    Add partitioning (6) and the per-read duplicate rule (7). Update the
    data-flow diagram and the file table.
  - `config.md`: remove `shard`; simplify the hook context (`ctx.filename`,
    `ctx.row`).
  - `features.md`: remove `hich shard` and its tests; add the per-read
    duplicate rule for `contacts.sql` and `meth.sql`, partition-parallel
    contacts and outputs, and the items under To verify.

## Direction for the next record

The run goes straight through methylation calling and contact extraction
with no decision point before them. Filters based on QC (cells, libraries,
regions, observations) are applied only when Amethyst H5 files and contact
matrices are built. The next record, on QC tables and filtering, settles the
details. Two things probably follow from it:

- **Read-level QC can come from alnbase's rows,** not from `hich qc bam`.
  With the contact query file, alnbase writes rows for both ends of every
  mapped record, and a row with no hit for every record without one,
  unmapped records included. MAPQ, flags, duplicates, reads per barcode and
  per chromosome are then SQL over those rows, partition by partition. That
  removes the last Python QC tool and a serial pass over `run.bam`. Nothing
  is lost, since no decision needs read-level QC before calling.
- **`--stop_after global_qc` is no longer needed.** `--stop_after qc`,
  after calling and all QC and before any final file, remains the one
  decision point.

## To verify

- That bwa-mem2 also keeps the last value of a repeated option, as bwa does.
- That `-B4 -L5` does not cost mapping rate on real bisulfite data; measure on
  realigned snm3C cells.
- `-SP5` passed through bwameth alongside its own `-p` produces the expected
  Hi-C alignments: no forced pairing, 5′-most piece primary.
- `samtools fixmate -m` and `samtools markdup` on single-end input: markdup
  should work without mate tags.
- `samtools merge` then `markdup` throughput on the largest expected run,
  since this is the one step that sees the whole run.
- Whether markdup should use optical-duplicate detection (`-d`) for
  patterned flow cells. Off for now.
