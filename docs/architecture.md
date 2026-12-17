# hich architecture

hich is a Nextflow pipeline, plus a few small Python tools and SQL files, that turns
Hi-C, DNA methylation and co-assay reads (for example snm3C-seq or methyl-HiC)
into contact matrices, methylation tracks and QC tables. It handles bulk and
single-cell libraries, single-end and paired-end reads, and FASTQ, BAM or CRAM
input.

This document describes the target design. The build list is in
[`features.md`](https://github.com/bskubi/hich/blob/main/docs/features.md), and every user-facing setting is in
[`config.md`](config.md). The earlier design, with its TileDB store, its
parallel `pairtools parse` engine and its figures, is kept for reference in
[`archive/v1-shard-redesign/`](https://github.com/bskubi/hich/tree/main/docs/archive/v1-shard-redesign).

## Scope

In scope:

- Assays: Hi-C, DNA methylation (bisulfite or enzymatic conversion), and
  co-assays of the two.
- Library types: bulk, and single-cell or otherwise barcoded (the barcode can
  mark a cell, a nuclei pool or a multiplexed sample).
- Reads: single-end, paired-end and interleaved FASTQ, or aligned BAM or CRAM.
  A run is all single-end or all paired-end; the input checks refuse a mix.
- Outputs: pairs parquet, `.mcool` and `.hic` (bulk), `.scool` (single-cell),
  bedGraph (bulk), Amethyst H5 (single-cell), and QC tables.

Out of scope: feature calling (compartments, TADs,
loops, DMRs), and multi-way contact methods such as SPRITE.

## Ground rules

| Rule | Consequence |
|---|---|
| **One condition per pipeline run.** | A run has one sample sheet, and every row belongs to the same condition. Several conditions are handled by running the pipeline several times. |
| **Easy to read and inspect; as little new code as possible.** | Existing CLI tools and dependencies do every job they can. New code is two short Python tools and a set of SQL files; see [Code principles](#code-principles). |
| **Prepare per input file, then mark duplicates once per run.** | Alignment, editing, overlap masking and sorting run per input file, in parallel. One merge and duplicate-marking step then sees the whole run. There is no sharding step; see [decision 0001](decisions/0001-alignment-and-bam-prep.md). |
| **alnbase partitions by cell.** | `alnbase query` writes one file per partition, keeping each cell (single-cell) or each read pair (bulk) in one file. Contacts and QC then run per partition, in parallel. |
| **Duplicates are marked once, on the BAM.** | One `samtools markdup` pass per run, barcode-aware for single-cell data, serves both modalities, so a co-assay makes one duplicate call per molecule. Pairs carry that call; there is no separate duplicate step for pairs. |
| **One alnbase run serves both modalities.** | `alnbase query` reads `run.bam` once, with the methylation query files and the contact query file together. alnbase-agg SQL turns the hits into methylation outputs and into contacts. pairtools is not used. |
| **Contacts follow one fixed rule per endedness.** | Paired-end: one contact per read pair, from each mate's primary alignment. Single-end: one contact per pair of consecutive alignments along the read. There are no walk policies to choose; see [Contact extraction](#contact-extraction). |
| **All filters are per-modality.** | Nothing is filtered before extraction. Filters are applied afterwards, as SQL over the parquet outputs, per pair for contacts and per hit or read for methylation. A filter shared by both modalities (duplicates, MAPQ, chromosomes, barcodes) uses the same settings in each. |
| **Users state the chemistry; hich finds or checks the read conversions.** | The params file says what the conversion chemistry does. Which read shows which conversion is detected from the reads, or, if the params file declares it, checked against them; the run stops on an unclear detection, or on a mismatch unless `--force` is given. hich never infers anything from a protocol name. See [Conversion check](#conversion-check). |
| **Approximately right, simply, over exactly right.** | Where an exact rule is costly, hich uses a simple approximation and documents it. |
| **QC is measured before the filters it describes.** | Global QC reads the unfiltered `run.bam`. Modality QC reads the parquet outputs before the modality filters. |
| **Decisions that need QC are made between runs.** | The run can stop after QC, before any final file, and resume with new settings. Only the steps a changed setting affects are rerun. See [Stopping and resuming](#stopping-and-resuming). |
| **QC tables are tidy TSV of additive counts.** | Each partition writes counts; combining partitions is a sum. Rates are computed after the sum. |
| **Matrices keep raw counts, with SCALE weights alongside.** | Bulk `.mcool` and `.hic` are normalised with `hictk balance scale` by default. The weights are stored next to the raw counts, which are never changed, so other normalisations can still be computed from the same file. `.scool` is not normalised. |

## Data flow and disk writes

In the diagram, rectangles are processes and cylinders are files written
to disk. Blue rectangles run hich's own code: a Python tool or a hich SQL
file. A thin arrow between two processes is a Unix pipe; nothing is written
between them. A thick arrow reads or writes a file on disk. `samtools sort`
and `samtools collate` spill temporary files to scratch space internally;
those are not pipeline intermediates and are deleted when the command ends.

```mermaid
flowchart TD
    classDef disk fill:#fef3c7,stroke:#b45309,color:#000
    classDef hich fill:#dbeafe,stroke:#1d4ed8,color:#000

    subgraph S1["Stage 1 · one task per input file"]
        FQ[(FASTQ)] ==> CC["conversion check<br/>(methylation; detects, or stops on mismatch)"]
        CC --> AL["bwa-mem3 mem<br/>(--hic, --meth by modality)"]
        BC[(BAM / CRAM)] ==> RG["samtools addreplacerg"]
        AL --> SV["samtools view -u"]
        SV --> ED["hich edit (user hook)<br/>or hich tag (no hook)<br/>checks grouping"]:::hich
        RG --> CO["samtools collate"]
        CO --> ED
        ED --> OV["alnbase overlap --contained flag --split-secondary --keep r1<br/>(paired-end)"]
        OV --> FM["samtools fixmate -m"]
        FM --> SO["samtools sort"]
    end
    SO ==> P[("prepped_i.bam<br/>coordinate-sorted")]:::disk
    ED ==> HS[("hook stats")]:::disk
    OV ==> OS[("overlap stats")]:::disk

    subgraph S2["Stage 2 · one task per run"]
        MG["samtools merge"] --> MD["samtools markdup -S<br/>--barcode-tag CB"]
    end
    P ==> MG
    MD ==> K[("run.bam<br/>coordinate-sorted, duplicates marked, indexed")]:::disk
    MD ==> MDS[("markdup stats")]:::disk

    subgraph S3["Stage 3 · extraction"]
        AQ["alnbase query --parquet --partition-by CB<br/>methylation + contact query files"]
    end
    K ==> AQ
    AQ ==> HQ[("hits_*_* parquet<br/>one file per partition")]:::disk
    HQ ==> CT["alnbase-agg run contacts.sql<br/>per partition: primary-only (PE) or consecutive (SE)"]:::hich
    CT ==> PQ[("pairs_*_*.parquet<br/>flipped, sorted")]:::disk

    subgraph S4["Stage 4 · QC per partition, combined, then the final files"]
        QP["qc_hits.sql, qc_pairs.sql<br/>(per partition, unfiltered)"]:::hich
        FU["filtered_meth.sql, filtered_pairs.sql<br/>(per partition, with the filters)"]:::hich
        QCC["qc_sum.sql, qc_summary.sql<br/>tables, summary, cells, kept counts"]:::hich
        CF["alnbase-agg formats/pairs.sql<br/>(contacts_selected.sql)"]:::hich
        CF --> HL["hictk load → zoomify → balance scale"]
        SC["alnbase-agg formats/scool.sql per partition<br/>→ alnbase-agg merge-scool"]:::hich
        AG["alnbase-agg run meth_*.sql<br/>over all partitions"]:::hich
    end
    HQ ==> QP
    PQ ==> QP
    HQ ==> FU
    PQ ==> FU
    QP ==> QCC
    FU ==> QCC
    QCC ==> QCO[("qc/*.tsv<br/>incl. cells.tsv")]:::disk
    PQ ==> CF
    PQ ==> SC
    HQ ==> AG
    QCO ==> SC
    QCO ==> AG
    HL ==> MC[(".mcool / .hic")]:::disk
    SC ==> SCO[(".scool")]:::disk
    AG ==> MO[("bedGraph / Amethyst H5")]:::disk
```

Files written to disk, in order:

| File | Written by | Kept? | Why it exists |
|---|---|---|---|
| `prepped_i.bam` | stage 1 | no (work directory only) | One per input file: aligned or ingested, edited, overlap-resolved and coordinate-sorted. Duplicate marking needs every input file together, so this is written before the merge. Together with `run.bam` the reads are stored twice; avoiding that would mean aligning every input in one task. `nextflow clean` removes these once the run is complete. |
| hook and overlap stats | stage 1 | yes | Per-file QC that exists only while the stream passes. |
| `run.bam` | stage 2 | yes | The whole run: coordinate-sorted, duplicate-marked and indexed, but not filtered. Calling and everything after it can be re-run from it. |
| markdup stats | stage 2 | yes | Duplicate counts for the run. |
| `hits_*_*` parquet | stage 3 | yes | Every methylation call and every alignment end from one alnbase run, unfiltered, one file per partition. |
| `pairs_*_*.parquet` | stage 3 | yes | Every contact (flipped and sorted), unfiltered, built from the hits, one file per partition; all contact filtering is SQL over these. |
| per-partition QC and kept-count tables | stage 4 | work directory | Counts per partition, as parquet so an empty one keeps its column types; summed into `qc/*.tsv`. |
| `.mcool`, `.hic`, `.scool`, bedGraph, Amethyst H5 | stage 4 | yes | Final outputs. |
| `qc/*.tsv` | combine | yes | Final QC tables. |

Filtered pairs are never written. alnbase-agg's `formats/pairs.sql` writes them
straight to the `.pairs` file `hictk load` reads, and `formats/scool.sql`
bins them in the same run. Filtered hits are never written either:
alnbase-agg filters and aggregates in one DuckDB run.

## Tags

hich's tags are uppercase. Names are chosen to avoid aligners' own tags:
bwa's and bwa-mem3's `XA` and `XS`, bwameth's `YC` and `YD`, and Bismark's `XM`,
`XR` and `XG`, which bwa-mem3 `--meth` writes and pre-aligned input may carry.

| Tag | Written by | Meaning |
|---|---|---|
| `CB:Z` | the user hook, run by `hich edit`; without a hook, `hich tag` | barcode: `<library>:<cell barcode>`, or `<library>` for bulk. `CB` is the SAM specification's cell-identifier tag. |
| `XL:i` | `alnbase overlap` (its default length tag) | fragment length implied by the overlap, on read pairs whose mates overlap |
| `RG:Z` | the aligner, or `samtools addreplacerg` | the input file (a standard tag, not a hich one) |

Remapping tags, for example a barcode that arrives in another tag, is the
hook's job. The duplicate status needs no tag: alnbase writes the `0x400`
flag bit as a column (`is_duplicate`); see [Split alignments and
duplicates](#split-alignments-and-duplicates) for how each modality reads it.

Read names must be unique across all input files of a run, because records
are grouped by read name throughout (contacts, alnbase's read-name
partitions). hich makes them so: after the hook, `hich edit` (or `hich tag`) appends `:f<row>`
(the input file's sample-sheet row) to every read name, so the hook sees the
original names and nothing downstream can mistake two files' reads for one.

Barcodes must be in the read name, an existing tag, or the input file's name
or sample-sheet row. They cannot be in a FASTQ comment, because the aligner
does not copy comments into its output (bwa-mem3's `-C` would, but hich does not
use it).

## Reference files

The params file needs only the FASTA. Every other reference file (the FASTA
index, bwa-mem3's index, the alnbase `.aref`, the binned restriction fragments)
is taken from beside the FASTA under a fixed name (`<fasta>.fai`,
`<fasta>.aref`, `<fasta>.amb`, `.ann` and `.pac` with `<fasta>.bwt.2bit.64`, or
with the `<fasta>.meth.*` files for CtoT, and
`<fasta>.<enzymes>.digest.parquet`; `reference_bwamem3_index` can name another
bwa-mem3 index), else from the reference cache,
else built by `modules/local/reference` before the first step that needs it.
`workflows/reference.nf` decides where each comes from. Contig sizes, which
hictk and `cooler digest` need, are cut from the FASTA index where they are used.
Only what the run needs is built.

The reference cache (`~/.hich/references` unless `reference_cache` says
otherwise) has one folder per FASTA, named after the FASTA's SHA-256, holding
built files under the names used beside the FASTA. `lib/ReferenceCache.groovy`
names the folder, and remembers each FASTA's hash by path, size and
modification time, so a genome is hashed once. It is looked up only when the
settings and the FASTA's folder leave something missing. `CACHE_REFERENCE`
copies what a run built into it, on the launching machine (local executor,
never from Nextflow's task cache), each file under a temporary name of the
task's own, then renamed. It leaves a file that is already there, so when two
runs build the same reference at once the first to finish fills the cache.
With `reference_cache: none` the built files are published to
`reference/` in the output directory instead.

## Stage 1: per input file

One task per input file, one pipe, ending in a coordinate-sorted
`prepped_i.bam` ([decision 0001](decisions/0001-alignment-and-bam-prep.md)):

```
bwa-mem3 mem ... | samtools view -u -           # FASTQ
  # or: samtools addreplacerg ... | samtools collate -O -u -   (BAM/CRAM input)
  | hich edit --hook hook.py, or hich tag without a hook
  | alnbase overlap --contained flag --split-secondary --keep r1 --stats overlap_i.tsv - -   # paired-end only
  | samtools fixmate -m -u - -
  | samtools sort -o prepped_i.bam -
```

A read pair never spans two input files, so every step up to sorting works
on one file at a time, in parallel across files.

### Alignment

bwa-mem3 is the default aligner ([decision 0009](decisions/0009-bwa-mem3.md)).
`aligner: minibwa` runs minibwa in its place, with the options in
[decision 0007](decisions/0007-minibwa.md): the same `--meth`, `--hic` and `-5`, and
`-s 20 -m 20` where bwa-mem3 gets `-T 20`. This section describes bwa-mem3. One
command, `bwa-mem3 mem -t T -R <read group> <index> <reads>`, with options by
chemistry and assay:

| Chemistry | Assay | Options |
|---|---|---|
| none | Hi-C | `--hic -T 20` (single-end: `--hic`) |
| `CtoT` | methylation | `--meth -5` |
| `CtoT` | Hi-C + methylation | `--meth --hic -T 20` (single-end: `--meth --hic`) |
| `mCtoT` | methylation | `-5` |
| `mCtoT` | Hi-C + methylation | `--hic -T 20` (single-end: `--hic`) |

- **`--hic`** is `-5SP`: the 5′-most piece of a split read is the primary
  alignment, and mates are not paired or rescued. Split pieces are
  supplementary (`0x800`), or with `--meth` secondary (`0x100`) and
  hard-clipped; both carry an `SA` tag.
- **`-5`** without Hi-C keeps the 5′-most piece primary and keeps pairing.
- **`-T 20` for paired-end Hi-C** reports 5′ pieces of 20–30 bp before a ligation
  junction, which the default (`-T 30`) drops. The read is then placed by the piece
  after the junction, and its contact is that piece paired with itself,
  which the cis-distance filter removes. Short pieces are also where wrong
  placements come from, so contacts
  have their own filter for them (`contacts_short_piece_length`,
  `contacts_short_piece_min_mapq`; see Filters).
- **Single-end Hi-C keeps bwa-mem3's default** (`--hic` alone). Its contacts
  come from every consecutive pair of pieces, each judged by the read's
  primary MAPQ (see Contact extraction), so a spurious short piece would give
  two contacts no filter can see, while a dropped one only loses a junction.
- **`--meth` (CtoT)** aligns against the three-letter genome
  (the index's `.meth.*` files), converting read 1 C→T and read 2 G→A. SEQ stays the
  read as sequenced, and NM counts only mismatches the conversion does not
  explain. bwa-mem3 writes Bismark's `XR`, `XG` and `XM` tags, which hich does
  not read: alnbase's `directional.toml` takes the strand from the mate and
  the alignment's orientation, and alnbase makes the calls. Non-directional
  libraries are not supported.
- **The `CT` read goes first, for every chemistry.** bwa-mem3 converts read 1
  C→T, and `directional.toml` takes read 1 as the converted read. So for a
  library with `conversion_r1: GA`, hich passes read 2 first (TAPS included).
  The user declares which read is which; hich never swaps on its own
  judgement. Interleaved FASTQ cannot be reordered this way, so interleaved
  input with `conversion_r1: GA` is refused. Otherwise interleaved FASTQ
  is given with `-p`, which makes bwa-mem3 read one file as pairs.
- **TAPS needs no conversion-aware alignment.** It converts only modified C,
  so reads are nearly unconverted and bwa-mem3 places them as they are
  (its `--meth=taps` mode is not used).
  Converted bases near a read's end can make the aligner soft-clip that end,
  which moves the contact position a few bases inward and leaves the clipped
  cytosines uncalled. pairtools reports the same clipped position.
- **Single-end `GA` reads** are reverse-complemented first (`seqtk seq -r`),
  so bwa-mem3 sees `CT` reads. That is allowed only for methylation-only runs.
  A Hi-C co-assay with single-end `GA` reads is refused by the input checks,
  because reversing a read reverses the strand and order of its contacts. No
  such data is known to exist: every published methyl Hi-C protocol is
  paired-end.
- **Read group:** one `@RG` per input file, recording the file name, path and
  sample-sheet row, set by bwa-mem3's `-R`.
- **Memory:** bwa-mem3 holds its index in memory. Its files come to about 3.5
  bytes per base, or 7 for the methylation index (19.1 GB for a mouse genome),
  so about 11 and 22 GB for a human genome. minibwa's is about 7 and 13.3 GB.

### BAM and CRAM input

Pre-aligned files, for example Ultima's own alignment of sciMET data, are
used as they are, not realigned. `samtools addreplacerg -m overwrite_all -w`
gives every record one read group for the file, replacing any it already
had, and they join the same pipe at `samtools collate`. A CRAM is decoded
with `--reference <fasta>`: needed when it stores reads as differences from a
reference (which must then be the run's FASTA), ignored when it stores its
sequences or embeds its reference. `hich samplesheet --reference` checks
every file's contigs against the FASTA, by name, length and checksum (`@SQ M5`). `hich cram-reference` rebuilds a
missing FASTA from the CRAMs' `@SQ M5` checksums (EBI registry by default), before the run
and outside it, so no task needs the network. A pre-aligned file may flag split pieces as supplementary
rather than secondary; everything downstream handles both.

### Name grouping

`hich edit`, `alnbase overlap` and `fixmate` need the records grouped by
read name, nothing more.

- **bwa-mem3's output goes on as it is.** bwa-mem3 writes every record of a
  read pair together, in input order. `samtools collate` used to regroup the
  aligner's output, but collate reads all its input before writing anything,
  so the rest of the pipe waited for alignment to end: about 40% of the
  step's time when measured with minibwa, the aligner then (55 s of
  alignment, then 8 s of collate and about 20 s each of `hich edit`, overlap
  and fixmate, per million pairs). Without it they run alongside alignment.
- **`hich edit` and `hich tag` check the grouping** instead of trusting it: they stop if a
  read name comes back after other reads. It remembers only the last 100,000
  finished names, so its memory does not grow with the run; a broken
  grouping would split a read's records across nearby output, which that
  catches. The check costs about 9% of `hich edit`'s time (1.7 s per million
  pairs) and 15 MB.
- **Pre-aligned BAM/CRAM input goes through `samtools collate`,** whatever its
  header says, since its order is unknown. `collate` is cheaper than a full
  `samtools sort -n`. `collate -f` is never used, because it keeps only
  primary alignments and would drop split pieces.

### Conversion check

Mixing up which read carries which conversion is easy, even for experienced
people, and it fails silently: the reads still align, just badly. So hich
measures it on every methylation input before alignment, and either uses
what it measures or checks it against what the user declared
(`conversion_r1`, `conversion_r2`).

For each FASTQ, or for a pre-aligned file's reads restored to sequencing
orientation with `samtools fastq`, it counts bases in the first 100,000 reads
(`bin/conversion_composition.awk`):

- **`CtoT`:** a `CT` read is C-depleted relative to G, a `GA` read
  G-depleted relative to C.
- **`mCtoT`:** TAPS converts too few cytosines to shift the overall
  composition, so the comparison is `TG` against `CA`: a converted CpG reads
  `TG` in a `CT` read and `CA` in a `GA` read, and unconverted DNA has as
  many of each. The `TG` excess counts converted CpGs and the `CG` left
  counts unconverted ones, so `(TG - CA) / (|TG - CA| + CG)` estimates the
  fraction of CpGs converted (`cpg_converted`): about +0.7 for a mammalian
  `CT` read, -0.7 for a `GA` read, near 0 unconverted. At least 0.3 either
  way is called, set a priori for mammals, to be checked on the first TAPS
  data.

Not declared, every read must show a conversion clearly (paired reads, one
of each) and every input file the same one, or the run stops before
alignment. Alignment then waits for every file's check, since the read order
depends on the answer. Declared, a mismatch stops the run before any
alignment unless `--force` is given; an `mCtoT` read that shows neither
conversion (too little CpG methylation to tell) is reported `unclear` and
does not stop it. The measured composition and each
read's verdict are always written to `qc/<input>.conversion_check.tsv`.

### The record hook (`hich edit`)

Different protocols put the cell barcode in different places: the read name, a tag, the
file name. A single-cell run gives hich a Python file, the hook, that says where. Most
hooks are one function:

```python
def barcode(read):
    return read.name.split(":")[0]
```

`hich edit` groups each input file's name-grouped records by read and calls `barcode` once
per read, with the read's name, tags, file name, sample-sheet row and records. It writes
`<library>:<barcode>` to `CB` on every record of the read, or drops the read when the
function returns `None` (counted as `reads_dropped`). A hook file with
`PREFIX_LIBRARY = False` gets its barcodes written unchanged, as the built-in `tag` hook
does, since one BAM can hold several libraries. The settings reference describes
[writing one](config.md#barcodes).

A hook that must do more, such as rewrite a tag, drop a control barcode's records or
change the header, defines `edit` instead, and `hich edit` calls it in place of `barcode`:

```python
# hook.py
from hich.hook import templates

def header(header: dict, ctx) -> dict:
    """Optional. Edit the SAM header once, before any records."""
    return header

def edit(records, ctx):
    """records: an iterator of pysam.AlignedSegment, grouped by read name.
    ctx.path, ctx.filename: the input file this stream came from
    ctx.row:                the file's sample-sheet row
    ctx.count(key, n=1):    add to the hook's statistics
    Yield the records to keep, each with its CB tag."""
    plate = ctx.filename.split("_")[0]         # key info only in the file name
    for tmpl in templates(records):            # one read name at a time
        cell = tmpl[0].query_name.split(":")[-1]
        for r in tmpl:
            r.set_tag("CB", f"{plate}:{cell}")
        yield from tmpl
```

- The hook runs once per input file, so the file's name, path and
  sample-sheet row are plain values on `read` and `ctx`.
- `hich edit` checks that every output record has the barcode tag, and that
  the tag is the same across all records of a template.
- An `edit` hook writes `CB` itself, so the library prefix is its own to add.
- **Without a hook** (bulk data), `hich edit` does not run at all. `hich tag`
  takes its place: one plain loop that writes `CB` as the library name,
  appends the read-name suffix, checks the grouping and writes the same
  counts, in about half the time (11 s per million pairs against 20 s). A
  single-cell run without a hook stops before it starts, since every library
  would be one cell.
- Three hooks are built in, by name: `read_name` (the read name's start
  before the first `:`), `tag` (a `CB` tag already on aligned input) and
  `file` (one cell per input file). They are the files in `hooks/`, one
  `barcode` function each, to copy and edit for any other layout.
- hich sets each input file's read group before the hook runs: bwa-mem3 writes
  it for FASTQ, and `samtools addreplacerg` replaces it for BAM and CRAM.

For bulk data the barcode is the library name. The single-cell barcode is
`<library>:<cell barcode>`, so plates that reuse barcode sequences stay
separate, and replicate libraries are not marked as duplicates of each other.

### Overlap masking

`alnbase overlap --contained flag --split-secondary --keep r1` resolves mate overlap for
paired-end data. It soft-clips one mate's copy of the overlapping bases, and
writes `XL` (fragment length) and a statistics TSV.

The overlap is found with one rule ([decision 0003](decisions/0003-mate-overlap.md)):
take read 2's base nearest its 5′ end that is aligned to the same reference
position as a read 1 base, on the opposite strand; step outward while the two
reads' bases are copies of each other; and clip read 2 from there through its
3′ end. Qualities are not changed.

- `--keep r1` (hich's default) always keeps read 1's copy, so every copy of a
  molecule is resolved the same way, which duplicate marking relies on.
- Soft-clipping 3′ ends leaves every 5′ end where it was, so contacts are
  unaffected.
- A mate that lies entirely inside the other is not dropped or replaced:
  `--contained flag` keeps the record aligned and marks it QC-fail (`0x200`).
  The contact view still sees its true 5′ end, while the methylation view
  leaves it out, since its bases are all duplicated by the other mate.
- `--split-secondary` makes it treat a secondary record that carries an `SA`
  tag as the supplementary it really is: a piece of a split read, which
  bwa-mem3 `--meth` labels secondary, as bwa's `-M` does in pre-aligned input. Without it, an overlap between mates that crosses a
  ligation junction is not resolved and its bases are called from both
  mates. The pieces keep their secondary label in the output.
- It runs before `fixmate`, because it rewrites mate fields that
  `fixmate -m` must then see.
- Single-end data skips it. For Hi-C-only runs it is optional.

## Stage 2: per run, merge and mark duplicates

```
samtools merge -u - prepped_*.bam
  | samtools markdup -c -S --barcode-tag CB -s -f markdup.txt --write-index - run.bam
```

- **This is the one step that sees the whole run.** It streams, and both
  tools use threads.
- **Duplicates are marked, not removed,** and marking is exact for bulk and
  single-cell data alike. `-c` clears any duplicate flags an input BAM
  already carries, so they are decided again for the whole run. `samtools markdup` handles single-end reads
  natively.
- **The barcode reaches duplicate marking through `--barcode-tag CB`**,
  reading the tag `hich edit` or `hich tag` wrote. `fixmate` has no barcode option and needs none: it fixes mate fields
  and adds the mate score within one read pair.
- **`-S`** marks the supplementary records of a duplicate, which is how
  bwa-mem3 labels split pieces without `--meth`; see below for the ones
  labelled secondary.

### Split alignments and duplicates

bwa-mem3 flags the split pieces of a read supplementary (`0x800`), as the SAM
specification has them. With `--meth` (CtoT runs), and in pre-aligned input
made with bwa's `-M`, they are secondary (`0x100`) instead. So:

- **The published `run.bam` keeps the aligner's labels.** For CtoT runs and
  pre-aligned bwa `-M` input, tools that skip secondary records by default (for example
  `samtools mpileup`, or IGV with its secondary filter on) leave split-piece
  bases out when they read it directly.
- **A record is primary** if it is neither secondary nor supplementary.
- **Every record of a duplicate read carries the flag.** `samtools markdup
  -S` marks split pieces too, including those `-M` leaves secondary (checked
  on every test dataset with samtools 1.24: no read's records disagree).
  Methylation therefore filters each hit on its own record's `is_duplicate`.
  Contacts take it from the read's primary record, the same rule as
  single-end MAPQ, which gives the same answer.

## Stage 3: QC and extraction

### Read QC

Read counts come from the hit tables, not from a pass over `run.bam`: alnbase
writes a row for every record, unmapped ones included, so each partition's
hits hold every read of its barcodes. `qc_hits.sql` counts a read pair once,
at its first mate's primary record (single-end: the read's primary record),
by barcode, mapped and duplicate, and the MAPQ of mapped primary records by
library. The library is the barcode up to its first `:`. This needs no new
tool; the cost is that read QC exists only after calling.

### Extraction

Nothing is filtered before extraction. One `alnbase query` run reads the
coordinate-sorted `run.bam` and writes one set of hit tables for both
modalities, one file per partition:

```
alnbase query --parquet \
    --query-file methylation.toml \           # the chemistry's query file (below)
    --query-file query/extract/pairs.toml \   # first and last aligned base of every record
    --query-file <strand file> \              # chosen from the aligner and chemistry (below)
    -F qname,is_first_in_template,mapq,is_reverse,is_secondary,is_supplementary,\
       is_duplicate,is_qc_fail,CB:Z,XL:i \
    --partition-by CB:Z \                     # single-cell; bulk keeps the default, qname
    --threads T --shards-per-worker S \
    run.bam mm10.aref hits.parquet            # writes hits_<worker>_<shard>.parquet
```

Within one run, alnbase sends every record with the same partition key to
the same file (`src/partition.rs`). Partitioning by the barcode keeps each
cell, and so each read pair, in one file. Bulk runs keep alnbase's default,
the read name, which keeps each read pair in one file. That is all the later
steps need.

alnbase warns that partitioning by a tag can split a read pair across files.
That cannot happen in hich, because `hich edit` stops if the barcode differs
between records of the same read name. A partition can hold no cells at all
when there are fewer cells than partitions; every later step accepts an
empty partition.

The two kinds of hit never mix: each alnbase-agg script selects its own query
names. alnbase has no record filters of its own; the flag bits above are
columns, used by the SQL that follows.

The strand file and the methylation query file depend on how the reads were
aligned and what the chemistry does:

| Data | Strand file | Methylation query file |
|---|---|---|
| `CtoT` | `directional.toml` (from FLAG) | read C at a cytosine = methylated |
| `mCtoT` | `directional.toml` (from FLAG) | read T at a cytosine = methylated (as in the asTair validation `taps.toml`) |
| pre-aligned, directional (for example Ultima sciMET) | `directional.toml` | by chemistry, as above |
| Hi-C only | `unconverted.toml` | none |

`directional.toml` assumes a directional library whose FLAG follows the SAM
specification. For a pre-aligned file that is confirmed in practice by the
conversion filter's CH level: a wrong strand rule makes nearly every CH call
look methylated.

The query file always includes the CH queries when the conversion filter is
on, even if only CG is written to the outputs, because the filter is
computed from CH calls.

### Contact extraction

`contacts.sql` is an alnbase-agg script, run once per partition. It builds one
row per contact from the alignment-end hits, then flips and sorts the rows
as alnbase-agg's `formats/pairs.sql` does (side 1 first by contig order in
the reference index, then position; rows sorted by chrom1, chrom2, pos1,
pos2), and writes `pairs_k.parquet`. The rule depends only on the
endedness, which is set once per run:

| Endedness | Rule | alnbase-agg view |
|---|---|---|
| Paired-end | One contact per read pair: each mate's **primary** alignment (not secondary, not supplementary). Its position is the alignment's 5′ end; a mate with MAPQ below `min_mapq` is `M`, and an unmapped mate is `N`. | `lib/hic_pairs.sql`, given only primary records (`contacts.sql`) |
| Single-end | One contact per pair of **consecutive** alignments along the read, ordered from the read's 5′ end. Every alignment of a read is judged by the MAPQ of the read's **primary** alignment: all are `U` if it reaches `min_mapq`, all `M` if not. A read with one alignment gives one contact against an empty side (`UN`). | `lib/hic_pairs.sql` with `single_end = true`; `contacts.sql` gives every record its read's primary MAPQ |

Why this rule:

- **Paired-end, primary-only.** The aligner's `-5` makes the primary alignment the
  5′-most piece of a split read, so this equals pairtools' default
  `--walks-policy 5unique` in pair positions. An earlier synthetic comparison
  found them identical except for 5′ tails of about 21–27 bp. Nothing inside
  a read is used. Junctions observed inside a read are not counted twice,
  and mates that overlap or read through each other cannot double-count a
  junction, because each read pair gives exactly one contact. No overlap
  de-duplication or walk logic is needed. Using the primary's own MAPQ also
  means no MAPQ rescue is needed.
- **Single-end, consecutive.** With no mate, there is nothing to
  double-count, and each consecutive pair of alignments is one ligation
  junction observed directly. A–C in a read A|B|C is never reported, because
  nobody observed that junction.
- **Single-end MAPQ from the primary.** Aligners often give the split pieces of a
  chimeric read a low MAPQ even when the read's primary alignment is
  confident, and judging each piece on its own would discard most junctions
  that long reads observe. So a read is trusted or not as a whole, by its
  primary. This is a deliberate approximation: a short piece that maps
  equally well elsewhere is trusted if its read's primary is confident.
  Methylation calls are not affected. They always use each record's own
  MAPQ, because a call's position is only as reliable as the alignment it
  sits on.
- **Artifacts are left mostly to the distance filter.** Unligated fragments
  and fragments read from both ends show up as short inward pairs, and
  self-circles as short outward pairs. The per-orientation cis distance
  filter removes them in both layouts. For restriction digests, the
  same-fragment filter also removes pairs with both sides on one fragment.

The two layouts count different things. Paired-end gives one contact per
molecule, its two sequenced ends. Single-end gives one per observed
junction. For a molecule A–B–C, paired-end reads A|B and C report A–C,
while a single-end read A|B|C reports A–B and B–C. With short paired-end
reads most molecules have one junction and the two agree.

Each contact keeps `readID`, both sides' chrom, position, strand and MAPQ
(for single-end data, the MAPQ the side was judged by: the read's primary),
`pair_type`, `dup` (from the records it was built from), `barcode`, and,
for single-end data, the walk index and `gap_bp` (read bases between the two
alignments).

### Coordinates

Everything hich writes with a position is 1-based: the pairs parquet, the
QC tables, and the filter inputs users write (for example a chromosome
region list). The exceptions are files whose own format fixes the
convention. `.pairs` is 1-based anyway. bedGraph is BED, so 0-based and
half-open by definition, and alnbase-agg's format writers handle it. The
raw alnbase hit tables are alnbase's own output and stay as alnbase writes
them: 0-based, with `coordinate_base = 0` recorded in each file's footer.
Every alnbase-agg script reads that value and converts.

## Stage 4: modality QC and aggregation

Modality QC and the modality filters with aggregation read the same parquet
files and run in parallel. QC describes the unfiltered data; the
aggregations use the filtered data.

### Filters

Each modality's filters are one SQL file that marks every unit kept or
not: `contacts_selected.sql` per contact (`pairs_judged`), `meth_common.sql`
per call (`calls_judged`, then `failed_reads` for the conversion filter). A
unit is kept if it passes every filter. The outputs read the kept units,
and `filtered.tsv` counts kept and not kept, so the two cannot disagree.
Which filter removed a unit is not recorded. Thresholds come in as DuckDB
variables; an unset one takes its default.

| Contacts (per pair) | Methylation (per call) |
|---|---|
| both sides unique (`UU`) | the record is not a duplicate |
| not a duplicate | the record is not QC-failed (a mate inside the other) |
| MAPQ: `least(mapq1, mapq2)` | MAPQ: the record's own |
| a short piece (a side aligned over fewer than `short_piece_length` read bases) needs `short_piece_min_mapq` | |
| cis distance, per orientation | base quality |
| not on one restriction fragment (cis, with a digest) | outside the trimmed bases of its mate |
| both sides on selected contigs | on a selected contig |
| both sides outside the mask | outside the mask |
| | not on a cut site's fill-in bases, `[cut, cut + fill)` (with a digest) |
| | conversion: the read has fewer than `min_ch_calls` CH calls that pass the filters above, or at most `max_ch_fraction` of them are methylated |

**The chromosome selection** (`chromosomes`, a list of contigs to
keep; unset keeps all) applies to both modalities; `mask.sql` defines it
beside the mask.

**Restriction fragments** (`contacts_enzymes`) are a reference file,
`<fasta>.<enzymes>.digest.parquet` (enzymes sorted and joined by `_`),
found beside the FASTA or in the reference cache, or built once by the
`DIGEST` process: `cooler digest` once per enzyme, each fragment tagged with
the enzyme's fill-in length (its 5' overhang, from Biopython), then
`fragment_bins.sql`, which lists the fragment starts of every 1 kb bin and
the last start before it, and the cut sites within 50 bp of the bin with
their fill-in lengths. `contacts_selected.sql` only reads that table, so a
side's fragment is an equality join and a search of a few starts (6 s and
1.3 GB for 50M pairs; a DuckDB ASOF join took 40 s and 6 GB). Digesting hg38
takes about 65 s on one thread, and every per-partition filter task used to
rebuild the binned table (about 5 s each). cooler puts
each start 2 bp after the true cut, which does not matter for fragments; the
cut sites are the starts minus 2.

**Fill-in bases.** A fill-in before ligation synthesizes each cut site's 5'
overhang, `[cut, cut + fill)` in the reference, on the top strand of the
fragment left of the cut and the bottom strand of the one right of it. Since
a junction duplicates the site, either copy may be read, so `meth_common.sql`
drops calls on those bases on both strands, looking them up in the bin's cut
list. `methylation_fill_in` replaces every site's fill length. The rule is by
reference position, so uncut sites lose their calls there too; finding the
junction in each read would keep them, but alnbase does not report a
record's aligned query span, and the junction sequence is changed by
conversion.

**The region mask** (`mask`) is one BED file of regions to remove from both
modalities, such as a blacklist. `mask.sql` lists each interval under every
1 Mb bin it touches, so a lookup is a join on contig and bin and a range
check. **Regions** (`regions`), the only regions to keep, are the same thing
turned around: `regions_mask.sql` adds everything outside them to the mask
once per run, so no filter reads them.

**A run's own contact rule** (`contacts_filter`) is an SQL file read after
`contacts_selected.sql`, which redefines `pairs_judged` from hich's verdict
(`pairs_judged_hich`). alnbase-agg finds it on its include path (`-I`), where
each task stages the run's file, or `assets/contacts_filter.sql`, which
changes nothing.

**Cells** are chosen from the QC tables, not from the units: see
[Cells](#cells-and-output-selections). A barcode that is not a cell loses
everything it kept, and `filtered.tsv` counts it as not kept.

Planned, not built: the same for methylation, a user `.sql` file that redefines
`resolved`.
Matrices hold `UU` pairs only, and duplicates are always removed.

### Aggregation

| Output | Mode | Built by |
|---|---|---|
| `.cool` → `.mcool` | bulk; single-cell pseudobulk | alnbase-agg `formats/pairs.sql` over all partitions' filtered pairs → a 4DN `.pairs` file → `hictk load` → `hictk zoomify` → `hictk balance scale --mode cis` |
| `.hic` | bulk; single-cell pseudobulk | `hictk convert` from the balanced `.mcool`, which copies the weights |
| `.scool` | single-cell | alnbase-agg `formats/scool.sql` and `formats/scool.py`, one `.scool` per partition, then `alnbase-agg merge-scool` |
| bedGraph | bulk; single-cell pseudobulk | `meth_bedgraph.sql`, which reads alnbase-agg's `formats/bedgraph.sql` |
| Amethyst H5 + cellInfo | single-cell | `meth_amethyst.sql` and `meth_cellinfo.sql`, which read `formats/amethyst_h5.sql` and `formats/cellinfo.sql` |

The bulk outputs hold the barcodes in `qc/cells.tsv`: every library in a bulk
run, and in a single-cell run its cells, a pseudobulk written beside the
per-cell files unless `pseudobulk: false`.

All matrices store raw counts. Bulk `.mcool` and `.hic` also store SCALE
normalisation weights (`normalization`, default `[SCALE]`), computed
by `hictk balance` with `--mode cis`. That gives per-chromosome weights named
`SCALE`, the name Juicebox and most readers expect; hictk's default
genome-wide mode names them `GW_SCALE` instead. `.scool` is not normalised.

Each final file records the hich version and the settings that shaped it
(`bin/record_settings.py`; where, in [Outputs](outputs.md#what-each-final-file-records)).
Only the settings that shape a file are in its record, so a change to another
setting does not rerun the task that writes it. `.hic` has no place for a record.

Resolutions follow the 1–2–5 series. Bulk `.mcool` and `.hic` run from 1 kb
to 5 Mb. `.scool` is coarser, 50 kb to 1 Mb, with one file per resolution,
because single cells have few contacts per bin. Methylation outputs contain
only the contexts in `methylation_contexts`, CG by default.

### Cells and output selections

Every barcode is called and stored, and every barcode appears in the QC
tables. Cells are chosen afterwards, from `qc/summary.tsv`, and only the
per-cell outputs (`.scool`, Amethyst H5 and cellInfo) are restricted to them:

- **Why so late.** Calling and aggregation cost scales with reads, not
  barcodes. Failing barcodes are numerous but hold few reads, so dropping
  them early would save little work.
- **The rule.** A barcode is a cell if its non-duplicate mapped read pairs
  (reads, single-end) reach `cells_min_reads`, and it passes each other
  threshold that is set: `min_contacts` (UU contacts that are not
  duplicates), `min_cg_calls`, `max_ch_level` (the fraction of CH calls
  that are methylated), and, with `cells_barcodes`, it is on that list. All
  are measured before any filter. `qc_summary.sql` applies them and writes
  `qc/cells.tsv`.
- **A fixed default.** `cells_min_reads` is 10,000 unless set. It is a
  starting point, not a fit to the run: check it against `qc/summary.tsv`
  and resume with another value if the cells and the background are not
  separated there.
- **Bulk.** Each library is its one barcode, and is a cell.

### Stored tables

The per-partition hit and pairs tables are kept in the output
directory, so filters can be changed and outputs rebuilt without re-calling.
Nothing in a run needs them after its final files are written. Users who
will not re-filter delete them once the run is complete; hich never deletes
them itself.

Each cell is in one partition, so each partition's `.scool` holds whole cells, and
`merge-scool` only copies cells into one file. Its bin table is stored once,
as cooler itself writes it. The output is checked by opening cells with
`cooler` and `hictk`.

## QC tables

Every QC table is a tidy, tab-separated file with a header: one observation
per row, one variable per column, ending in `count`. Every table has a
`library` column, and those counted per barcode a `barcode` column too; a
bulk run's barcode is its library, so bulk and single-cell runs have the
same tables. Each partition writes counts (`qc_hits.sql`, `qc_pairs.sql`,
`filtered_*.sql`); `qc_sum.sql` sums them, and `qc_summary.sql` derives the
rates.

| Table | Grain (columns before `count`) | Backs |
|---|---|---|
| `reads.tsv` | library, barcode, mapped, duplicate (read pairs) | `cells_min_reads` |
| `mapq.tsv` | library, MAPQ (mapped primary records) | `min_mapq` |
| `contact_types.tsv` | library, barcode, pair type, duplicate | pair types |
| `contact_cis.tsv` | library, barcode, duplicate, class (trans; cis <1, 1-10, 10-20, >=20 kb) | |
| `contact_distance.tsv` | library, orientation, distance (0.1 log10 bins), duplicate | `cis_min_distance`; P(s) |
| `contact_chroms.tsv` | library, chrom1, chrom2, duplicate | |
| `meth_calls.tsv` | library, barcode, context, methylated | |
| `mbias.tsv` | library, mate, offset from the 5′ end, context, methylated | trimming |
| `conversion.tsv` | library, CH calls, CH methylated (per read, capped at 30) | `methylation_max_ch_fraction` |
| `meth_cut_distance.tsv` | library, context, distance from the nearest cut site (-50 to 50; 0 is the first base after the cut), methylated | `methylation_fill_in` |
| `filtered.tsv` | library, barcode, modality, context, kept | every filter |
| `summary.tsv` | one wide row per barcode: read pairs, mapped, duplicates, non-duplicate mapped; contacts, cis and >=20 kb cis fractions; CG and CH calls and levels; library size and the unique pairs at 2 and 10 times the depth; `is_cell` | cells; depth |
| `cells.tsv` | library, barcode of every cell | per-cell outputs |

Library complexity is per barcode, by the Lander-Waterman model that Picard
and samtools markdup use: the mapped and non-duplicate mapped read pairs give
the number of distinct molecules C, from unique = C (1 - e^(-mapped/C)), and
the same curve gives the unique pairs at 2 and 10 times the depth. It assumes
every molecule equally likely to be read, so it overestimates what deeper
sequencing gains when PCR favours some molecules; preseq's extrapolation from
the duplicate-count histogram would not, and is not built.

Contact tables count UU contacts, except `contact_types`. Everything is
counted before any filter, except `filtered.tsv`, which counts what the
outputs hold (kept) and the rest. The per-input-file statistics stay as
they are (`*.hook.tsv`, `*.overlap.tsv`, `*.conversion_check.tsv`,
`markdup.txt`).

## Code principles

The code must be easy to read and check. The main way to achieve that is to
write as little of it as possible.

- **Use an existing tool first.** Before writing anything, check samtools,
  hictk, alnbase, alnbase-agg and DuckDB. New code is justified
  only when no tool does the job, or when using one would need more code
  than replacing it.
- **Prefer SQL files to Python.** A filter or a QC table is a `.sql` file run
  by the `duckdb` CLI (or by `alnbase-agg run`). The file is the whole
  definition, readable on its own. No code assembles SQL from strings.
  Parameters are DuckDB variables, set on the command line.
- **Commands are visible in Nextflow.** Every tool invocation, with its flags,
  appears in a module's `script:` block. hich's Python never calls other
  command-line tools, and there are no wrapper scripts between Nextflow and a
  tool.
- **Python tools are small and flat.** One file per tool. Each is a single
  streaming loop with plain functions. There are no classes unless a library
  requires them, no plugin registries, no configuration languages and no
  engine. Arguments use `argparse` from the standard library.
- **Few dependencies.** The Python tools need only `pysam`. `cooler` is
  used in tests and, for restriction digests, by `cooler digest`. The TileDB, loky, polars, click and pyarrow
  dependencies are dropped.
- **Approximations are named.** Where a simple rule replaces an exact one,
  the code comment and this document both say so.

### What hich adds

Python tools (package `hich`, one file each):

| Tool | Job | Stage | Why no existing tool |
|---|---|---|---|
| `hich edit` | runs the user hook on an input file's record stream | 1 | the hook is user code by definition |
| `hich tag` | without a hook: the library as the barcode, the read-name suffix | 1 | the no-hook case of the same step, without the hook machinery |

SQL files (directory `sql/`, run by `duckdb` or `alnbase-agg`):

| File | Job | Stage |
|---|---|---|
| `contacts.sql` | alnbase-agg script: hits → contacts by the endedness's rule → flipped, sorted `pairs_k.parquet` | 4 |
| `contacts_selected.sql` | contact filters: whether each pair is kept, and the kept ones for the matrices | 4 |
| `contacts_pairs.sql`, `contacts_scool.sql` | `.pairs` (bulk) and `.scool` (single-cell, cells only) | 4 |
| `meth_common.sql` | methylation filters: whether each call is kept, failed reads, then sites | 4 |
| `meth_bedgraph.sql`, `meth_amethyst.sql`, `meth_cellinfo.sql` | bedGraph (bulk); Amethyst H5 and cellInfo (cells only) | 4 |
| `mask.sql` | the region mask | 4 |
| `qc_hits.sql`, `qc_pairs.sql` | QC counts per partition, unfiltered | 4 |
| `filtered_meth.sql`, `filtered_pairs.sql` | kept and not kept per partition | 4 |
| `qc_sum.sql`, `qc_summary.sql` | sum the partitions; summary, cells and kept counts | end |

Turning alnbase hits into contacts is alnbase-agg's job: `lib/hic_pairs.sql`
(both layouts), the `.pairs` and `.scool` formats and `merge-scool` are there.
hich's `contacts.sql` only chooses the records and MAPQ each endedness uses.

The per-file statistics need no parser: `hich edit` and `hich tag` write tidy TSV
directly, and alnbase overlap's statistics are already tidy.

Everything else is an existing tool:

| Job | Tool |
|---|---|
| Alignment | bwa-mem3, or minibwa with `aligner: minibwa` |
| Grouping, merging, sorting, duplicate marking | samtools |
| Mate overlap, methylation calling, alignment ends for contacts | alnbase |
| Methylation aggregation and its filter library; contacts, `.pairs` and `.scool` | alnbase-agg |
| Filters, QC | DuckDB |
| `.cool`, `.mcool`, `.hic` | hictk |
| Parameter and sample-sheet validation | the typed `params` block in `main.nf` (names, types, defaults, required, files exist); allowed values in `main.nf`; the sample sheet in `workflows/inputs.nf` |
| Provenance (parameters, resources) | each final file's record and `qc/run_settings.json`; Nextflow's own reports |

## Nextflow layout

```
main.nf                      params block (every setting, typed and documented); entry workflow:
                             validate → prepare → extract → QC → final files; output block (what is published where)
workflows/inputs.nf          setting and sample-sheet checks the params block cannot express
modules/local/types.nf       record types shared across processes: Sample, Partition
modules/local/<process>/     one typed process per module, with a record type for exactly the
                             settings it takes; the tool's command is in its script: block
sql/                         the SQL files listed above
src/hich/                    edit.py, qc_bam.py, hook.py (`templates()` and `ctx`)
hooks/                       built-in hooks: barcode from read name, from a tag, from the file
```

Stage 1 runs one task per input file. After `alnbase query`, every channel
element is one partition file, and per-partition tasks run independently.
The matrix, `.scool` merge, Amethyst and QC-combine processes collect across
partitions.

The pipeline uses Nextflow's static typing (`nextflow.enable.types`, Nextflow 26.10 or
later): every process input and output, every setting and every record has a declared
type. `nextflow lint` and the VS Code extension check them before a run, so a misspelled
setting, a settings field a module does not declare, or arguments passed in the wrong
order are reported in the editor rather than as a failed task. Each module declares its
settings as a record type (`PrepFileSettings`, `FilteredSettings`, …), which makes the
rule below, that a process receives only the settings it uses, part of its signature.
Published files are declared in `main.nf`'s `output` block, not by `publishDir`.

### Stopping and resuming

Nextflow cannot pause a run for input, so decisions that need the run's own
QC are made between runs: the run stops, the user edits the params file,
and `nextflow run … -resume` continues. Nextflow reuses every finished task
whose inputs are unchanged.

- **Stop point.** `stop_after_qc` stops after calling, contact
  extraction and all QC, before any final file. Every decision known so far
  acts only on final outputs (the cells on `.scool` and Amethyst H5, filter
  values on aggregation). Read QC comes from the hit tables, so there is no
  earlier stop point.
- **Settings reach only the processes that use them.** This is what keeps
  resuming cheap, and it is a rule for every module. A process receives the
  values it needs as inputs, never the whole params file. Otherwise
  changing a filter value would invalidate the alignment cache and rerun
  everything.
- **`-resume` needs Nextflow's work directory.** Once it is cleaned, a
  rerun starts over.

## Risks to check early

- **Overlap promotion before markdup.** When `alnbase overlap` drops a
  primary alignment that lies entirely inside the overlap, it promotes the
  read's supplementary alignment to primary. That moves the read's 5′
  position, which markdup keys on. hich's `--keep r1` resolves every copy of
  a molecule the same way, and `--contained flag` avoids the promotion for
  mates lying entirely inside the other. To test: markdup calls and
  contacts with and without overlap.
- **Throughput at full depth.** Measured on 1M and 5M read pairs of a bulk
  HindIII library on 8 CPUs (`hich_planning/pipeline_comparison`), per
  million read pairs: alignment and preparation 53 s, HICTK 25 s, CONTACTS
  (`hic_pairs.sql`) 18 s, merge and markdup 10 s; about 9 h for 338M pairs.
  Still to check: memory and spilling at full depth, where sorts and DuckDB
  steps can grow faster than linearly.

## Not hich's responsibility

- **Which contigs are in the reference.** Alt, random and unplaced contigs
  are the user's choice. `chromosomes` can leave them out of the
  final files.
- **Trimming.** hich does no adapter or quality trimming. Read-end bias in
  methylation calls is handled by the read-end trim filter.
- **SNPs at CpGs.** A C→T SNP at a CpG looks like methylation under TAPS,
  and like no methylation under bisulfite. hich does not mask SNPs. It
  matters little for the data hich currently targets.

## Open questions

- **Amethyst `c` and `t` under TAPS:** alnbase-agg currently writes them by
  meaning (`c` = methylated count, `t` = the rest) for every chemistry. Keep
  that, or record observed bases? To be confirmed with collaborators.
- **TAPS conversion-check threshold:** 0.3 set a priori; to be checked on the first TAPS data.
