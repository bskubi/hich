# hich architecture

This document records the design of the redesigned hich pipeline: what it does,
where each step runs, and why. It describes the intended design. The current
code (the TileDB engine and the Python-configured statistics) is what this
design replaces; see [Changes from the current implementation](#changes-from-the-current-implementation).
The tools hich itself will implement, and where each one lives, are listed in
[`tools.md`](tools.md).

The figures are standalone SVG files in [`figures/`](figures/), built by
[`figures/make_figures.py`](figures/make_figures.py). The same files go into the
paper. They are 183 mm wide (double column), keep their text as editable
Arial/Helvetica, and use fixed Okabe-Ito colours so print and screen match.
To regenerate them, and optionally write PDFs through Inkscape:

```bash
python docs/figures/make_figures.py          # SVG
python docs/figures/make_figures.py --pdf    # SVG + PDF
```

## Scope

hich takes Hi-C and DNA methylation reads, and co-assays of the two (such as
snm3C-seq and methyl-HiC), from bulk or single-cell libraries, as far as contact
matrices, methylation matrices and QC tables. Digests may use one restriction
enzyme, several, or a nuclease. Multi-way ligation methods such as SPRITE are
out of scope, and so is feature calling (compartments, TADs, loops, DMRs).

## Decisions at a glance

| Decision | Choice | Why |
|---|---|---|
| Unit of a run | one condition per pipeline run; several sequencing runs merge into a group | running conditions in parallel inside one run added complexity without a benefit that separate runs lack |
| Methylation caller | alnbase | its calling rules live in a query file that travels with the output, and it writes its own hits parquet |
| Duplicates | one `samtools markdup` pass, per barcode, shared by both modalities | a co-assay must agree on which molecules are duplicates |
| Mate overlap | `alnbase overlap`, on the methylation branch only | it clips and promotes alignments, which pairtools must not see |
| Barcode | a declarative key; no key means the group name | one code path for bulk and single-cell |
| Sharding | the BAM is split once into N shards by `crc32(key) mod N` (key = barcode, or read name for bulk); shard k is parsed and called on its own, giving `pairs_k` and `hits_k` | pairs and hits are sharded identically by construction; the previous parallel pairtools parse was slow and dropped pairs |
| Pairs storage | one parquet file per BAM shard, with a run manifest; every pair kept, with flags | no re-routing after parsing; filters are queries |
| Matrices | `hich pairs matrix`: DuckDB pixels per shard, summed across shards → cooler (`.cool`, `.scool`, `.mcool`) and hictk (`.hic`) | shards are only combined at the end; the filter set is recorded in every matrix |
| QC | a fixed set of tidy tables of additive counts, computed per shard and summed | users want stable columns; anything else is SQL over the parquet |

## Pipeline

![Pipeline overview](figures/fig1_overview.svg)

**Figure 1. Pipeline overview.** Each sequencing run is aligned on its own
(bwa-mem2 `-SP5M` for Hi-C, bwameth for methylation and co-assay) and the runs
of a group are concatenated. Each record gets a barcode tag. Duplicate marking
happens once, before the branches split, so both modalities use the same
duplicate call. The BAM is then split into N shards, and every step down to the
parquet stores runs once per shard. The Hi-C branch parses each shard into one
pairs file. The methylation branch resolves mate overlap, filters and calls
with alnbase, writing one set of hits files per shard. Shards are combined only
when matrices, alnbase-agg output and QC tables are built.

Two orderings in Figure 1 are deliberate:

- **Overlap comes after markdup and only on the methylation branch.**
  `alnbase overlap` needs input grouped by read name, and it clips alignments,
  drops supplementaries and promotes them to primary. pairtools must parse the
  alignments as the aligner wrote them.
- **The methylation `samtools view` filter comes after overlap.** If the filter
  ran first, it could drop one mate of a template (on MAPQ, say). The survivor
  would then pass through overlap unresolved, and its overlap would be counted
  twice.

The sort order is `fixmate -m` → coordinate `sort` → `markdup` → `collate`.
Aligner output is already grouped by read name, so fixmate can read it directly
and the name sort before fixmate in the current `dedup.py` is not needed.

`alnbase-agg` (Amethyst H5 and cellInfo output) is still in development.

## Inputs and the barcode key

![Inputs and the barcode key](figures/fig2_barcode_key.svg)

**Figure 2. Inputs and the barcode key.** (a) The sample sheet has one row per
input file. Rows that share a `group` are merged into one stream. (b) A
declarative key says where each record's barcode comes from: read tags, a
pattern on the read name, or a sample-sheet column (for protocols with one cell
per file). With no key, the barcode is the group name, and the data is bulk.
The key syntax shown is illustrative.

The barcode is the unit kept separate through duplicate marking, QC and
sharding. It is named `barcode` rather than `cell` because it can equally be a
multiplexed sample, a nuclei pool, or a whole bulk library. Outputs whose own
specifications say "cell" keep that name: `.scool` cell names and the Amethyst
cellInfo `cell` column are mapped from `barcode` on export.

The key is declarative rather than Python so that a run's configuration is data
that can be checked and recorded. This replaces the `edit_sam.py` configs.

## Parallelism

![Where the BAM is split](figures/fig3_parallelism.svg)

**Figure 3. Where the BAM is split, and why that is exact.**
(a) Single-cell data is split by `crc32(barcode) mod N` in the tagging pass,
before markdup. Each barcode lands in exactly one shard, so every step is exact
within its shard, and shard k of the BAM becomes shard k of both the pairs and
the hits store. (b) Bulk data has one barcode, so markdup runs as one stream.
The stream is split by `crc32(qname) mod N` only afterwards: duplicates have
different read names, but parsing and calling look at one read group at a time.
(c) Two splits that give wrong answers: splitting by read name before markdup,
and splitting at byte offsets, which the previous engine did.

The previous engine cut `samtools view` output into 512 MB byte chunks at line
boundaries, so a read group could land in two chunks. Each worker then ran
`pairtools parse2` on its chunk, and the engine dropped the first and last row
of every batch (`df[1:-1]`). That discarded valid pairs without reliably
removing the broken ones. It was also slow because of the volume of data it
moved: BAM was decoded to SAM text, copied into worker processes, parsed again
by pysam, turned into pairs text, copied back, and parsed by polars. After
that, one parent thread did validation, statistics and the TileDB write.

In the new design the BAM is split once, and that split is the only sharding in
the pipeline. Each shard is an ordinary name-grouped BAM, and pairtools,
`hich pairs to-parquet`, `alnbase overlap` and `alnbase query` each run once
per shard, in parallel. Nothing is re-routed after parsing or calling, so the
pairs and hits stores are sharded identically by construction, whichever key
was used.

The split rule is one function in hich, `crc32(key) mod N`, with the key being
the barcode for single-cell data and the read name for bulk. `crc32` is used rather than Python's `hash()`, which
is randomised per process. For bulk data, markdup is the one serial stage. The
only exact way to split it would be by the unordered chromosome pair of the two
mates, which is not worth the complexity for now.

The post-markdup pass also copies flag `0x400` into the `ZD` tag, because
pairtools cannot emit SAM flags as a pairs column.

## Pairs storage and matrices

![Pairs storage and the matrix builder](figures/fig4_pairs_storage.svg)

**Figure 4. Pairs storage and the matrix builder.** (a) Each BAM shard is
parsed into one pairs file and called into one hits file, so a shard holds the
same barcodes (or, for bulk, the same read names) in all three. A run manifest,
written last, lists each shard's files and records the run's settings.
(b) Every parsed pair is stored, including duplicates and pairs that fail a
filter, with the flags needed to filter later. (c) `hich pairs matrix` applies a
named filter set in DuckDB, one job per shard in parallel, and builds pixel
tables. For `.cool`, the shards' pixels are summed. For `.scool`, each
barcode's pixels come from its one shard. cooler writes `.cool` and `.scool`
directly from pixel tables, `cooler zoomify --balance` builds `.mcool`, and
`hictk convert` builds `.hic`.

Pairs and hits are sharded, described and read the same way:

- **Sharding follows the BAM split.** For single-cell data a subset of barcodes
  is a read of a few files. The matrix builder, alnbase-agg and QC work one
  shard at a time with bounded memory, and combine shards only at the end.
  For bulk data a shard is a random 1/N of read groups, so every output reads
  all shards.
- **alnbase runs once per shard** rather than partitioning the output itself.
  alnbase's own `--partition-by` picks a file by its own hash modulo
  `--threads × --shards-per-worker`, which would not match hich's split. Within
  a shard, alnbase still writes one file per thread, partitioned by read name
  (its default, which keeps mates together). All of those files belong to shard
  k, and alnbase's own manifest for the shard is kept.
- **The run manifest** (`shards.manifest.json`) records the run ID, the shard
  key (barcode or read name), N, and for each shard its BAM, pairs file, hits
  files and alnbase manifest. It also records the assembly and chromsizes, the
  coordinate base, the parse settings (walks policy, minimum MAPQ) and the
  barcode key. Its presence means every shard is complete. Readers take the
  file list from the manifest rather than globbing.
- **N is fixed at the split.** Changing it means splitting the BAM again. The
  shard BAMs can be published as a checkpoint, so parsing or calling can be
  re-run without repeating markdup.
- **Keeping every pair** means a filter can change without re-parsing, the same
  reason ultimet's cellInfo lists every barcode. Pairs are small next to
  methylation hits, so the space cost is low.
- **The coordinate base** is written in the footer. alnbase hits are 0-based;
  the `.pairs` format is 1-based. Pick one convention for storage and convert
  only when exporting `.pairs.gz`.

`.pairs.gz` remains available as an export for other tools, but it is not the
primary format.

## Filters

![Filters by stage](figures/fig5_filters.svg)

**Figure 5. Filters by stage.** Duplicates are marked once and shared. Hi-C
filters are applied when a matrix is built, as a query over stored pairs.
Methylation filters are applied by `samtools view` upstream of alnbase and by
the alnbase-agg recipe. Barcode filters only decide which barcodes enter
`.scool` and H5 files; QC tables always list every barcode. `funnel.tsv`
records the count after every step, which is the evidence for keeping or
tuning a filter. The funnel bars are schematic.

Notes on specific filters:

- **Same restriction fragment** is optional and applies to restriction digests
  only. `pairtools restrict` takes a BED of fragments, which can combine the
  sites of several enzymes.
- **M-bias trimming** uses the `off_5p` and `off_3p` columns alnbase already
  writes, so it is a filter on hits rather than a separate trimming step.
- **Calls near ligation junctions** matter only for protocols that fill in
  overhangs with unmethylated dC, which creates false unmethylated calls next
  to the junction. It is optional and should be confirmed per chemistry.
- **The CH conversion ladder** is the tiered read filter in the alnbase-agg
  recipe: the verdict depends on how many CH sites a read covers.

## The per-orientation cis distance filter

![Per-orientation cis distance filter](figures/fig6_orientation.svg)

**Figure 6. The per-orientation cis distance filter.** (a) After `--flip`,
a cis pair has one of four orientations. Inward pairs (`+−`) include unligated
and undigested DNA and dangling ends. Outward pairs (`−+`) include
self-ligated circles. Tandem pairs (`++`, `−−`) arise only from genuine
ligation. (b) Schematic: at short distances artifacts inflate the inward and
outward shares; at long distances all four converge to 0.25. The distance where
each orientation converges is its cutoff. (c) One cutoff per orientation, or a
single value for all four. Syntax and values are illustrative.

This is the main artifact filter because it works the same way for restriction
and nuclease digests; only the distances differ. `contact_distance.tsv`
(orientation × log-binned distance, per barcode) is the data the cutoffs are
read from, so the filter is tied to a QC table rather than a folk constant.

## QC tables

![QC tables](figures/fig7_qc_tables.svg)

**Figure 7. QC tables.** DuckDB reads each shard's pairs and hits parquet, and
the markdup and overlap statistics, and writes counts for a fixed set of tidy
tables keyed by `group` and `barcode`. The shards' counts are then summed. For
bulk data the barcode is the group name, so every table has the same schema.
Column names are proposals.

Because QC is computed per shard, every stored column is an additive count or
histogram bin, so summing shards gives the same result as one pass over
everything. For single-cell data a barcode's counts come from one shard, so the
sum is a concatenation. Ratios and estimates (duplicate rate, cis fraction,
methylation level, library size) are computed after the sum.

| Table | Grain | Used for |
|---|---|---|
| `barcodes.tsv` | one row per barcode | the table users open: depth, duplicates, valid pairs, cis/trans, long-range cis, chrM, CG/CH calls and levels, CG sites covered, conversion failures, overlap rate |
| `funnel.tsv` | one row per barcode and filter step | how much each filter removes |
| `contact_distance.tsv` | barcode × orientation × log2 distance bin | P(s), orientation cutoffs, single-cell cell-cycle measures |
| `mbias.tsv` | group × read × 5′ offset × context | choosing M-bias trims |
| `chrom_counts.tsv` | barcode × chromosome | sex and aneuploidy checks, spike-in conversion |
| `fragment_length.tsv` | group × length | library insert size, from the overlap `XL` tag |

QC is fixed rather than user-defined. The previous `Category` statistics were
flexible, but that flexibility had costs:

- configs were executed Python;
- output columns changed with each config, so downstream code could not rely on
  them;
- statistics ran inside the streaming hot path.

The pairs and hits parquet schemas are documented, so any other statistic is a
SQL query over them. For bulk data, the numbers are worth checking once against
`pairtools stats`.

## Changes from the current implementation

| Current | Redesign |
|---|---|
| TileDB arrays for pairs and methylation | pairs parquet (hich) and hits parquet (alnbase), each with a manifest |
| hich's own methylation extraction | alnbase `overlap` + `query`, alnbase-agg for aggregation |
| `Category` statistics configured in Python | fixed tidy QC tables from one DuckDB pass |
| parallel `pairtools parse2` on byte chunks | the BAM split once into exact shards; pairtools and alnbase each run once per shard |
| `edit_sam.py` configs to build barcodes | declarative barcode key |
| several conditions in one run | one condition per run; runs merge into groups |
| `sort -n` → fixmate → sort → markdup → `sort -n` | fixmate → sort → markdup → collate |

## Open questions

- **Walks policy.** Should stored pairs include walks (`--walks-policy all` in
  `parse2`), or only the 5′-most pair? Keeping walks adds rows linked by
  `readID`, and it is the only way multi-way contacts could be recovered later.
- **Coordinate base for stored pairs.** 0-based to match alnbase, or 1-based to
  match the `.pairs` specification.
- **Barcode tag name.** Which SAM tag carries the barcode. `CB` is the SAM
  specification's cell-identifier tag.
