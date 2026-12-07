# hich internal tools

This document lists the tools hich itself will provide, where each one lives in
the repository, and how it is built. It is the implementation companion to
[`architecture.md`](architecture.md), which explains *why* the pipeline is
shaped this way; the figures there show the data flow referred to here.

Everything below is a proposal. Command names, options and file names are
meant to be argued with before code is written. Where the architecture leaves
a question open (walks policy, coordinate base, barcode tag), this document
uses a placeholder and says so.

## What hich implements, and what it does not

hich writes code only where no existing tool does the job. Alignment,
duplicate marking, pairs parsing, methylation calling and matrix formats are
all delegated.

| Job | Done by | hich's part |
|---|---|---|
| Alignment | bwa-mem2 `-SP5M`, bwameth | Nextflow module only |
| Barcode tagging and the shard split | **`hich bam tag`** | new code |
| Concatenating runs | `samtools cat` | Nextflow module only |
| Duplicate marking | `samtools fixmate -m`, `sort`, `markdup`, `collate` | Nextflow module only |
| Copying the duplicate flag into `ZD`; the bulk split | **`hich bam dupflag`** | new code |
| Pairs parsing | `pairtools parse2` (and `pairtools restrict`) | Nextflow module only |
| Pairs storage | **`hich pairs to-parquet`** | new code |
| Mate overlap, methylation calling | `alnbase overlap`, `samtools view`, `alnbase query` | Nextflow module only |
| Methylation aggregation (H5, cellInfo) | alnbase-agg | Nextflow module only |
| Run manifest | **`hich manifest write`** | new code |
| Contact matrices | **`hich pairs pixels`**, **`hich pairs matrix`** | new code |
| `.mcool`, `.hic` | `cooler zoomify --balance`, `hictk convert` | Nextflow module only |
| QC tables | **`hich qc shard`**, **`hich qc combine`** | new code |
| Orientation cutoffs | **`hich qc cutoffs`** | new code (optional) |
| `.pairs.gz` export | **`hich pairs export`** | new code |
| Input validation | **`hich config check`** | new code; replaces the Groovy checks |

hich adds eleven subcommands in total. Each is a thin command over a library
module, so the logic can be tested without Nextflow and without the CLI.

## Repository layout

```
src/hich/
  cli.py                 click groups: config, bam, pairs, manifest, qc
  shard.py               shard_of(key, n): the one split rule
  config/
    samplesheet.py       sample sheet parsing and checks
    barcode_key.py       parse and apply the declarative barcode key
    settings.py          hich.toml: parse settings, shard count, filter sets
    filters.py           filter set → SQL WHERE clause
  bam/
    tag.py               hich bam tag
    dupflag.py           hich bam dupflag
  pairs/
    schema.py            the pairs parquet schema and footer metadata
    to_parquet.py        hich pairs to-parquet
    pixels.py            hich pairs pixels
    matrix.py            hich pairs matrix
    export.py            hich pairs export
  manifest.py            read, write and check shards.manifest.json
  qc/
    shard.py             hich qc shard
    combine.py           hich qc combine
    cutoffs.py           hich qc cutoffs
    sql/                 one .sql file per QC table, shipped as package data

modules/local/           one Nextflow process per directory (listed below)
workflows/
  hich.nf                top-level workflow: validate → prepare → branches → outputs
  prepare.nf             align, tag, markdup, split
  hic.nf                 parse, pixels, matrices
  methylation.nf         overlap, filter, call, aggregate
  qc.nf                  per-shard counts and the combined tables
tests/
  unit/                  pytest, one file per library module
  synthetic/             small end-to-end dataset with known answers
```

### What is removed

| Removed | Replaced by |
|---|---|
| `src/hich/core/engine.py`, `core/tiledb_utils.py`, `sam_engine.py`, `pysam_utils.py` | one BAM split, then ordinary per-shard processes |
| `src/hich/core/namespace.py` (runs Python config files) | `hich.toml` and the declarative barcode key |
| `src/hich/extract/` | `hich pairs to-parquet` and alnbase |
| `src/hich/export/text.py`, `export/query_engine.py` | `hich pairs export`, DuckDB over the parquet |
| `src/hich/export/hdf5.py` | alnbase-agg |
| `bin/dedup.py`, `bin/edit_sam.py`, the `config_edit_sam.py` files | `hich bam tag`, `hich bam dupflag`, the markdup module |
| the sample checks in `workflows/pipeline.nf` | `hich config check` |
| `modules/local/extract3DPairs`, `extractDNAMethylation`, `mergeDedup` | the modules listed below |

The `old/` directory, the stray result TSVs at the repository root and the
`__pycache__` directories should go in the same change.

### Dependencies

`pyproject.toml` gains `click`, `pysam`, `pyarrow`, `duckdb` and `cooler`, and
drops `tiledb`, `loky` and `polars`. The pipeline image adds `samtools`,
`pairtools`, `hictk` and alnbase. The Python package itself never shells out
to these tools; only Nextflow modules call them.

## Configuration

A run takes two inputs: a sample sheet and a settings file. `hich config check`
reads both and writes one resolved JSON file that every later step reads, so
the pipeline never re-parses user input.

**Sample sheet** (`samples.tsv`), one row per input file:

| Column | Required | Meaning |
|---|---|---|
| `group` | yes | rows sharing a group are merged into one stream |
| `fastq1`, `fastq2` or `bam` | one of | reads to align, or an aligned name-grouped BAM |
| `interleaved` | no | `fastq1` holds both mates |
| any other column | no | available to the barcode key as `sheet:<column>` |

**Settings** (`hich.toml`), one per run:

```toml
assay = "hic+methylation"        # "hic", "methylation" or "hic+methylation"
assembly = "mm10"
chromsizes = "mm10.chrom.sizes"
reference = "mm10.fa"             # index prefix for the aligner

[barcode]
key = ["sheet:cell"]              # [] means bulk: the barcode is the group name
tag = "CB"                        # open question; CB is the SAM spec's cell tag

[shards]
n = 32                            # fixed for the run; changing it re-splits the BAM

[parse]
walks_policy = "5unique"          # open question: "all" keeps walks
coordinate_base = 1               # open question: 0 or 1

[methylation]
view_filter = "-F 0x904 -q 10"    # samtools view, after alnbase overlap
query = "cg_ch.query.toml"        # alnbase query file

[filters.default]                 # a named filter set for hich pairs pixels
pair_type = ["UU", "UR", "RU"]
dup = false
min_mapq = 30
cis_min_distance = { "+-" = 3000, "-+" = 5000, "++" = 0, "--" = 0 }
same_fragment = false             # needs pairtools restrict output
```

Barcode key terms, in order, joined with `_`:

| Term | Value |
|---|---|
| `tag:XX` | the record's `XX` tag |
| `qname:<regex>` | the first capture group of the regex on the read name |
| `sheet:<column>` | that column of the input file's sample-sheet row |

`hich config check` fails early, before any alignment, on: missing files;
fastq and BAM given in one row; a key term naming a missing column; a regex
without a capture group; and an unknown filter-set field. It also records the hich version and a hash of
both input files in the resolved JSON, and the manifest copies that record.

## The split rule: `hich.shard`

```python
def shard_of(key: str, n: int) -> int:
    return zlib.crc32(key.encode()) % n
```

This is the only place the split rule is written. `hich bam tag` calls it with
the barcode, `hich bam dupflag` with the read name. A unit test pins a few
known values so the rule cannot change silently, since a changed rule would
make old shard BAMs disagree with new ones. Shards are numbered from 0 and
named `shard-0000` to `shard-NNNN` in every output.

## BAM tools

Both BAM tools are single record loops over pysam, reading and writing
uncompressed BAM (`-u` on either side) so they sit in pipes without BGZF cost.

### `hich bam tag`

```
hich bam tag --resolved run.json --row <row-id> [--shards N] -o out_prefix  < in.bam
```

- Runs **once per input file**, before concatenation. `sheet:` terms depend on
  which row a record came from, and that is lost after `samtools cat`.
- Computes the barcode from the key and writes it to the barcode tag. With an
  empty key it writes the group name.
- Single-cell (`--shards N`): writes record *r* to `out_prefix.shard-k.bam`
  with `k = shard_of(barcode, N)`. Records of one read name share a barcode,
  so name grouping is preserved in every output.
- Bulk (no `--shards`): writes one output.
- Fails on a record whose barcode cannot be built (a missing tag, a regex that
  does not match) unless `--missing drop` is given. Dropped records are
  counted and written to `out_prefix.tag_stats.json`, which feeds `funnel.tsv`.
- For FASTQ inputs the aligner pipes straight into it, so no untagged BAM is
  written: `bwa-mem2 mem -SP5M … | samtools view -u | hich bam tag …`.

### `hich bam dupflag`

```
hich bam dupflag [--shards N] -o out_prefix  < collated.bam
```

- Runs after `samtools collate`, on output that is grouped by read name.
- Copies flag `0x400` into `ZD:i` (0 or 1), because pairtools cannot emit SAM
  flags as a pairs column.
- Bulk (`--shards N`): splits by `shard_of(qname, N)`. This is where bulk
  data gets its shards.
- Single-cell (no `--shards`): the input is already one shard; it only sets `ZD`.

Throughput matters most for bulk, where this is a serial pass over the whole
library. The loop is small enough to move to a compiled extension if a
profile shows pysam is the bottleneck; measure on `tests/bulk_hic_4DNEXSZZEHXT`
first.

## Pairs tools

### `hich pairs to-parquet`

```
pairtools parse2 -c chromsizes --flip --drop-seq --drop-sam \
    --add-columns mapq,ZD,CB --walks-policy <policy> shard-k.bam \
  | [pairtools restrict -f fragments.bed] \
  | hich pairs to-parquet --resolved run.json --shard k -o pairs.shard-k.parquet
```

- Reads the `.pairs` stream from stdin with a streaming pyarrow CSV reader,
  takes column names from the `#columns:` header line, and writes row groups
  as they fill. Memory is bounded by the row-group size.
- Casts every column to the schema in `hich/pairs/schema.py` and renames
  pairtools' names where the schema differs (`ZD` → `dup` as bool, `CB` →
  `barcode`). It fails on unknown or missing columns rather than guessing.
- Converts coordinates to the stored base if that differs from `.pairs`
  (1-based).
- Writes footer metadata: schema version, coordinate base, assembly,
  chromsizes hash, walks policy, the barcode key, shard index and N, and the
  exact pairtools command line (from the `.pairs` header).
- Stores every pair; it filters nothing.

Rows stay in parse order. Sorting by barcode or position is left out until a
query shows it is needed; DuckDB can sort out of core if it is.

### `hich pairs pixels`

```
hich pairs pixels --manifest shards.manifest.json --shard k \
    --filters default --binsize 10000 [--per-barcode] -o pixels.shard-k.parquet
```

- Loads the named filter set from the settings recorded in the manifest and
  turns it into one SQL `WHERE` clause (`hich/config/filters.py`). The
  orientation cutoff becomes a `CASE strand1 || strand2 WHEN …` expression.
- Runs one DuckDB query over the shard's pairs file: join chromosome offsets
  to get `bin1_id` and `bin2_id`, then `GROUP BY [barcode,] bin1_id, bin2_id`
  and `count(*)`.
- Also writes the number of pairs each filter clause removes, in clause order,
  for `funnel.tsv`.
- Asserts `bin1_id <= bin2_id`, which `--flip` with chromsizes order
  guarantees.

### `hich pairs matrix`

```
hich pairs matrix --manifest shards.manifest.json --pixels 'pixels.shard-*.parquet' \
    --format cool|scool -o out.cool
```

- `.cool`: one DuckDB query sums pixels over all shards, `ORDER BY bin1_id,
  bin2_id`, and streams the result in chunks into `cooler.create_cooler`.
- `.scool`: each barcode's pixels come from one shard, so no sum is needed.
  Pixels are grouped by barcode and passed to `cooler.create_scool`. Cell
  names are `<group>:<barcode>`, since barcodes are only unique within a
  group.
- Writes the filter set's name and definition, the run ID and the hich version
  into the cooler's metadata.
- Builds one resolution. `.mcool` and `.hic` are made from its output by
  separate Nextflow modules.

A shard is identified by `(group, k)`. By default a `.cool` is built per group;
`--merge-groups` sums every group into one matrix.

### `hich pairs export`

```
hich pairs export --manifest shards.manifest.json [--filters default] -o out.pairs.gz
```

Writes a 4DN `.pairs.gz` for tools that need one. It writes the standard
header, converts coordinates to 1-based, and optionally applies a filter set.
Rows are written shard by shard, so the output is not sorted; pipe it through
`pairtools sort` if a tool needs that.

## `hich manifest write`

```
hich manifest write --resolved run.json --shard-outputs outputs.json -o shards.manifest.json
```

- Runs once, after every shard process has finished, as the last step before
  the outputs that read all shards.
- Checks that every listed file exists and that the pairs footers agree with
  each other and with the resolved settings (same N, key, base and assembly).
- Writes to a temporary name and renames it, so a present manifest always
  means a complete run.

`hich/manifest.py` also provides the reader that every other tool uses.
It returns the shard list; nothing downstream globs for files.

```json
{
  "run_id": "…",
  "hich_version": "…",
  "shard_key": "barcode",
  "shard_rule": "crc32 mod n",
  "n": 32,
  "assembly": "mm10",
  "chromsizes": {"path": "…", "sha256": "…"},
  "coordinate_base": 1,
  "parse": {"walks_policy": "5unique"},
  "barcode": {"key": ["sheet:cell"], "tag": "CB"},
  "settings": {"…": "the resolved hich.toml"},
  "shards": [
    {"group": "G1", "index": 0,
     "bam": "…", "markdup_stats": "…",
     "pairs": "…", "hits": ["…"], "alnbase_manifest": "…"}
  ]
}
```

## QC tools

### `hich qc shard`

```
hich qc shard --manifest shards.manifest.json --shard k -o qc.shard-k/
```

- Runs each SQL file in `hich/qc/sql/` against the shard's pairs and hits
  parquet in DuckDB, and parses the markdup and tag statistics JSON.
- Writes one parquet file per table containing **only additive columns**:
  counts and histogram bins. A ratio is never stored at this stage.
- For bulk data the markdup statistics belong to the whole group, not a
  shard. The markdup module writes them once, and `qc combine` reads them
  directly.

### `hich qc combine`

```
hich qc combine --manifest shards.manifest.json --shards 'qc.shard-*/' -o qc/
```

- Sums each table over shards grouped by its key columns, then computes the
  derived columns (duplicate rate, cis fraction, methylation levels,
  estimated library size) and writes the TSVs listed in
  [`architecture.md`](architecture.md#qc-tables).
- Adds the funnel rows from the tag statistics, the markdup statistics and the
  per-clause counts written by `hich pairs pixels`.

A test checks the additivity rule: for the synthetic dataset, `qc combine` over
N shards must give the same tables as over one shard.

### `hich qc cutoffs`

```
hich qc cutoffs qc/contact_distance.tsv [--tolerance 0.02] > cutoffs.toml
```

Optional. For each orientation it finds the smallest distance bin beyond which
that orientation's share stays within the tolerance of 0.25, and prints a
`cis_min_distance` table to paste into `hich.toml`. It pools barcodes by
default, because single cells have too few pairs per bin.

## Nextflow modules

Each module is one process in `modules/local/<name>/main.nf`. "Per" says what
one task handles.

| Module | Per | Runs | Output |
|---|---|---|---|
| `CONFIG_CHECK` | run | `hich config check` | `run.json` |
| `ALIGN_TAG` | input file | bwa-mem2 or bwameth → `hich bam tag` | 1 BAM, or N shard BAMs |
| `TAG` | input BAM | `hich bam tag` | 1 BAM, or N shard BAMs |
| `MARKDUP` | single-cell: (group, shard); bulk: group | `samtools cat` → `fixmate -m` → `sort` → `markdup` → `collate` → `hich bam dupflag` | shard BAMs, markdup JSON |
| `PARSE_PAIRS` | shard | `pairtools parse2` → [`restrict`] → `hich pairs to-parquet` | pairs parquet |
| `CALL_METHYLATION` | shard | `alnbase overlap` → `samtools view` → `alnbase query` | hits parquet, alnbase manifest |
| `MANIFEST` | run | `hich manifest write` | `shards.manifest.json` |
| `PIXELS` | shard × filter set | `hich pairs pixels` | pixels parquet |
| `MATRIX` | group × filter set × format | `hich pairs matrix` | `.cool` or `.scool` |
| `ZOOMIFY` | `.cool` | `cooler zoomify --balance` | `.mcool` |
| `TO_HIC` | `.mcool` | `hictk convert` | `.hic` |
| `QC_SHARD` | shard | `hich qc shard` | per-shard counts |
| `QC_COMBINE` | run | `hich qc combine` | QC TSVs |
| `ALNBASE_AGG` | run | alnbase-agg | H5, cellInfo |

`MARKDUP` is the same module for both modes. The shard count is the only
difference: single-cell tasks pass no `--shards` to `dupflag`, because the
data was split by `hich bam tag`, while the bulk task passes `--shards N`.
Markdup always gets `--barcode-tag`, which is harmless for bulk because every
record has the same barcode.

The channels in `workflows/prepare.nf`:

```
single-cell
  ALIGN_TAG / TAG  per input file      → (group, k, bam)  × N per file
  groupTuple by (group, k)             → one list of run BAMs per shard
  MARKDUP          per (group, k)      → (group, k, shard BAM)

bulk
  ALIGN_TAG / TAG  per input file      → (group, bam)
  groupTuple by group
  MARKDUP          per group           → (group, k, shard BAM) × N
```

From there every mode has the same channel, `(group, k, shard BAM)`.
`PARSE_PAIRS`, `CALL_METHYLATION` and `QC_SHARD` run per element, `MANIFEST`
collects all of them, and everything after `MANIFEST` reads the manifest
rather than channel contents. Shard BAMs are published when
`params.publish_shards` is set, so a later run can start from them.

## Tests

| Level | What | Where |
|---|---|---|
| Unit | `shard_of` pinned values; barcode key terms; filter set → SQL; schema casts; manifest round trip | `tests/unit/` |
| Invariants | shard count does not change the pairs set, the summed `.cool`, or any QC table; every read name lands in exactly one shard; single-cell: every barcode in one shard | `tests/unit/test_invariants.py`, on the synthetic BAM |
| Tool agreement | `hich qc` pair counts match `pairtools stats` on the bulk test set | `tests/bulk_hic_4DNEXSZZEHXT/` |
| End to end | the synthetic dataset through Nextflow, compared with known answers | `tests/synthetic/validate.sh` |
| Wiring | every module with `-stub-run` | CI |

The invariance tests are the ones that would have caught the dropped pairs in
the previous engine, so they run on every change.

## Build order

Each step is usable and testable before the next exists.

1. `hich.shard`, `hich config check` and the settings and key parsers.
2. `hich bam tag`, `hich bam dupflag` and the `ALIGN_TAG`, `TAG` and `MARKDUP`
   modules. At this point the pipeline produces tagged, duplicate-marked shard
   BAMs.
3. `hich pairs to-parquet`, `PARSE_PAIRS` and `hich manifest write`.
4. `hich pairs pixels`, `hich pairs matrix`, `ZOOMIFY` and `TO_HIC`. This
   gives the first end-to-end Hi-C output.
5. `CALL_METHYLATION`, then add hits to the manifest.
6. `hich qc shard`, `hich qc combine`, then `hich qc cutoffs`.
7. `hich pairs export` and `ALNBASE_AGG`.
8. Delete the old engine, `bin/` scripts and modules.

## Open items for implementation

These are smaller than the open questions in `architecture.md` but need an
answer before the step that uses them.

- **The methylation `samtools view` filter reports nothing.** `funnel.tsv`
  needs its count. Options: write rejects with `samtools view -U` and count
  them, or move these predicates into the alnbase query file if alnbase
  supports them.
- **`fragment_length.tsv` needs the overlap `XL` tag,** which exists only in
  the stream between `alnbase overlap` and `alnbase query`. Either alnbase
  writes it to the hits or to its statistics, or `CALL_METHYLATION` counts it
  with a `tee`.
- **Groups within a run.** A shard is identified by `(group, k)`, and a
  `.cool` is built per group unless `--merge-groups` is given. Confirm that
  this default is right for replicate libraries of one condition.
- **alnbase flags.** The alnbase commands above name steps, not exact flags;
  fill them in from alnbase's documentation when `CALL_METHYLATION` is written.
