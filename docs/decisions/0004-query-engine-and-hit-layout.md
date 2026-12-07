# 0004. Query engine and hit table layout

Status: Accepted
Date: 2026-10-23

## Context

alnbase writes one flat row per hit, in genome order, and every filter and
output is SQL over those rows (DuckDB, through alnbase-agg). Filters that judge
a read, such as the conversion filter, must regroup the hits by read, which the
BAM already had grouped. The question was whether another engine, layout or
interface would be substantially faster or simpler.

Measured on synthetic hit tables (13M to 107M hits, 4 threads, a 15 GB machine)
and on a 1.87M-record BAM built from the `sc_pe_ctot_co` test run:

- **Most of the cost was in our SQL, not the layout.** On one 13M-hit file the
  Amethyst job took 7.8 s and 3.2 GB, mostly counting CH sites that were never
  written, and counting CH twice. After the changes below: 1.6 s and 0.36 GB,
  output identical. One job over 214M hits, which had filled the disk with
  spill files, finished in 45 s.
- **Rows nested per read** (DuckDB, Polars): files no smaller, queries 2-4x
  slower in DuckDB and 5-10x the memory in Polars.
- **DataFusion**, told the files were sorted by read: a sorted group-by ran in
  flat memory but at half DuckDB's speed; a per-read window, the one-pass form,
  buffered everything and ran out of memory at 54M hits.
- **ClickHouse** (chDB), flat and with per-read arrays: correct; per-read
  counts up to 3.4x faster, but hit-level work up to 50% slower, plus a
  conversion step about as long as the queries.
- **Polars streaming** on Parquet: the two-pass filter about 2x faster than
  DuckDB, the per-read window 9.3 GB at 107M hits; no hard memory limit.
- **A hand-written streaming engine** over read-sorted files: comparable to
  single-threaded DuckDB, slower than DuckDB on 4 threads, and limited to one
  query shape.
- **alnbase as a Python library handing over whole reads**: identical Amethyst
  output, 9.5 s against 16.8 s for one output, but every further output reruns
  alnbase or grows the same pass, and output correctness moves into user code.

## Decision

Keep the current design: alnbase writes flat hit rows to partitioned Parquet,
and filters and outputs are DuckDB SQL through alnbase-agg. Made with this
record:

- alnbase-agg counts per read, per block and per site from the hits through one
  name-to-relation table, joined before grouping, so a query for one relation
  counts only that relation's hits; site counts and strand merging are one
  group-by. The Amethyst writer finds cells with pyarrow comparisons rather
  than a Python loop, checks contigs on `src` rather than recomputing the site
  counts, and compresses with gzip 4 rather than 9.
- hich's `meth_common.sql` filters duplicates on each record's flag, and keeps
  only the calls of the relations being written, as a constant list.
- hich passes its SQL files to Nextflow one by one, so editing one reruns the
  steps that use it on `-resume`.

## Consequences

- Methylation and contact steps stay one DuckDB job per partition where
  possible, each with its own thread count, memory limit and temp directory.
- The conversion filter is still computed once per output. Computing it once
  per partition (a stored list of failing reads, or one run writing every
  output) is left to the QC design.
- Changed with this record: `sql/meth_common.sql`, `sql/contacts.sql`
  (comment), `workflows/hich.nf` and five modules (SQL inputs),
  `docs/architecture.md` and `docs/features.md` (duplicate flags); in alnbase,
  `python/alnbase_agg/stream.py`, `sql/lib/filters.sql`,
  `sql/lib/count_sites.sql`, `sql/lib/merge_strands.sql`,
  `sql/formats/amethyst_h5.py` and their tests.

## To verify

- On real data: memory per job against partition size, and the largest cell.
- That every record of a duplicate read carries the flag with other samtools
  versions and pre-aligned input; shown so far only on the test datasets with
  samtools 1.24.
