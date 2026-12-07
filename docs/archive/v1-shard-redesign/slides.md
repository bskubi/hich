---
marp: true
theme: default
size: 16:9
paginate: true
title: hich architecture
description: Design of the redesigned hich pipeline for Hi-C, methylation and co-assay data
style: |
  section {
    font-family: Arial, Helvetica, sans-serif;
    font-size: 24px;
    padding: 48px 56px;
    color: #1a1a1a;
  }
  h1 { font-size: 40px; color: #1a1a1a; }
  h2 { font-size: 32px; color: #0072B2; margin-bottom: 0.4em; }
  strong { color: #1a1a1a; }
  code { font-size: 0.85em; }
  table { font-size: 18px; }
  th { background: #eef4f9; }
  ul { margin-top: 0.2em; }
  li { margin-bottom: 0.25em; }
  section.lead h1 { font-size: 56px; }
  section.lead p { font-size: 26px; color: #555; }
  section.small { font-size: 20px; }
  .caption { font-size: 17px; color: #555; }
---

<!-- _class: lead -->
<!-- _paginate: false -->

# hich architecture

Hi-C, DNA methylation and co-assays, from bulk or single-cell libraries,
to contact matrices, methylation matrices and QC tables

---

## Scope

- **Assays:** Hi-C, DNA methylation, and co-assays of the two (snm3C-seq, methyl-HiC)
- **Libraries:** bulk or single-cell, through one code path
- **Digests:** one restriction enzyme, several, or a nuclease
- **Outputs:** `.cool`, `.scool`, `.mcool`, `.hic`, alnbase hits, tidy QC tables
- **Out of scope:** multi-way ligation methods (SPRITE) and feature calling (compartments, TADs, loops, DMRs)

---

<!-- _class: small -->

## Decisions at a glance

| Decision | Choice | Why |
|---|---|---|
| Unit of a run | one condition per run; sequencing runs merge into a group | parallel conditions added complexity for no benefit |
| Methylation caller | alnbase | calling rules live in a query file that travels with the output |
| Duplicates | one `samtools markdup` pass, per barcode, shared | a co-assay must agree on which molecules are duplicates |
| Mate overlap | `alnbase overlap`, methylation branch only | it clips and promotes alignments, which pairtools must not see |
| Barcode | declarative key; no key means the group name | one code path for bulk and single-cell |
| Sharding | BAM split once by `crc32(key) mod N` | pairs and hits are sharded identically by construction |
| Pairs storage | one parquet per BAM shard, every pair kept, with flags | filters are queries, not re-parses |
| Matrices | DuckDB pixels per shard, summed → cooler / hictk | shards are combined only at the end |
| QC | fixed tidy tables of additive counts | stable columns; anything else is SQL |

---

<!-- _class: small -->

![bg left:42% contain](figures/fig1_overview.svg)

## Pipeline

- Each sequencing run is aligned on its own, then a group's runs are concatenated
- Every record gets a **barcode** tag
- **Duplicates are marked once**, before the branches split
- The BAM is split into **N shards**; everything down to the parquet stores runs once per shard
- Shards are combined only for matrices, alnbase-agg and QC

**Deliberate orderings**
- `alnbase overlap` after markdup, methylation branch only
- methylation `samtools view` filter after overlap, so a lone mate is never left unresolved
- `fixmate -m` → `sort` → `markdup` → `collate`

---

![bg right:55% contain](figures/fig2_barcode_key.svg)

## Inputs and the barcode key

- **Sample sheet:** one row per input file; rows sharing a `group` merge into one stream
- **Declarative key:** the barcode comes from read tags, a read-name pattern, or a sample-sheet column
- **No key → bulk:** the barcode is the group name
- Named `barcode`, not `cell`: it can be a cell, a multiplexed sample, a nuclei pool or a whole library
- Configuration is data that can be checked and recorded; replaces `edit_sam.py`

---

![bg right:55% contain](figures/fig3_parallelism.svg)

## Where the BAM is split

- **Single-cell:** split by `crc32(barcode) mod N` in the tagging pass, before markdup
- **Bulk:** markdup runs as one stream, then split by `crc32(qname) mod N`
- The split is the **only** sharding in the pipeline
- Shard *k* of the BAM becomes shard *k* of both the pairs and the hits store
- pairtools, `hich pairs to-parquet`, `alnbase overlap` and `alnbase query` each run once per shard, in parallel

---

## Why the previous parallel parse failed

- `samtools view` output was cut into **512 MB byte chunks**, so a read group could land in two chunks
- Each batch dropped its first and last row (`df[1:-1]`): valid pairs lost, broken ones not reliably removed
- Slow from data movement: BAM → SAM text → worker processes → pysam → pairs text → polars
- Then one parent thread did validation, statistics and the TileDB write

**Now:** each shard is an ordinary name-grouped BAM, exact by construction. `crc32` rather than Python's per-process randomised `hash()`.

---

![bg right:55% contain](figures/fig4_pairs_storage.svg)

## Pairs storage and matrices

- One BAM shard → one pairs file and one set of hits files
- **Every pair is stored**, including duplicates and failing pairs, with flags
- `hich pairs matrix`: DuckDB, one job per shard
  - `.cool`: pixels summed over shards
  - `.scool`: each barcode lives in one shard
  - `cooler zoomify` → `.mcool`; `hictk convert` → `.hic`

---

## The run manifest and alnbase

**`shards.manifest.json`** is written last, so its presence means every shard is complete
- run ID, shard key, N, and per shard: BAM, pairs file, hits files, alnbase manifest
- assembly, chromsizes, coordinate base, parse settings, barcode key
- readers take the file list from the manifest, never by globbing

**alnbase runs once per shard**
- its `--partition-by` hashes modulo `threads × shards-per-worker`, which would not match hich's split
- within a shard it writes one file per thread, partitioned by read name; all belong to shard *k*

**N is fixed at the split.** Shard BAMs can be published as a checkpoint, so parsing or calling can rerun without repeating markdup.

---

![bg right:55% contain](figures/fig5_filters.svg)

## Filters by stage

- **Duplicates:** marked once, shared
- **Hi-C:** applied when a matrix is built, as a query over stored pairs
- **Methylation:** `samtools view` before alnbase, and the alnbase-agg recipe
- **Barcodes:** decide what enters `.scool` and H5; QC always lists every barcode
- `funnel.tsv` records the count after every step

---

![bg right:55% contain](figures/fig6_orientation.svg)

## Per-orientation cis distance filter

- After `--flip`, a cis pair is inward, outward or tandem
- **Inward** (`+−`): unligated, undigested DNA, dangling ends
- **Outward** (`−+`): self-ligated circles
- **Tandem** (`++`, `−−`): only genuine ligation
- Each orientation converges to 0.25; that distance is its cutoff
- Works for restriction and nuclease digests alike; cutoffs are read from `contact_distance.tsv`

---

![bg right:55% contain](figures/fig7_qc_tables.svg)

## QC tables

- DuckDB reads each shard's pairs, hits and markdup/overlap stats
- Fixed tidy tables keyed by `group` and `barcode`; bulk has the same schema
- **Every stored column is additive**, so shard counts sum exactly
- Ratios (duplicate rate, cis fraction, methylation level, library size) are computed after the sum
- Any other statistic is SQL over the documented parquet schemas

---

<!-- _class: small -->

## Changes from the current implementation

| Current | Redesign |
|---|---|
| TileDB arrays for pairs and methylation | pairs parquet (hich) and hits parquet (alnbase), each with a manifest |
| hich's own methylation extraction | alnbase `overlap` + `query`; alnbase-agg for aggregation |
| `Category` statistics configured in Python | fixed tidy QC tables from DuckDB |
| parallel `pairtools parse2` on byte chunks | the BAM split once into exact shards; pairtools and alnbase each run once per shard |
| `edit_sam.py` configs to build barcodes | declarative barcode key |
| several conditions in one run | one condition per run; runs merge into groups |
| `sort -n` → fixmate → sort → markdup → `sort -n` | fixmate → sort → markdup → collate |

---

## Open questions

- **Walks policy:** store walks (`--walks-policy all`), or only the 5′-most pair? Walks are the only route to multi-way contacts later.
- **Coordinate base for stored pairs:** 0-based to match alnbase, or 1-based to match the `.pairs` specification?
- **Barcode tag name:** which SAM tag carries the barcode? `CB` is the SAM specification's cell-identifier tag.
