# Decision records

Each file here records one design decision: what was decided, why, and what
follows from it. [`../architecture.md`](../architecture.md) describes the
current design. These records are the history behind it.

## How a decision is made

1. The question is discussed.
2. A record is written with status **Proposed**.
3. It is reviewed, amended if needed, and set to **Accepted**.
4. Only then are `architecture.md`, `config.md` and `features.md` changed to
   match, and the record lists the changes it caused.

A decision that is later reversed is not edited away. Its record is set to
**Superseded**, with a link to the record that replaces it.

## Record format

```
# NNNN. Title

Status: Proposed | Accepted | Superseded by NNNN
Date: YYYY-MM-DD

## Context
What question this answers, and the facts it depends on (with sources).

## Decision
What will be done, stated so it can be checked.

## Consequences
What follows, including what it rules out and what other documents change.

## To verify
Claims the decision rests on that have not been tested yet.
```

## Records

| No. | Title | Status |
|---|---|---|
| [0001](0001-alignment-and-bam-prep.md) | Alignment and BAM preparation | Accepted; aligner superseded by 0007 |
| [0002](0002-test-datasets.md) | Test datasets and checking | Proposed |
| [0003](0003-mate-overlap.md) | Finding mate overlap | Accepted |
| [0004](0004-query-engine-and-hit-layout.md) | Query engine and hit table layout | Accepted |
| [0005](0005-qc-tables-cells-and-mask.md) | QC tables, cell calling and the region mask | Accepted |
| [0006](0006-chunked-alignment-input.md) | Aligning large FASTQ inputs in chunks | Proposed |
| [0007](0007-minibwa.md) | minibwa as the only aligner | Accepted; amended by [0009](0009-bwa-mem3.md) |
| [0008](0008-installation.md) | Installation and distribution | Proposed |
| [0009](0009-bwa-mem3.md) | bwa-mem3 as the default aligner, minibwa as the alternative | Accepted |

## Decisions made before this log

These were settled in discussion before records were kept. Each is described
in the linked section. A future record may revisit any of them.

| Decision | Where |
|---|---|
| One condition per pipeline run | [architecture: Ground rules](../architecture.md#ground-rules) |
| As little new code as possible: existing tools, then SQL files, then small Python tools | [architecture: Code principles](../architecture.md#code-principles) |
| Duplicates marked once on the BAM, shared by both modalities; never `pairtools dedup` | [architecture: Ground rules](../architecture.md#ground-rules) |
| Shard before editing and duplicate marking; a shard keeps duplicates and cells together (**revisited in [0001](0001-alignment-and-bam-prep.md)**: no sharding step) | [decision 0001](0001-alignment-and-bam-prep.md): no sharding step |
| Shard key: barcode for single-cell; `XK` contig-and-binned-position tag for bulk (**revisited in [0001](0001-alignment-and-bam-prep.md)**) | [decision 0001](0001-alignment-and-bam-prep.md): no sharding step |
| User record hook runs per shard; receives the record stream and each record's source file (**revisited in [0001](0001-alignment-and-bam-prep.md)**: runs per input file) | [architecture: The record hook](../architecture.md#the-record-hook-hich-edit) |
| Mate overlap with `alnbase overlap --contained flag --keep r1`, before duplicate marking | [architecture: Overlap masking](../architecture.md#overlap-masking) |
| One alnbase query run per shard for both modalities; pairtools not used | [architecture: Extraction](../architecture.md#extraction) |
| Contacts: paired-end from each mate's primary alignment; single-end from consecutive alignments | [architecture: Contact extraction](../architecture.md#contact-extraction) |
| Single-end Hi-C judges every alignment of a read by the read's primary MAPQ; methylation uses each record's own MAPQ | [architecture: Contact extraction](../architecture.md#contact-extraction) |
| No mixing of single-end and paired-end libraries in one run | [config: Required](../config.md#required) |
| Single-end `GA` reads refused for Hi-C co-assays | [architecture: Stage 1](../architecture.md#stage-1-per-input-file) |
| Conversion stated by the user as mechanism (`CtoT`/`mCtoT`, `r1`/`r2`), checked before alignment, `--force` to override | [architecture: Conversion check](../architecture.md#conversion-check) |
| TAPS aligned with bwa or bwa-mem2 (minibwa since [0007](0007-minibwa.md), bwa-mem3 by default since [0009](0009-bwa-mem3.md)) and called with alnbase; asTair and rastair not used | [architecture: Stage 1](../architecture.md#stage-1-per-input-file) |
| No SNP masking at CpGs for now | [architecture: Not hich's responsibility](../architecture.md#not-hichs-responsibility) |
| All filters per-modality, as SQL over stored tables; fixed defaults | [architecture: Filters](../architecture.md#filters) |
| Positions hich writes are 1-based | [architecture: Coordinates](../architecture.md#coordinates) |
| Bulk matrices normalised with `hictk balance` SCALE by default; raw counts kept | [architecture: Ground rules](../architecture.md#ground-rules) |
| Cell thresholds always set by the user; the run stops after QC and resumes | [architecture: Stopping and resuming](../architecture.md#stopping-and-resuming) |
| Stored hit and pairs tables kept; the user deletes them if wanted | [architecture: Stored tables](../architecture.md#stored-tables) |
| Indexes built by the user; contig choice and trimming are the user's | [architecture: Not hich's responsibility](../architecture.md#not-hichs-responsibility) |
