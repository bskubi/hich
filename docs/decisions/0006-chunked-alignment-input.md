# 0006. Aligning large FASTQ inputs in chunks

Status: Proposed
Date: 2026-11-17

## Context

Stage 1 runs one task per input file: alignment, name grouping, `hich edit`,
overlap, fixmate and sort, in one pipe. A library that arrives as one large
FASTQ pair is therefore one task for hours, however many cores or nodes are
available. Its single-threaded stages (`hich edit` is Python; collate and
fixmate are largely single-threaded) cap the pipe's throughput once the
aligner is fast. Duplicate marking already merges every task's output once
per run, so cutting an input into chunks needs nothing new after Stage 1.

A chunk must start at a read boundary of both R1 and R2. Gzip cannot be
entered in the middle, so there are three ways to give each chunk task its
reads:

- **Pre-split into chunk files** in a separate task: one decompress and
  recompress pass, plus temporary disk the size of the input.
- **Skip in each chunk task:** decompress from the start of the file and
  discard reads up to the chunk's first read. No copies, but chunk *i*
  decompresses *i* chunks it does not use. Over *k* chunks the decompression
  is about *k*/2 passes over the file, so it grows with the square of the
  chunk count.
- **Index once, then seek:** one pass over each file records the read count
  and a gzip access point (the decompressor's state, mainly its last 32 KB of
  output; zlib's `zran` technique) at each chunk boundary. Each chunk task
  then starts decompressing at its own boundary.

Measured on this desktop (`pigz -dc`, SRR13601712, 2026-11-17): about 200 MB
of FASTQ per second on one core, 1.2 s for 1M reads of R1. At 338M read pairs,
one pass over R1 or R2 is about 79 GB of FASTQ and about 6.7 min. With chunks
of 20M pairs (17 chunks), skipping costs each chunk 0–6.3 min, 3.2 min on
average, while the cores reserved for its aligner wait. That is about 9 full
passes in total, and on a cluster about 9× the compressed input read over a
shared filesystem.

## Decision

- **Large FASTQ inputs are aligned in chunks** of a set number of read pairs.
  Each chunk is aligned and prepared as its own Stage 1 task. Duplicate
  marking merges them with every other input, as it does input files now.
- **Chunks are read from the original files. No chunk files are written.**
- **One indexing pass per input FASTQ** counts its reads and records a gzip
  access point at each chunk boundary. The read count sets how many chunk
  tasks run. Each chunk task decompresses from its own access point and reads
  exactly its reads. R1 and R2 are indexed separately, at the same read
  numbers.
- **Without an index, a chunk task skips.** It decompresses from the start
  and discards the reads before its own. This is the fallback when an index
  is not worth building: small inputs, or a few chunks.
- **A chunk keeps its input file's identity.** The hook's `ctx.filename`,
  `ctx.path` and `ctx.row`, the read group and the `:f<row>` read-name suffix
  are the file's, not the chunk's. The conversion check runs once per file.
  Hook and overlap statistics are summed over a file's chunks.
- **Chunking is deterministic.** Boundaries depend only on the read count and
  the chunk size, so `-resume` reuses aligned chunks. Changing the chunk size
  realigns.

## Consequences

- Alignment and Stage 1 preparation scale with cores and nodes rather than
  with the number of input files. Several chunk pipes at once also spread the
  pipe's single-threaded stages across cores.
- The indexing pass reads each input once more, about 6.7 min on one core per
  file at 338M reads, with R1 and R2 indexed in parallel. No temporary FASTQ
  copies are written.
- Duplicate marking is unchanged and becomes the first step every read waits
  on.
- BAM and CRAM inputs are not chunked.
- New settings: the chunk size, and a threshold below which an input is not
  chunked.
- Read groups: one `@RG` per input file is kept across its chunks, merged
  with `samtools merge -c` so that IDs shared by chunks are combined rather
  than renamed.
- Interleaved FASTQ is cut only at even record counts, so pairs stay
  together.
- On acceptance: `architecture.md` (Stage 1), `config.md` (chunk settings)
  and `features.md` change to match.

## To verify

- Which tool builds and uses the access-point index for ordinary gzip, and
  whether it is packaged in conda: `gztool` (extracts by line number) or
  `rapidgzip` (index export and import, parallel decompression).
- Whether BGZF-compressed FASTQs need a separate path, since they can already
  be entered at block boundaries.
- Whether the indexing pass can be folded into the conversion check, which
  reads only the first 100,000 reads today.
- Stage timings of the Stage 1 pipe with a fast aligner (minibwa), to confirm
  whether `hich edit` caps an unchunked pipe and to choose the default chunk
  size.
- `samtools merge -c` combining one input file's read group across its
  chunks.
