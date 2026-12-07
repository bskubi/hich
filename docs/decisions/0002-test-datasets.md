# 0002. Test datasets and checking

Status: Proposed
Date: 2026-10-20

## Context

The pipeline has to handle every combination of bulk or single-cell, Hi-C,
methylation or co-assay, single-end or paired-end reads, unconverted, `CtoT` or
`mCtoT` chemistry, directional or PBAT-like libraries, and FASTQ or BAM input.
Real data exists for only a few of these. Smoke runs on the old synthetic
generator (paired-end, directional `CtoT`, one fragment per mate, no
duplicates) matched their truth tables exactly, but that generator cannot
produce walks, duplicates, overlapping mates, TAPS, PBAT-like or single-end
data with junctions inside reads.

## Decision

### A simulator that writes reads and the truth together

`tests/sim/simulate.py` builds every dataset from molecules, so the expected
answer is known by construction:

- **Reference:** a few random contigs from a fixed seed, with CpG depleted to a
  mammal-like level, and one planted duplicated segment so that some reads
  multimap.
- **Cells:** each cell has its own methylation state for every cytosine, drawn
  from per-context rates (CG high, CH low). Reads from one cell agree with each
  other.
- **Molecules:** ordered lists of fragments, each a stretch of either strand of
  the reference. Most have two fragments; some are walks of three or more;
  some are artifacts with a known fate: unligated fragments, self-circles,
  fragments from the duplicated segment, fragments from outside the
  reference.
- **Reads:** paired-end reads take the first bases of each end of the
  molecule. Short molecules give overlapping mates; molecules no longer than a
  read give a mate inside the other. Single-end reads read a whole molecule,
  so every junction in it is observed.
- **Chemistry:** conversion is applied to the molecule's top strand.
  Unconverted reads are left as they are; `CtoT` turns unmethylated C into T;
  `mCtoT` turns methylated C into T. Paired-end reads come out directional
  (read 1 is the `CT` read) or PBAT-like (the files swapped).
- **Duplicates:** some molecules are copied, with distinct read names, and
  copies can land in different input files of the same library.
- **Conversion failures:** some reads keep every cytosine (`CtoT`), or convert
  every cytosine (`mCtoT`), so the conversion filter has something to remove.
- **Files:** single-cell data is split across two input files per library, so
  cells span files, and two libraries reuse the same cell names.

It writes, beside the reads:

- `truth_contacts.tsv`: every contact hich should report, per read, in hich's
  conventions (flipped, 1-based), with its expected pair type and whether it
  should reach a matrix.
- `truth_calls.tsv`: every methylation call hich should make, per read, with
  whether it should reach the final outputs.
- `truth_molecules.tsv`: each molecule's cell, library, kind and duplicate
  group.

### One checker, one table of datasets

- `tests/datasets.yaml` lists every dataset: the simulation settings, the
  params hich runs with, and which checks apply.
- `tests/check.py` holds the checks, shared by every dataset:
  - expected outputs exist;
  - stored contacts match the truth;
  - stored methylation calls match the truth;
  - in each duplicate group exactly one copy is kept;
  - matrix totals equal the contacts that should reach them, per cell for
    `.scool`;
  - Amethyst H5 and bedGraph match the truth calls after filtering;
  - cells in the outputs are the expected cells;
  - runs that must fail do so with the expected message.
- `tests/run.py NAME…` simulates the data if needed, writes the sample sheet
  and params file, runs the pipeline and the checks, and prints a summary.
  Generated data and runs go to `tests/work/`, which is not committed.

### Exact where possible, with stated tolerances elsewhere

Reads have no sequencing errors, so most checks are exact. Two known effects
get explicit tolerances, written in the checks, not hidden:

- **Soft-clipped ends.** bwa may clip a few bases at a read end or a junction,
  for example converted bases under `mCtoT`, or bases matching both sides of a
  junction. Contact positions may then differ by a few bases, and calls in
  clipped bases are missing. Every call that is present must still be right.
- **Which duplicate copy is kept** is markdup's choice. The check is that
  exactly one copy per group survives, not which one.

## Consequences

- Every data-type combination has a dataset, plus negative runs that must
  stop: a wrong conversion declaration, single-end `GA` reads with Hi-C, and
  `r1` equal to `r2`.
- A BAM-input dataset uses the `run.bam` of another dataset as its input.
- The old generator in `tests/assets/fastq/synthetic/` stays for now, for
  quick smoke runs.

## To verify

- Simulated artifacts (unligated fragments, self-circles) fall where the
  fixed distance filter expects them.
- The tolerance for clipped ends is small enough to catch real off-by-one
  errors: a positional shift of one base must still fail the exact checks.
