# hich

A Nextflow pipeline for Hi-C, DNA methylation (bisulfite, EM-seq and TAPS) and their
co-assays, from bulk or single-cell libraries and single-end or paired-end reads, as far as
contact matrices (`.mcool`, `.hic`, `.scool`), methylation tracks (bedGraph, Amethyst H5)
and QC tables.

## Quick start

Install hich and every tool a run calls, then run the quick start:

```
mamba create -n hich -c omictools -c conda-forge -c bioconda hich
mamba activate hich
"$CONDA_PREFIX/share/hich/examples/quickstart/run.sh" my-first-run
```

This simulates a small genome and a few cells, and runs a single-cell Hi-C and methylation
co-assay from nothing but the FASTA, the reads and a short params file. Its params file is the
one to start from:

```yaml
input: samples.tsv               # library, fastq1, fastq2 (see docs/config.md); the layout comes from it
assay: hic+methylation           # hic | methylation | hic+methylation
mode: single_cell                # bulk | single_cell
reference_fasta: ref/genome.fa   # every index is found beside it or in the cache, or built
conversion_chemistry: CtoT       # CtoT (bisulfite, EM-seq) | mCtoT (TAPS); which read is CT is detected
hook: read_name                  # single-cell: where each read's cell barcode is (read_name, tag, file)
```

```
hich samplesheet fastq/ --pattern '{library}_S{}_L{lane}_R{read}_001.fastq.gz' -o samples.tsv
hich run -params-file params.yaml -resume     # nextflow run's options work here
```

Reference files hich builds (indexes, contig sizes) are kept in `~/.hich/references` and
found there by later runs on the same FASTA.

[`examples/params/`](examples/params/) has starting params files for bulk Hi-C, Micro-C,
WGBS/EM-seq, TAPS and snm3C-seq. Each run prints what it will do when it starts, and writes every
setting it used to `qc/run_settings.json`.

## Before a real run: set CPUs and memory

**hich will not tune itself to your machine.** Its defaults run almost anywhere: alignment
takes 8 CPUs per input file, and most other steps 2–8. On a large server or cluster they
use a fraction of what is available, and a run can take many times longer than it should.
Before a full-size run:

1. **Write a config for your machine** and pass it with `-c my.config`. See
   [Resources](docs/config.md#resources) for:
   - one machine without a scheduler (an example for a 64-core server);
   - SLURM, starting from [`examples/configs/slurm.config`](examples/configs/slurm.config).
2. **Size alignment to your inputs.** Alignment runs once per input file. One large FASTQ
   pair gets one task, so give that task most of the machine; lane-split files share it.
3. **Check on a small run first.** Run a few million read pairs with `-with-report
   report.html`, and confirm the long tasks use the CPUs they were given.

On a laptop with the quick start or test data, `-profile small` caps every task at 2 CPUs
and 4 GB.

## Documentation

- [`docs/architecture.md`](docs/architecture.md): the design
- [`docs/config.md`](docs/config.md): every setting a run takes
- [`docs/decisions/`](docs/decisions/): the decisions behind the design
- [`docs/features.md`](docs/features.md): what is built and what is still to do
- [`docs/development.md`](docs/development.md): setting up and running during development

The pipeline is being rebuilt; the first implementation is no longer in this repository.
