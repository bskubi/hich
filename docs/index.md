# hich

hich turns sequencing reads from Hi-C, DNA methylation and Hi-C + methylation co-assays into
contact matrices, methylation tracks and QC tables. You give it your reads, a reference FASTA
and a short settings file. It aligns the reads, marks duplicates, calls contacts and
methylation, filters them, and writes files ready for cooler, Juicebox, Amethyst or a genome
browser.

It handles:

- methylation by bisulfite, EM-seq or TAPS (directional libraries only);
- bulk or single-cell libraries;
- single-end or paired-end reads, as FASTQ, BAM or CRAM.

## Try it

```
mamba create -n hich -c bskubi -c conda-forge -c bioconda hich
mamba activate hich
"$CONDA_PREFIX/share/hich/examples/quickstart/run.sh" my-first-run
```

This installs hich and runs it on a small simulated single-cell dataset. The
[quick start](quick-start.md) explains each step and what comes out.

## Where to look

| You want to                                        | Read                                                                               |
| -------------------------------------------------- | ---------------------------------------------------------------------------------- |
| run hich on synthetic data                         | [Quick start](quick-start.md)                                                      |
| run hich                                           | [Run your own data](run-your-data.md)                                              |
| run on a server or cluster                         | [Set CPUs and memory](resources.md)                                                |
| choose a cell threshold or a filter from your data | [Choose thresholds from the QC tables](choose-thresholds.md)                       |
| use CRAMs without their FASTA                      | [Use CRAMs without their FASTA](cram-reference.md)                                 |
| look up a setting                                  | [Settings reference](config.md)                                                    |
| find or read an output file                        | [Outputs](outputs.md)                                                              |
| understand how hich works                          | [Architecture](architecture.md) and the [decisions](decisions/README.md) behind it |
| change hich's code                                 | [Development](development.md)                                                      |

## What you get

| Assay | Bulk | Single-cell |
|---|---|---|
| Hi-C | `.mcool` and `.hic` | one `.scool` per resolution, and a pseudobulk `.mcool` and `.hic` |
| Methylation | a bedGraph per context | Amethyst H5 and cellInfo, and a pseudobulk bedGraph per context |
| Both | all of the above | all of the above |

Every run also writes QC tables, a duplicate-marked BAM, and every call and contact before
filters, as Parquet. [Outputs](outputs.md) describes each file.

## Terms

| Term                | Meaning                                                                                                                         |
| ------------------- | ------------------------------------------------------------------------------------------------------------------------------- |
| assay               | What the reads measure: `hic`, `methylation`, or `hic+methylation` (a co-assay).                                                |
| mode                | `bulk`, or `single_cell` for libraries whose reads carry a cell barcode.                                                        |
| endedness           | `paired` or `single`-end reads.                                                                                                 |
| library             | The DNA library a file came from. Duplicates are marked within a library.                                                       |
| barcode             | The cell a read came from. A bulk run's barcode is its library.                                                                 |
| hook                | What puts each read's barcode in its `CB` tag, in single-cell runs.                                                             |
| conversion          | What the chemistry does to the reads. `CtoT` (bisulfite, EM-seq) reads unmodified C as T. `mCtoT` (TAPS) reads modified C as T. |
| `CT` and `GA` reads | A `CT` read carries C→T conversions. A `GA` read is the complement of a converted strand.                                       |
| contact             | A pair of genome positions joined by ligation, from one read pair or one chimeric read.                                         |
| `UU`                | A contact whose two sides both align uniquely. Matrices hold only `UU` contacts.                                                |
| partition           | One of the parts the run is split into after alignment. Each cell is in one partition.                                          |
| pseudobulk          | The bulk outputs of a single-cell run, over all its cells together.                                                             |

## Details

- hich is a Nextflow pipeline (Nextflow 26.10 or later), with a few small Python tools and
  SQL files. It aligns with minibwa, and uses samtools, alnbase, alnbase-agg (DuckDB), cooler
  and hictk.
- hich does not call compartments, TADs, loops or DMRs, and does not handle multi-way contact methods such as SPRITE.
- One run handles one condition. Run hich once per condition.
- The source is at [github.com/bskubi/hich](https://github.com/bskubi/hich).
