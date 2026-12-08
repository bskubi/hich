# hich

hich turns sequencing reads from Hi-C, DNA methylation (bisulfite, EM-seq and TAPS) and their
co-assays into contact matrices (`.mcool`, `.hic`, `.scool`), methylation tracks (bedGraph,
Amethyst H5) and QC tables. It takes bulk or single-cell libraries, and single-end or
paired-end reads.

## Try it

```
mamba create -n hich -c bskubi -c conda-forge -c bioconda hich
mamba activate hich
"$CONDA_PREFIX/share/hich/examples/quickstart/run.sh" my-first-run
```

This installs hich and runs it on a small simulated single-cell dataset. You need Linux x86-64
and mamba ([Miniforge](https://github.com/conda-forge/miniforge) provides it).

## Documentation

| You want to | Read |
|---|---|
| see hich work, on data it makes for you | [Quick start](docs/quick-start.md) |
| run hich on your own reads | [Run your own data](docs/run-your-data.md) |
| run on a server or cluster | [Set CPUs and memory](docs/resources.md) |
| choose a cell threshold or a filter from your data | [Choose thresholds from the QC tables](docs/choose-thresholds.md) |
| use CRAMs whose FASTA you do not have | [Use CRAMs without their FASTA](docs/cram-reference.md) |
| look up a setting | [Settings reference](docs/config.md) |
| find or read an output file | [Outputs](docs/outputs.md) |
| understand how hich works | [Architecture](docs/architecture.md) and the [decisions](docs/decisions/) behind it |
| change hich's code | [Development](docs/development.md) |
| see what is built and what is still to do | [Features](docs/features.md) |

The same pages build into a website with MkDocs (`mkdocs.yml`), for Read the Docs.

## Details

- **Before a full-size run, set CPUs and memory.** hich's defaults run almost anywhere:
  alignment takes 8 CPUs per input file, and most other steps 2–8. On a large server or
  cluster they use a fraction of what is available. See [Set CPUs and memory](docs/resources.md).
- Reference files hich builds (indexes, contig sizes) are kept in `~/.hich/references` and
  found there by later runs on the same FASTA.
- [`examples/params/`](examples/params/) has starting params files for bulk Hi-C, Micro-C,
  WGBS/EM-seq, TAPS and snm3C-seq.
- The pipeline is being rebuilt; the first implementation is no longer in this repository.
