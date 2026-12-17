# Quick start

This tutorial installs hich and runs it on a small simulated dataset, so you see a whole run
and its results before you use your own data. It needs no data of your own. It runs on a
laptop.

## Before you begin

You need:

- a Linux x86-64 machine. hich's conda packages are built for it.
- mamba, the conda package manager. If you do not have it, install
  [Miniforge](https://github.com/conda-forge/miniforge), which provides it.

hich installs everything else it calls, including Nextflow, bwa-mem3, samtools and hictk.

## 1. Install hich

```
mamba create -n hich -c bskubi -c conda-forge -c bioconda hich
mamba activate hich
```

This creates a conda environment named `hich` and switches to it. Run
`mamba activate hich` again in each new terminal before you use hich.

## 2. Run the quick start

```
"$CONDA_PREFIX/share/hich/examples/quickstart/run.sh" my-first-run
```

`my-first-run` is the folder the quick start writes to. Use any name you like.

The script:

1. simulates a 950 kb genome (`ref/ref.fa`) and reads from four barcodes: three real cells
   and one near-empty barcode. This takes about a minute.
2. writes the sample sheet with `hich samplesheet`.
3. writes a short params file.
4. runs hich on them with `-profile small`, which caps every task at 2 CPUs and 4 GB.

The run is a single-cell Hi-C and methylation co-assay, like snm3C-seq. Its params file
holds only what has no default:

```yaml
input: samples.tsv
assay: hic_methylation
mode: single_cell
reference_fasta: ref/ref.fa
conversion_chemistry: CtoT
hook: read_name

# Coarser single-cell matrices than the default, for a 1 Mb genome.
scool_resolutions: [100000, 500000]

# The quick start's own reference cache, so that it leaves nothing in your home directory.
reference_cache: reference-cache
```

## 3. Read what the run says

When it starts, the run prints what it will do:

```
hich: hic_methylation, single_cell, paired-end (from the sample sheet)
  inputs:      1 file in 1 library; duplicates are marked within each library
  conversion:  CtoT, which read is CT detected from the reads
  reference:   ref/ref.fa
  building:    the FASTA index, the alnbase index, bwa-mem3's methylation index
               (not found beside the FASTA or in the reference cache; kept in
               my-first-run/reference-cache/ref.fa-793e4196db3ae810 for later runs)
  barcodes:    hook read_name
  cells:       at least 10000 non-duplicate read pairs (cells_min_reads)
  settings:    my-first-run/results/qc/run_settings.json
```

Three things happened automatically:

- **hich built the reference files.** The params file gives only the FASTA. hich built the
  FASTA index, the alnbase index and bwa-mem3's methylation index, and kept them in the
  reference cache, `reference-cache/` as the params file sets it. A later run on the same
  FASTA finds them there.
- **hich detected the conversion.** The params file does not say which read is C→T
  converted (standard directional vs. PBAT-like). hich measured it from the reads and printed `the reads show conversion_r1 = GA`.
- **hich chose the cells.** It kept the barcodes with at least 10,000 non-duplicate read
  pairs, the default `cells_min_reads`.

## 4. Look at the results

The results are in `my-first-run/results/`. Start with `qc/summary.tsv`, which has one row
per barcode. Some of its columns:

```
barcode     read_pairs  duplicates  contacts  cg_calls  cg_level  is_cell
lib1:cell0  14797       1782        12332     71440     0.8049    true
lib1:cell1  14619       1605        12351     69583     0.8075    true
lib1:cell2  14710       1694        12369     70294     0.8037    true
lib1:cell3  1691        187         1423      8208      0.7987    false
```

`lib1:cell3` is the near-empty barcode. It has too few read pairs, so it is not a cell, and
the per-cell files leave it out. `qc/cells.tsv` lists the three cells.

The final files:

| File | What it holds |
|---|---|
| `matrices/run.100000.scool`, `run.500000.scool` | contacts per cell, at 100 kb and 500 kb |
| `methylation/run.h5` | methylation calls per cell, for Amethyst |
| `matrices/run.mcool`, `run.hic` | contacts of all cells together (pseudobulk) |
| `methylation/run.CG.bedGraph` | CpG methylation of all cells together (pseudobulk) |
| `qc/` | QC tables, and `run_settings.json` with every setting the run used |

[Outputs](outputs.md) describes every file.

## 5. Run it again

Run the same command again. The second run reuses everything the first one finished,
through Nextflow's `-resume`.

## Next steps

- To run hich on your own reads, follow [Run your own data](run-your-data.md).
- Before a full-size run on a server, [set CPUs and memory](resources.md).
