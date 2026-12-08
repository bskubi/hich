# Outputs

This page describes every file a run writes. Use it to find the file for a task, and to read
its columns. Everything is under the output directory, `results/` by default (Nextflow's
`-output-dir` changes it).

For most work you need only the final files in `matrices/` and `methylation/`, and
`qc/summary.tsv`.

## Layout

A single-cell Hi-C and methylation run, from the [quick start](quick-start.md):

```
results/
├── matrices/
│   ├── run.100000.scool        contacts per cell, one file per resolution
│   ├── run.500000.scool
│   ├── run.mcool               contacts of all cells together (pseudobulk)
│   └── run.hic
├── methylation/
│   ├── run.h5                  methylation calls per cell (Amethyst)
│   ├── run.cellInfo.txt        one summary line per cell (Amethyst)
│   └── run.CG.bedGraph         methylation of all cells together (pseudobulk)
├── qc/                         QC tables, and run_settings.json
├── bam/
│   ├── run.bam                 every read, aligned and duplicate-marked
│   └── run.bam.csi
├── hits/                       every methylation call, before filters
└── pairs/                      every contact, before filters
```

Which files a run writes depends on its assay and mode:

| File | Bulk | Single-cell | Assay |
|---|---|---|---|
| `matrices/run.mcool`, `matrices/run.hic` | yes | pseudobulk | Hi-C |
| `matrices/run.<resolution>.scool` | | yes | Hi-C |
| `methylation/run.<context>.bedGraph` | yes | pseudobulk | methylation |
| `methylation/run.h5`, `methylation/run.cellInfo.txt` | | yes | methylation |
| `qc/`, `bam/`, `hits/` | yes | yes | all |
| `pairs/` | yes | yes | Hi-C |

A co-assay writes the files of both assays. Pseudobulk files are made over the cells in
`qc/cells.tsv`, unless `pseudobulk: false`. A single-cell run in which no barcode passes the
cell thresholds writes no per-cell file.

## Contact matrices

Matrices hold `UU` contacts that pass every filter, with duplicates removed.

- **`run.mcool`** is a multi-resolution cooler file, at every resolution in
  `mcool_resolutions` (1 kb to 5 Mb by default). It holds raw counts, with balancing weights
  stored alongside for each method in `normalization` (SCALE by default). Open it with cooler,
  hictk, HiGlass or any tool that reads `.mcool`.
- **`run.hic`** holds the same matrices in Juicer's `.hic` format, for Juicebox.
- **`run.<resolution>.scool`** is a single-cell cooler file, one per resolution in
  `scool_resolutions` (50 kb to 1 Mb by default). Each cell is a cooler inside it, at
  `cells/<barcode>`. It is not normalised.

## Methylation tracks

- **`run.<context>.bedGraph`**, one per context in `methylation_contexts`. The first line is
  `#hich {...}`, which records the run (below). Each other line is one site:

    ```
    chr1	1143	1144	28.5714285714286
    ```

    The columns are the contig, the site's 0-based start and end, and the percentage of
    calls methylated. CG sites are reported on the plus-strand cytosine, with both strands
    added together.

- **`run.h5`** is an Amethyst H5 file, with a group per context and, inside it, one per
  cell. Load it with Amethyst.
- **`run.cellInfo.txt`** is Amethyst's cellInfo table: one line per cell, tab separated,
  with no header.

    ```
    lib1:cell0	1631675	14857	80.06	325715	1.99
    ```

    The columns are the barcode, all calls, CG sites, CG percent methylated, CH sites and CH
    percent methylated. The site columns count distinct positions covered.

## QC tables

Every QC table is a tidy, tab-separated file with a header: one observation per row, one
variable per column, ending in `count`. Every table has a `library` column. Tables counted per
barcode have a `barcode` column too. A bulk run's barcode is its library, so bulk and
single-cell runs have the same tables.

Everything is counted before any filter, except `filtered.tsv`. Contact tables count UU
contacts, except `contact_types.tsv`.

| Table | Grain (columns before `count`) | Use it to choose |
|---|---|---|
| `reads.tsv` | library, barcode, mapped, duplicate (read pairs) | `cells_min_reads` |
| `mapq.tsv` | library, MAPQ (mapped primary records) | `min_mapq` |
| `contact_types.tsv` | library, barcode, pair type, duplicate | pair types |
| `contact_cis.tsv` | library, barcode, duplicate, class (trans; cis <1, 1-10, 10-20, >=20 kb) | |
| `contact_distance.tsv` | library, orientation, distance (0.1 log10 bins), duplicate | `cis_min_distance`; P(s) |
| `contact_chroms.tsv` | library, chrom1, chrom2, duplicate | |
| `meth_calls.tsv` | library, barcode, context, methylated | |
| `mbias.tsv` | library, mate, offset from the 5′ end, context, methylated | trimming |
| `conversion.tsv` | library, CH calls, CH methylated (per read, capped at 30) | `methylation_max_ch_fraction` |
| `meth_cut_distance.tsv` | library, context, distance from the nearest cut site (-50 to 50; 0 is the first base after the cut), methylated | `methylation_fill_in` |
| `filtered.tsv` | library, barcode, modality, context, kept | every filter |
| `summary.tsv` | one wide row per barcode (below) | cells; depth |
| `cells.tsv` | library, barcode of every cell | per-cell outputs |

### summary.tsv

`summary.tsv` has one row per barcode, every barcode included:

| Column | Meaning |
|---|---|
| `read_pairs`, `mapped`, `duplicates`, `nondup_mapped` | read pairs (reads, if single-end): all, mapped, duplicates, and mapped non-duplicates |
| `contacts` | UU contacts that are not duplicates |
| `cis_fraction`, `cis_20kb_fraction` | the fraction of contacts that are cis, and cis at 20 kb or more |
| `cg_calls`, `cg_level`, `ch_calls`, `ch_level` | CG and CH calls, and the fraction methylated |
| `library_size` | the estimated number of distinct molecules in the library |
| `unique_2x`, `unique_10x` | the unique read pairs expected at 2 and 10 times the current depth |
| `is_cell` | whether the barcode passes the cell thresholds |

The library size comes from the Lander-Waterman model that Picard and samtools markdup use.
The mapped and non-duplicate mapped read pairs give the number of distinct molecules C, from

```
unique = C (1 - e^(-mapped / C))
```

The same curve gives the unique pairs at 2 and 10 times the depth. It assumes every molecule
is equally likely to be read. So it overestimates what deeper sequencing gains when PCR
favours some molecules.

### Per-input-file tables

These are written once per input file, named `<library>_<row>`:

| File | What it holds |
|---|---|
| `<input>.conversion_check.tsv` | the base composition of each read, and the conversion it showed. See [Conversion check](config.md#conversion-check). |
| `<input>.hook.tsv` | records in and out of the hook, and templates written |
| `<input>.overlap.tsv` | mate-overlap masking: templates, overlaps resolved, bases clipped, records dropped |

`markdup.txt` is samtools markdup's report for the run.

### run_settings.json

`qc/run_settings.json` holds every setting of the run, defaults included, the hich version,
and what the run detected: the endedness, the conversion, and where each reference file came
from.

## Stored tables

`hits/` and `pairs/` hold the run's calls and contacts before any filter, as Parquet files,
one per partition. They let you change filters and rebuild the outputs without re-calling.
Read them with DuckDB, pandas, polars or any Parquet reader.

- **`hits/hits_*.parquet`** holds one row per methylation call. Each row has its read
  (`qname`), alignment (`record_id`), cell (`CB`), position (`ref_name`, `refr_pos`), strand,
  context (`name`), read and reference base, base quality, MAPQ and flags, duplicate flag
  included. `hits/hits.manifest.json` records how alnbase wrote them.
- **`pairs/pairs_*.parquet`** holds one row per contact. Each row has both sides (`chrom1`,
  `pos1`, `strand1`, `chrom2`, `pos2`, `strand2`), the pair type, both MAPQs, the aligned
  span of each side, whether both sides are on one restriction fragment, and the duplicate
  flag.

Nothing in the run needs them after the final files are written. If you will not re-filter,
you can delete them once the run is complete. hich never deletes them itself.

## What each final file records

Each final file records the hich version and the settings that shaped it, as JSON with the
keys `hich` (the version) and `settings`. The settings are the run's own (assay, mode, endedness,
reference, conversion, hook, mask, regions, chromosomes) and the file's:

- the contact settings, for matrices;
- the methylation settings, for methylation files;
- the cell thresholds, for per-cell files.

Paths are recorded, not file contents.

| File | Where |
|---|---|
| `.mcool` | cooler's `metadata` attribute of each resolution, under `hich`: `cooler info run.mcool::resolutions/10000` |
| `.scool` | cooler's `metadata` attribute of the file and of each cell, under `hich` |
| Amethyst `.h5` | the root attribute `hich` |
| bedGraph | the first line, `#hich {...}`. bedGraphToBigWig, bedtools and IGV skip it. |
| `.hic` | nowhere: the format has no place for it. The `.mcool` beside it has the record. |

## Details

- **`reference/`.** With `reference_cache: none`, the reference files a run builds are
  published to `reference/` in the output directory, since there is no cache to keep them.
- **Intermediates.** The prepared per-file BAMs, the per-partition `.scool` files and the
  `.pairs` file stay in Nextflow's work directory.
- **How the tables are made.** Each partition writes counts, and combining partitions is a
  sum. Rates are computed after the sum. See [QC tables](architecture.md#qc-tables) in the
  architecture.
- **Library complexity, further.** preseq's extrapolation from the duplicate-count histogram
  would not overestimate deeper sequencing's gains under PCR bias. It is not built.
