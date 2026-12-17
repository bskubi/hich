# Run your own data

This guide takes you from your own reads to hich's results. Follow it after the
[quick start](quick-start.md), which installs hich.

## Before you begin

You need:

- **hich installed**, as in [step 1 of the quick start](quick-start.md#1-install-hich). Run
  `mamba activate hich` in each new terminal.
- **Your reads**, as FASTQ (gzipped or not), or as aligned BAM or CRAM.
- **The reference genome as one FASTA file**, the same assembly your reads come from. You can
  download one from UCSC, Ensembl or GENCODE, for example `hg38.fa` for human. hich builds every index it needs from it.
- **Your protocol's details**: whether it is Hi-C, methylation or both, bulk or single-cell,
  and for methylation which chemistry it uses.

In the commands below, `fastq/`, `samples.tsv`, `params.yaml` and `ref/genome.fa` are
placeholders. Replace them with your own folder and file names.

## 1. Write the sample sheet

```
hich samplesheet fastq/ --pattern '{library}_S{}_L{lane}_R{read}_001.fastq.gz' -o samples.tsv
```

The sample sheet lists your input files, one row per file, and says which library each comes
from. `hich samplesheet` finds the files under `fastq/` and writes `samples.tsv`. The
`--pattern` says how your file names give the library and which read is which. The one above
matches Illumina names such as `lib1_S1_L001_R1_001.fastq.gz`.

`hich samplesheet` then prints the rows per library. Check that each library it lists is a
real library. Duplicates are marked within a library, so a wrong library changes the
duplicate calls.

[Writing the sheet](config.md#writing-the-sheet) has more patterns and every option.

## 2. Write the params file

```
hich params bulk-methylation --input samples.tsv --reference ref/genome.fa -o params.yaml
```

The params file holds the run's settings. `hich params` writes it, starting from the example
closest to your protocol, here `bulk-methylation`:

| Example | Library |
|---|---|
| `bulk-hic` | bulk in situ Hi-C with a restriction digest |
| `micro-c` | bulk Micro-C (no restriction sites) |
| `bulk-methylation` | bulk WGBS or EM-seq |
| `bulk-taps` | bulk TAPS |
| `snm3c-seq` | single-cell Hi-C and methylation, one FASTQ pair per cell (plate-based) |

Set any other setting with `--set`. For example, for single-cell data whose barcodes are one
per input file:

```
hich params snm3c-seq --input samples.tsv --reference ref/genome.fa \
  --set hook=file pseudobulk=false -o params.yaml
```

`hich params` checks every setting against hich's own list. A misspelled name, a value of the
wrong type, a file that does not exist, or a required setting left unset stops it with a
message, before any run starts.

Then read `params.yaml`:

1. Check every commented line against your protocol. The examples are suggestions, not
   presets.
2. For single-cell data, check `hook`, which says where each read's cell barcode is. See
   [Barcodes](config.md#barcodes).

Leave the other settings at their defaults for a first run. The [settings
reference](config.md) describes every one.

## 3. Set CPUs and memory

- On a laptop with a small dataset, add `-profile small` to the command in the next step.
- On a server or cluster, write a config for your machine first. See [Set CPUs and
  memory](resources.md). The defaults use only a fraction of a large machine.

## 4. Run hich

```
hich run -params-file params.yaml -resume
```

`hich run` takes `nextflow run`'s options. Add `-c my.config` for your machine's config,
or `-profile small` on a laptop. `-resume` lets you run the same command again after a
failure or a change, and reuse what finished.

The run first prints what it will do: the assay, the inputs, the conversion, the reference
files it builds, and the cell threshold. Read it before the run gets far.

A few seconds later it prints how fast the work directory is, how much space it has, and the
node's CPUs and memory. It warns if any of these look too small for the run. See [What hich
checks when a run starts](resources.md#what-hich-checks-when-a-run-starts).

The first run on a genome builds bwa-mem3's index. That step needs a lot of memory: about
70 GB for a human genome, and about 140 GB for the methylation index a bisulfite or EM-seq
run uses. Later runs find the index in the reference cache. On a machine with less memory,
[use an index built elsewhere, or set `aligner: minibwa`](config.md#reference).

## 5. Check the results

The results are in `results/`.

1. **For methylation, check the conversion.** `qc/<input>.conversion_check.tsv` shows which
   conversion each read showed. If the run stopped with a conversion message, see
   [Conversion check](config.md#conversion-check).
2. **Read `qc/summary.tsv`.** It has one row per barcode, with reads, duplicates, contacts and
   methylation calls.
3. **For single-cell data, check the cells.** `qc/cells.tsv` lists the barcodes kept as cells.
   If the default threshold does not separate cells from background, change it as in [Choose
   thresholds from the QC tables](choose-thresholds.md).

[Outputs](outputs.md) describes every file.

## Details

- hich does no adapter or quality trimming. Read-end bias in methylation calls is handled by
  the `methylation_trim_*` settings, chosen from `qc/mbias.tsv`.
- Choosing whether alt, random or unplaced contigs are in the reference is up to you.
- One run handles one condition. Run hich once per condition.
- Use `hich run`, not `nextflow run hich`. Nextflow reads a bare name as a pipeline on
  GitHub, so `nextflow run hich` runs a downloaded copy, possibly an old one, instead of the
  one you installed. If it already has, `nextflow drop bskubi/hich` removes that copy.
