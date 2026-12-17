# Settings reference

This page lists everything you give a hich run: the command line, the sample sheet and the
params file. Look up a setting here when you write or check a params file. To set up a
first run, follow [Run your own data](run-your-data.md) instead.

For a first run, set only the [required settings](#required) and leave the rest at their
defaults. The QC tables then show where a default does not suit your data. Values marked
*proposed* are defaults still to be confirmed.

## Command line

```
hich run -params-file run.yaml [-profile small] [--force] [--stop_after_qc] [-output-dir DIR] [-resume]
```

`hich run` runs the pipeline installed with hich, so the pipeline and the `hich` command are
the same version. It takes every `nextflow run` option. Do not use `nextflow run hich`:
Nextflow reads a bare name as a pipeline on GitHub, and runs a downloaded copy of
`bskubi/hich`, possibly an old one, instead of the one you installed.

| Option | Meaning |
|---|---|
| `-params-file` | The run's settings, described below. `examples/params/` has a starting file for common library types. |
| `-profile small` | Caps every task at 2 CPUs and 4 GB, for a laptop and small data. See [Set CPUs and memory](resources.md). |
| `--stop_after_qc` | Writes every QC table, then stops before any final file. See [Stopping and resuming](#stopping-and-resuming). |
| `-output-dir` | Nextflow's own option: where the outputs are published. The default is `results` in the launch directory. |
| `-resume` | Nextflow's own option: reuses every finished task whose inputs did not change. |
| `--force` | Runs even though the input reads do not match the declared conversion. See [Conversion check](#conversion-check). The mismatch is still reported in the QC tables. |

When it starts, a run prints what it will do:

- the assay, mode and endedness;
- how many files and libraries;
- the conversion, declared or to be detected;
- the reference files it builds;
- where barcodes come from, and the cell threshold.

The run writes everything it ran with to `qc/run_settings.json`. That is every setting,
defaults included, and what hich found for itself: the endedness, the detected conversion, and
where each reference file came from.

## Sample sheet

The sample sheet is a TSV with one row per input file:

```
library	fastq1	fastq2
lib1	reads/lib1_L1_R1.fastq.gz	reads/lib1_L1_R2.fastq.gz
lib1	reads/lib1_L2_R1.fastq.gz	reads/lib1_L2_R2.fastq.gz
```

Every row belongs to the run's one condition. `hich samplesheet` writes the sheet from
folders of reads. See [Writing the sheet](#writing-the-sheet).

| Column | Required | Meaning |
|---|---|---|
| `library` | yes | The library the file came from. Duplicates are marked only within a library, so files of one library (lanes, re-sequencing) share its name. |
| `fastq1` | one input per row | Reads (single-end), or read 1. |
| `fastq2` | | Read 2 (paired-end). |
| `interleaved` | | `true` if `fastq1` holds both mates. |
| `bam` / `cram` | one input per row | Aligned reads, used as they are (not realigned). |
| any other column | | Available to the hook as `read.row`. |

The rules:

- A row gives FASTQ or an aligned file, never both.
- An aligned file's contigs must be the reference FASTA's, since hich uses its alignments
  as they are.
- A misspelled column that hich recognises (`fastq_1`, `sample`, `R1`, …) stops the run with
  the name it expects.
- The endedness (`paired` or `single`) is what the FASTQ rows show. It is paired if every row
  has a `fastq2` or is interleaved, and single if none does. A sheet that mixes them stops
  the run.
- A sheet of BAM or CRAM rows only needs `endedness` in the params file.

**CRAM.** A CRAM that stores its reads as differences from a reference (the usual kind) is
decoded with the run's FASTA. So it must have been written with that FASTA. htslib checks
each slice's checksum, so a different FASTA stops the run rather than giving wrong bases. A
CRAM that stores its sequences (`no_ref`) or embeds its reference (`embed_ref`) decodes from
the file, whatever FASTA is given. Without the FASTA, `hich cram-reference` rebuilds it from
the CRAMs' headers. See [Use CRAMs without their FASTA](cram-reference.md).

**Read names.** hich appends `:f<row>` to every read name, after the hook has seen it. This
makes names unique across the run's files, because hich groups records by read name when it
partitions and builds contacts. The names in `run.bam`, the hit tables and the pairs carry
it.

### Writing the sheet

```
hich samplesheet fastq/ --pattern '{library}_S{}_L{lane}_R{read}_001.fastq.gz' -o samples.tsv
```

```
hich samplesheet fastq/ [more files or folders] --pattern PATTERN [--library TEMPLATE]
                 [-o samples.tsv] [--reference ref.fa] [--skip-unmatched] [--force]
```

`hich samplesheet` finds every FASTQ (`.fastq`, `.fq`, optionally `.gz`), BAM and CRAM under
the paths. It writes one row per input, with paths relative to the sheet when they are under
its folder. It then prints the rows per library and anything to check.

**Libraries are yours to give.** Duplicates are marked within a library, so a wrong library
column changes the duplicate calls:

- two libraries under one name: real reads are marked as duplicates;
- one library under two names: duplicates are left unmarked.

hich does not guess the library. Without a library for every row, `hich samplesheet` stops,
says why, and suggests a pattern from the first file's name.

`--pattern` says how the file names give the library. It uses the syntax of Python's
[`parse`](https://pypi.org/project/parse/) library, which is `str.format` in reverse:

```
--pattern '{library}_S{}_L{lane}_R{read}_001.fastq.gz'                  # Illumina (bcl2fastq, BCL Convert)
--pattern '{library}_{read}.fq.gz'                                      # SRR123_1.fq.gz
--pattern '{plate}/{well}_R{read}.fq.gz' --library '{plate}_{well}'     # one library per well
--pattern '{run}-{}/{name}.fastq.gz' --library '{run}_{name}'          # one library per file, run from the folder
--library lib1                                                          # one library for every file
```

- `{library}` is the library. `--library` instead builds it from other fields
  (`'{plate}_{well}'`), or names one library for every file.
- `{read}` is `1` or `2` (or `R1`, `R2`). FASTQ whose other fields all agree are read 1 and
  read 2 of one row. They must be in one folder unless the pattern has a `/`.
- Without `{read}`, each FASTQ is single-end, or interleaved if its first two records are
  mates. Paired and single-end FASTQ together stop `hich samplesheet`.
- `{}` matches anything and is not kept.
- Any other field (`{lane}`, `{well}`) becomes a sheet column, which the hook sees in
  `read.row`. `{lane:d}` matches digits only.
- Fields match as little as they can, up to the text that follows them. The pattern must
  match the whole file name, and `{library}` may hold `_`.
- With a `/`, the pattern matches as many of the path's last parts: one `/` matches the file
  name and its folder's name. That holds wherever the file is and whichever folders you
  give, so fields can come from folder names. `'R{read}/{library}.fq.gz'` pairs mates kept
  in `R1/` and `R2/`. Mates pair within the folder above the parts the pattern matches.
- To give several folders, list them or use a shell glob. For example, for run folders such
  as `451697-20261130_2136/` holding one FASTQ per well:

    ```
    hich samplesheet demultiplex/45*/ --pattern '{run}-{}/{name}.fastq.gz' --library '{run}_{name}'
    ```

    Each file is then its own library, named after its run and file, for example
    `451697_MS8A_MP.Z0001`.
- Index reads (`I1`, `I2`) are skipped. A FASTQ the pattern does not match stops
  `hich samplesheet`, unless you pass `--skip-unmatched`.
- Without `--pattern`, `--library NAME` gives every file one library. FASTQ whose names
  differ only in a read token are then paired. A read token is `R1`/`R2` or `1`/`2`, set off
  by `_`, `.` or `-`.

**BAM and CRAM** take their library from the pattern (`'{library}.cram'`) or `--library`.
Otherwise they take it from the header's read groups, when those name one library (`LB`).

- They must be aligned. An unaligned one stops `hich samplesheet`, which prints the
  `samtools fastq` command that turns it into FASTQ.
- It reports each file's endedness. A sheet of aligned files only needs `endedness` in the params
  file.
- It reports whether the records carry `CB` tags (`hook: tag`).
- With `--reference`, it checks every file's contigs against the FASTA's, by name, length
  and checksum (`@SQ M5`), and decodes CRAMs with it.

### Barcodes

Single-cell runs need a `hook` that says what each read's cell barcode is. Give a built-in
hook by name, or a Python file of your own:

| `hook` | The barcode |
|---|---|
| `read_name` | The read name's start, before the first `:` (`Z0001-ACGTTGCTCC-ATCTGCCA:1` gives `Z0001-ACGTTGCTCC-ATCTGCCA`). |
| `tag` | A `CB` tag already on the records of aligned input, written unchanged. Reads without one are dropped. |
| `file` | The input file's name, up to its first `.`: one cell per file. |
| a `.py` file | Whatever its `barcode(read)` function returns. |

hich writes each barcode as `<library>:<barcode>`, so barcodes reused across libraries stay
apart. The `tag` hook is the exception: one BAM can hold several libraries, so it writes the
tag unchanged. A bulk run needs no hook. Each library is its one barcode.

**Writing your own hook.** A hook file defines one function, which returns a read's barcode:

```python
# my_hook.py: the barcode joins the ba and bb tags, e.g. AACC_GGTT
def barcode(read):
    return f"{read.tag('ba')}_{read.tag('bb')}"
```

Then set `hook: /path/to/my_hook.py`. The function gets one read at a time, with:

| | |
|---|---|
| `read.name` | the read name, as sequenced |
| `read.tag("ba")` | a tag's value, or `None` if the read has no such tag |
| `read.file` | the input file's name, e.g. `MS8A_MP.Z0001.fastq.gz` |
| `read.row` | the input file's sample-sheet row, e.g. `read.row["library"]`, or a column of your own |
| `read.records` | the read's pysam records, for anything else |

Return the barcode as text, or `None` to drop the read. If your barcodes already name their
library, add the line `PREFIX_LIBRARY = False` to the file, and hich writes them unchanged.
The built-in hooks are in `hooks/`, one short function each, to copy.

Tags reach the hook only from BAM or CRAM input, since FASTQ carries none. hich sets its own
read group (`RG`) before the hook runs, so the input's read groups are not available to it.
A hook that must change records or the header defines `edit(records, ctx)` instead. See
[The record hook](architecture.md#the-record-hook-hich-edit).

## Params file

The params file is YAML and flat: one setting per line, named as in `main.nf`'s params block.
Settings that belong together share a prefix (`conversion_`, `methylation_`, `contacts_`,
`cells_`, …).

`hich params` writes one, starting from an example params file or from nothing, and checks
every setting against `nextflow_schema.json`:

```
hich params [EXAMPLE] --input samples.tsv --reference genome.fa [--set KEY=VALUE ...] [-o params.yaml] [--force]
```

- `EXAMPLE` is one of `bulk-hic`, `micro-c`, `bulk-methylation`, `bulk-taps` and `snm3c-seq`
  (`examples/params/`). Its comments are kept.
- `--set` takes values as YAML: `--set cells_min_reads=5000 contacts_enzymes='[DpnII]'`.
  `--set mask=` with no value comments the setting out.
- A setting already in the example, or commented out there, is replaced on its own line.
  Others are added at the end.
- Files (`input`, `reference_fasta`, `mask`, …) are written as absolute paths, so the run can
  start from any folder.
- An unknown setting, a value of the wrong type or outside its allowed values, a file that
  does not exist, or a required setting left unset stops it.

### Required

```yaml
input: samples.tsv                     # the sample sheet (above)
assay: hic_methylation                 # hic | methylation | hic_methylation
mode: single_cell                      # bulk | single_cell
hook: read_name                        # single_cell only: where barcodes come from (see Barcodes)

# Reference: the FASTA. hich finds or builds the rest (see Reference, below).
reference_fasta: ref/mm10.fa

# Conversion: methylation assays only.
conversion_chemistry: CtoT             # CtoT | mCtoT  (see Conversion, below)
```

### Reference

```yaml
reference_bwamem3_index:               # another bwa-mem3 index prefix, e.g. a lab's shared one
aligner: bwa-mem3                      # bwa-mem3 | minibwa
reference_minibwa_index:               # with aligner: minibwa, another minibwa index prefix
reference_cache:                       # unset: ~/.hich/references; none: no cache
```

Only the FASTA is required. For each other file it needs, hich looks beside the FASTA,
named after it, and then in the reference cache. Otherwise it builds the file and keeps it in
the reference cache for later runs (`workflows/reference.nf`).

| File | Beside the FASTA | Needed |
|---|---|---|
| the FASTA index | `<fasta>.fai` | always |
| the alnbase index | `<fasta>.aref` | always |
| bwa-mem3's index | `<fasta>.amb`, `.ann`, `.pac` and `.bwt.2bit.64` (CtoT: `.meth.amb`, `.meth.ann`, `.meth.pac` and `.meth.bwt.2bit.64` in place of `.bwt.2bit.64`, from `bwa-mem3 index --meth`) | when a sample-sheet row gives FASTQ |
| the restriction fragments, binned | `<fasta>.<enzymes>.digest.parquet` (`contacts_enzymes` sorted, joined by `_`, e.g. `hg38.fa.DpnII_HinfI.digest.parquet`) | Hi-C with `contacts_enzymes` |

hich builds each file only when the run needs it:

- contig sizes for Hi-C assays only;
- bwa-mem3's index only when a sample-sheet row gives FASTQ.

[bwa-mem3](https://bwa-mem3.readthedocs.io) is hich's default aligner
([decision 0009](decisions/0009-bwa-mem3.md)). A CtoT run needs its methylation index
(`bwa-mem3 index --meth`, which also writes the plain one). Every other run needs the plain
one. A `reference_bwamem3_index` that is set but incomplete stops the run rather than being
rebuilt.

Building the index takes a lot of memory: about 70 GB for a human genome, and about 140 GB
for its methylation index. On a machine with less, build it elsewhere and name it with
`reference_bwamem3_index`, or put its files beside the FASTA. See
[Set CPUs and memory](resources.md).

**`aligner: minibwa`** aligns with [minibwa](https://github.com/lh3/minibwa) instead. It
builds a human genome's index in about 8 GB, and its alignment tasks ask for less memory (12
GB, or 20 GB for CtoT). On the one library measured it took about three times as long to
align. Its index is `<fasta>.l2b` and `<fasta>.mbw`, or `<fasta>.meth.mbw` for CtoT
(`minibwa index --meth`). hich finds, builds and caches it the same way, and
`reference_minibwa_index` names another prefix. The two aligners' indexes have different
file names, so both can sit beside one FASTA or in its cache folder.

The run says what it takes from the cache and what it builds when it starts. Each index is
built once and found in the cache from then on.

**The reference cache** holds one folder per FASTA, named `<fasta name>-<hash>` after the
FASTA's content (SHA-256). The files in it have the names hich looks for beside the FASTA.

- A copy of the FASTA elsewhere finds the same folder. An edited FASTA gets a new one.
- `reference_cache` moves the cache, for example to project space a lab shares. Cluster
  home directories often have small quotas, and a human genome's indexes take 10-20 GB.
  `~/` is your home directory.
- `reference_cache: none` keeps no cache. What a run builds is then published to
  `reference/` in the output directory instead.
- Deleting a folder, or the whole cache, only means the next run builds its files again.

### Conversion

```yaml
conversion_chemistry: CtoT             # required for methylation assays
conversion_r1:                         # CT | GA: which conversion read 1 shows; unset: detected
conversion_r2:                         # CT | GA: read 2 (paired only); unset: the opposite of r1
```

You state the conversion as what the chemistry does to the reads, not by protocol name.
`conversion_chemistry` must be given. Which read shows which conversion is detected from the
reads unless you declare it. See [Conversion check](#conversion-check).

| Setting | Meaning |
|---|---|
| `conversion_chemistry: CtoT` | Unmodified C is read as T: bisulfite, EM-seq. |
| `conversion_chemistry: mCtoT` | Modified C is read as T: TAPS. |
| `conversion_r1: CT` | Read 1 is C-depleted and T-enriched. It carries C→T conversions. |
| `conversion_r1: GA` | Read 1 is G-depleted and A-enriched. It is the complement of a converted strand. |

Paired-end reads always have one `CT` read and one `GA` read. These examples are for the
documentation only, since hich never infers settings from a protocol name:

| Library | `conversion_r1` | `conversion_r2` |
|---|---|---|
| directional bisulfite or EM-seq (most WGBS kits) | `CT` | `GA` |
| PBAT-like, including snmC-seq and snm3C-seq | `GA` | `CT` |
| directional TAPS | `CT` | `GA` |

hich checks this itself. It counts C, T, G and A in the first 100,000 reads of each FASTQ.
The `CT` read has far fewer C than G, and the `GA` read far fewer G than C. For TAPS the
shift is small and shows mainly at CpG dinucleotides.

What hich does with each chemistry:

| Chemistry | bwa-mem3 | Read order given to bwa-mem3 | alnbase strand file | alnbase query file |
|---|---|---|---|---|
| `CtoT` | `--meth` (three-letter index) | the `CT` read first | `directional.toml` | CG/CH, read C = methylated |
| `mCtoT` | plain | the `CT` read first | `directional.toml` | CG/CH, read T = methylated (from the asTair validation `taps.toml`) |
| none (Hi-C only) | plain | natural order | `unconverted.toml` | contacts only |

With Hi-C, bwa-mem3 also gets `--hic -T 20`, or `--hic` alone for single-end reads. See
[architecture: Alignment](architecture.md#alignment).

**Pre-aligned input.** hich does not realign BAM or CRAM input, for example Ultima's own
alignment of sciMET data. Its strand file is `directional.toml`, which is right for
directional libraries whose FLAG follows the SAM specification. The conversion check
confirms that.

**Single-end `GA` reads** (`endedness: single`, `conversion_r1: GA`) are reverse-complemented
before alignment, so bwa-mem3 sees `CT` reads. That is allowed for `assay: methylation` only.
A Hi-C co-assay with single-end `GA` reads is refused, because reversing a read reverses its
contact orientations.

### Optional, with defaults

A setting shown without a value has no default. Leave it out to leave it unset.

```yaml
endedness:                             # paired | single; unset: from the sample sheet

# Methylation.
methylation_contexts: [CG]             # contexts written to outputs; any of CG, CHG, CHH, CH
methylation_min_base_quality: 20       # proposed
methylation_min_mapq: 30               # proposed; each record's own MAPQ
methylation_trim_r1_5p:                # read-end trimming: bases ignored at each end of each mate
methylation_trim_r1_3p:                # (single-end reads use r1); choose from qc/mbias.tsv.
methylation_trim_r2_5p:                # Unset ignores none.
methylation_trim_r2_3p:
methylation_max_ch_fraction: 0.5       # conversion filter (below); proposed; choose from qc/conversion.tsv
methylation_min_ch_calls: 3            # proposed; a read with fewer CH calls is not judged
methylation_fill_in:                   # bases dropped at each restriction cut site (fill-in, below);
                                       # unset: each enzyme's 5' overhang; 0 keeps them

# Contacts.
contacts_min_mapq: 30                  # proposed; per pair, least(mapq1, mapq2)
contacts_short_piece_length: 50        # proposed; a side aligned over fewer read bases is a short piece;
                                       # 0 turns the rule off
contacts_short_piece_min_mapq: 60      # proposed; minimum MAPQ of a short piece
contacts_cis_min_distance_inward: 1000      # +- pairs, bp; proposed; choose from qc/contact_distance.tsv
contacts_cis_min_distance_outward: 1000     # -+ pairs
contacts_cis_min_distance_same_strand: 0    # ++ and -- pairs
contacts_enzymes: []                   # restriction digests only, e.g. [DpnII] or [DpnII, HinfI] (Arima):
                                       # removes cis pairs with both sides on one restriction fragment
contacts_filter:                       # an SQL file of your own: a contact rule added to these, or
                                       # replacing them (see Custom contact rule, below)

# Both modalities.
mask:                                  # BED of regions removed from both modalities (e.g. a blacklist)
regions:                               # BED of the only regions kept in both modalities; unset keeps
                                       # the whole reference
chromosomes:                           # contigs kept in both modalities' final files, e.g. [chr1, chr2];
                                       # unset keeps every contig

# Cells: single_cell mode only; all measured before any filter.
cells_min_reads: 10000                 # non-duplicate mapped read pairs (reads, if single-end);
                                       # check it against qc/summary.tsv
cells_min_contacts:                    # UU contacts that are not duplicates
cells_min_cg_calls:                    # CG calls
cells_max_ch_level:                    # fraction of CH calls methylated (conversion)
cells_barcodes:                        # a file of allowed barcodes, one per line
pseudobulk: true                       # also the bulk outputs over all the cells together; false: only
                                       # the per-cell outputs (see Pseudobulk, below)

# Matrices.
mcool_resolutions: [1000, 2000, 5000, 10000, 20000, 50000, 100000, 200000, 500000, 1000000, 2000000, 5000000]
scool_resolutions: [50000, 100000, 200000, 500000, 1000000]
normalization: [SCALE]                 # hictk balance methods for .mcool/.hic: SCALE, ICE, VC; [] for none

# Tuning.
alnbase_shards_per_worker: 2           # alnbase query --shards-per-worker
```

List settings (`contacts_enzymes`, `chromosomes`, the resolutions, …) can only be given in the
params file. `--contacts_enzymes DpnII` on the command line stops the run, since a list cannot
be given as one word.

CPUs and memory are not params-file settings. See [Set CPUs and memory](resources.md).

## Notes on the settings

Read the note for a setting before you change it from its default. Two rules hold for every
run:

- Duplicates are always removed, and matrices hold `UU` pairs only.
- Filter defaults are fixed. hich never derives thresholds from a run's own data, and
  `cells_min_reads` too is a fixed number. The QC tables show the distributions each
  threshold acts on. You can choose different values and re-run from the stored pairs and
  hits.

### Restriction fragments

`contacts_enzymes` takes enzyme names as `cooler digest` knows them (Biopython's names). hich
digests the reference once per enzyme and removes a cis pair whose two sides are on one
fragment. Leave it unset for digests without restriction sites, such as Micro-C. The cis
distance filter removes most of these pairs anyway. The fragment filter catches the ones
longer than the distance minimums.

### Fill-in

Before ligation, most Hi-C protocols fill in the 5' overhang each enzyme leaves (Klenow,
often with biotin-dCTP). Those bases are made in the tube. So their methylation calls report
the nucleotides used, not the genome: usually unmethylated, or methylated with 5-methyl-dCTP.
For DpnII the junction reads `GATC|GATC`, and the C of the CpG it creates is a filled-in base
on both strands.

With `contacts_enzymes` set, a co-assay drops every call on `[cut, cut + overhang)` of each
cut site, on both strands. The overhang is:

- 4 bases for DpnII and MboI;
- 3 for HinfI and DdeI;
- none for blunt cutters and 3' overhangs (NlaIII), which are not filled in.

`methylation_fill_in` sets another width for every cut site. 0 keeps the calls, for a
protocol without fill-in.

`qc/meth_cut_distance.tsv` shows the effect before any filter. It gives methylation by
distance from the nearest cut site. Filled-in bases show as a dip (or a rise) at 0 to the
overhang.

Details:

- A site that was not cut loses those calls too, about 1.5% of positions for a 4-cutter.
- The aligner can push a junction a base or two into the duplicated site, so some
  filled-in bases land just outside the window. `qc/meth_cut_distance.tsv` shows how many.

### Contexts

`methylation_contexts` sets what the outputs contain. CG is the default. Only the selected
contexts are written. The CH queries run whenever the conversion filter is on, even for a
CG-only output, because the filter is computed from CH calls.

### Conversion filter

This filter catches reads whose chemistry did not behave. A read fails if it has at least
`min_ch_calls` CH calls and the fraction called methylated exceeds `max_ch_fraction`. A read
with fewer CH calls is not judged. In mammalian cells non-CG methylation is low outside
neurons, so a high CH level marks a technical failure:

- `CtoT` (bisulfite, EM-seq): CH read as C means unconverted, so a high fraction is
  **under-conversion**.
- `mCtoT` (TAPS): CH read as T means converted although unmodified, so a high fraction is
  **over-conversion** or damage.

The filter is written once and means the same for both chemistries, because alnbase-agg
counts "methylated" by meaning, not by read base. It uses alnbase-agg's
`read_fails('mCH', 'ratio', '>', t)`.

### Cells

All barcodes are called and stored, and all are listed in the QC tables. The `cells`
thresholds decide which barcodes are written to `.scool`, Amethyst H5 and cellInfo. A cell
reaches `min_reads` and passes every other threshold that is set. All of them are read from
`qc/summary.tsv`, so all are measured before any filter. `qc/cells.tsv` lists the cells.

`min_reads` defaults to 10,000, a starting point. Sensible values differ by protocol and
depth. Check it against `qc/summary.tsv`, which lists every barcode, and change it if the
cells and the background are not separated there. See [Choose thresholds from the QC
tables](choose-thresholds.md). A run in which no barcode passes says so and writes no per-cell
file.

### Mask

`mask` is a BED file of regions to remove. Contacts with either side in a region, and calls
in a region, are filtered out. The BED is 0-based and half open, as every BED is. Columns
after the third and comment lines are ignored, and intervals may overlap.

### Regions

`regions` is a BED of the only regions kept, read as the mask is. hich adds everything
outside them to the mask. So a contact is kept only if both sides are in a region, and a call
only if it is in one. A contig with no region is removed whole. With both set, what is kept
is inside the regions and outside the mask.

### Custom contact rule

```sql
CREATE OR REPLACE VIEW pairs_judged AS
SELECT * REPLACE (kept AND least(mapq1, mapq2) >= 40 AS kept)
FROM pairs_judged_hich;
```

`contacts_filter` names an SQL file of your own, like the one above, which adds a rule. hich
reads it after its own contact filters (`sql/contacts_selected.sql`).

- The file redefines the view `pairs_judged` from `pairs_judged_hich`. That holds every
  stored contact, with the columns of `pairs/*.parquet`, and hich's verdict in `kept`.
- Every count in `qc/` and every matrix reads `pairs_judged`, so they follow the rule.
- Setting `kept` outright, without `kept AND`, replaces hich's filters.
- [`assets/contacts_filter.sql`](https://github.com/bskubi/hich/blob/main/assets/contacts_filter.sql)
  is the default, which changes nothing, and the example to copy.

### Pseudobulk

A single-cell run also writes the bulk outputs over all its cells together: `run.mcool` and
`run.hic`, and a `run.<context>.bedGraph` per context, beside the per-cell files. They are
made as a bulk run's are, from the same settings (`mcool_resolutions`, `normalization`,
`methylation_contexts`) and the same filters. They use the cells in `qc/cells.tsv`, and
barcodes that are not cells are left out. `pseudobulk: false` writes only the per-cell
outputs.

### Resolutions

Matrices use the 1–2–5 series. Bulk `.mcool` and `.hic` go from 1 kb to 5 Mb. `.scool` is
coarser, from 50 kb to 1 Mb, with one file per resolution, because single cells have few
contacts per bin.

## Conversion check

Before alignment, hich measures the conversion of every methylation input. You can skip this
section unless a run stops with a conversion message.

For each FASTQ, hich counts bases in the first 100,000 reads of each read. For a pre-aligned
file, it counts the reads restored to sequencing orientation with `samtools fastq`. It then
decides which conversion each read shows:

- `CtoT`: a `CT` read is C-depleted relative to G (fewer than 0.9 C per G). A `GA` read is
  G-depleted relative to C.
- `mCtoT`: only methylated C is converted, so the overall composition barely moves. hich
  estimates the fraction of CpGs converted instead, by the formula below. At least 0.3 is a
  `CT` read, and at most -0.3 a `GA` read.

```
cpg_converted = (TG - CA) / (|TG - CA| + CG)
```

A converted CpG reads `TG` in a `CT` read and `CA` in a `GA` read, while unconverted DNA has
as many `TG` as `CA`. So the `TG` excess over `CA` counts converted CpGs, and the `CG` left
counts unconverted ones. `cpg_converted` is positive in a `CT` read and negative in a `GA`
read. Mammalian DNA, with 60-80% of CpGs methylated, gives about ±0.7. A sample with under
about a third methylated is `unclear` and must declare its conversion. The threshold is set a
priori for mammals and is to be checked on the first real TAPS data.

What hich does with the result:

- **Not declared** (`conversion_r1` and `conversion_r2` left out). Every read must show a
  conversion clearly: paired reads one `CT` and one `GA`, and every input file the same one.
  hich then uses it and says so (`the reads show conversion_r1 = GA`). Otherwise the run
  stops before alignment, gives the measured composition and asks you to declare the
  conversion. That usually means `conversion_chemistry` is wrong, or the reads are not
  converted at all.
- **Declared.** On a mismatch, the run stops before any alignment, giving the measured and
  expected composition. `--force` lets the run continue. For `mCtoT`, a read that shows
  neither conversion is `unclear`, not a mismatch. The run continues, and the table says so.

Either way, the measured composition and what each read showed are written to
`qc/<input>.conversion_check.tsv`. Declaring either of `conversion_r1` and `conversion_r2`
declares both, since paired reads always have one of each.

## Stopping and resuming

| Stop point | Stops after | Before | Used to decide |
|---|---|---|---|
| `stop_after_qc: true` | calling, contact extraction and all QC tables, combined across partitions | any final file (`.mcool`, `.hic`, `.scool`, bedGraph, Amethyst H5) | `cells_min_reads`, and any filter values to change |

`stop_after_qc` writes every QC table and no final file. To continue, edit the params file
and run the same command again with `-resume`. [Choose thresholds from the QC
tables](choose-thresholds.md) walks through it.

## Details

- **What each step does** with these settings is in the [architecture](architecture.md).
- **Where settings are declared.** Every setting is declared, with its type, default and a
  one-line description, in the `params` block of `main.nf`. That block is the reference.
  This page explains the settings.
- **How settings are checked.** Nextflow checks the params file against the block before any
  work starts. An unknown setting, a value of the wrong type, a missing required setting or an
  input file that does not exist stops the run with a message naming it. `main.nf` then
  checks what the block cannot express: allowed values, and settings required only for some
  assays. `workflows/inputs.nf` checks the sample sheet.
- **Schema.** `nextflow_schema.json` lists the same settings with their allowed values and
  ranges, for launch forms such as Seqera Platform's.
- **Editor support.** In the editor, the Nextflow VS Code extension shows each setting's type,
  default and description on hover. It completes `params.` names, and marks a misspelled or
  mistyped setting before a run.
- **The reference cache, further.** Hashing a genome takes seconds. It is done only when
  something is missing from the settings and the FASTA's folder, and only once per FASTA:
  `fingerprints.tsv` in the cache remembers it by path, size and modification time. The copy
  into the cache runs on the machine that launched the run.
- **Two runs building the same reference at once** each build it, since nothing in the cache
  says a build is under way. The first to finish fills the cache. The other leaves those
  files as they are, so `-resume` of the first run still reuses its tasks.
- **Building bwa-mem3's index.** bwa-mem3 builds it in memory and has no smaller-memory
  way. By its own estimate it needs about 24 bytes per base, or 48 for the methylation
  index: 122 GiB for a mouse methylation index, which took 5 minutes on 32 CPUs. hich asks
  for that plus a margin. With less, bwa-mem3 stops at once and says how much it needs. A
  CtoT run builds only what methylation alignment reads (`--meth --meth-only`). See
  [Set CPUs and memory](resources.md).
- **Building minibwa's index** (`aligner: minibwa`). hich builds it with minibwa's fast
  algorithm when the task's memory holds about 20 bytes per base, or 40 for the methylation
  index. With less it uses the low-memory one (`-l`): about 46 minutes and 8.4 GB for hg38.
- **Options with `aligner: minibwa`.** `--meth`, `--hic` and `-5` as for bwa-mem3, with
  `-s 20 -m 20` in place of `-T 20` for paired-end Hi-C
  ([decision 0007](decisions/0007-minibwa.md)).
- **Not hich's responsibility.**
    - Choosing whether alt, random or unplaced contigs are in the reference.
    - Adapter or quality trimming. hich does no trimming. Read-end bias in methylation calls
      is handled by `methylation_trim_*`.
