# Changelog

## Unreleased

### Changed (2026-12-16)

- **bwa-mem3 0.19 is hich's default aligner, and minibwa the alternative**
  ([decision 0009](docs/decisions/0009-bwa-mem3.md)). The new `aligner` setting takes
  `bwa-mem3` (the default) or `minibwa`, which runs as before. bwa-mem3 serves every assay: `--meth` for CtoT,
  `--hic` for Hi-C (`--hic -T 20` for paired-end reads), `-5` otherwise. On 8 million
  single-end bisulfite reads and a mouse genome it aligned about three times as fast.
  - `reference_bwamem3_index` names a bwa-mem3 index, as `reference_minibwa_index` names
    minibwa's. hich finds, builds (`BWAMEM3_INDEX`) and caches bwa-mem3's index as it does
    minibwa's. A run reads only its own aligner's index, so the first run on each genome
    with the new default builds one.
  - Building bwa-mem3's index needs much more memory than minibwa's: about 24 bytes per
    base, or 48 for the methylation index (about 70 and 140 GB for a human genome). bwa-mem3
    has no smaller-memory build. `BWAMEM3_INDEX` asks for that much. On a machine without
    it, set `aligner: minibwa` or use an index built elsewhere.
  - With bwa-mem3 `PREP_FILE` asks for 16 GB, or 32 GB for CtoT (12 and 20 GB with
    minibwa): the index is larger.
  - In CtoT runs with bwa-mem3 the split pieces of a read are flagged secondary (`0x100`) and hard-clipped
    in `run.bam`, where minibwa flagged them supplementary. Records also carry bwa-mem3's
    `XR`, `XG` and `XM` tags, which hich does not read.
  - The conda package depends on bwa-mem3 (bioconda) as well as `bskubi::minibwa`.

### Fixed (2026-12-14)

- `CACHE_REFERENCE` leaves a file that is already in the reference cache, and copies under a
  temporary name of the task's own. Two runs that built the same reference at once shared
  one temporary name, which could fail the second run and leave a half-written file in the
  cache for a while. The second copy also gave the files new modification times, so
  `-resume` of the first run aligned again.

### Added (2026-11-30)

- `packaging/conda/hictk/`: a conda recipe for hich's hictk, bioconda's hictk 2.2.0 recipe
  plus the `.hic` I/O patch (`hictk convert` 16 s against 245 s on a 1M-pair `.mcool`,
  same matrices) and without telemetry; HDF5 held below 2.0, and built to conda-forge's
  pinning so that it installs beside pyarrow. Published as `bskubi::hictk=2.2.0=*hich*`;
  `docs/development.md` installs it from there.

### Added (2026-12-07)

- `packaging/conda/minibwa/`: bioconda's minibwa recipe at r429 (`18bd00a`, v0.7 and the
  fixes after it), published as `bskubi::minibwa=0.7=*r429*`.
- Each final file records the hich version and the settings that shaped it
  (`bin/record_settings.py`): cooler's `metadata` attribute in `.mcool` and `.scool`, a
  root attribute in Amethyst `.h5`, a `#hich` first line in bedGraphs; `.hic` has no place
  for it. The version is `manifest.version` in `nextflow.config`, also in
  `qc/run_settings.json`; `tests/test_version.py` keeps it equal to the package's.
- `regions`: a BED of the only regions kept in both modalities, added to the mask as its
  complement (`sql/regions_mask.sql`).
- `contacts_filter`: an SQL file of the run's own that redefines `pairs_judged` from hich's
  verdict (`pairs_judged_hich`), so the counts and matrices follow it;
  `assets/contacts_filter.sql` is the default and the example.
- The `mCtoT` conversion check now measures `cpg_converted`, (TG - CA) / (|TG - CA| + CG),
  the fraction of CpGs a read shows converted: at least 0.3 either way is called (about
  ±0.7 expected for mammals, a priori). It replaces the TG/CA ratio margin of 1.1, which a
  typical mammalian sample barely reaches. A declared `mCtoT` conversion is now checked: a
  clear mismatch stops the run, a read showing neither is `unclear` and does not.
- Pseudobulk: a single-cell run also writes the bulk outputs (`run.mcool`, `run.hic`, a
  bedGraph per context) over its cells together, from the bulk settings; `pseudobulk:
  false` turns it off. The bulk SQL (`contacts_pairs.sql`, `meth_bedgraph.sql`) now reads
  `qc/cells.tsv`, which in a bulk run lists every library.
- Library complexity in `qc/summary.tsv`: `library_size`, the distinct molecules estimated
  from the mapped and duplicate read pairs (Lander-Waterman, as Picard and samtools markdup),
  and `unique_2x`, `unique_10x`, the non-duplicate pairs expected at 2 and 10 times the depth.
- Fill-in filter: a co-assay with `contacts_enzymes` drops the methylation calls on each cut
  site's fill-in bases, `[cut, cut + overhang)` on both strands, which report the fill-in
  nucleotides rather than the genome. The width is each enzyme's 5' overhang (Biopython; 0
  for blunt and 3' overhangs); `methylation_fill_in` sets another, 0 keeps the calls.
  `qc/meth_cut_distance.tsv` counts calls by distance from the nearest cut site, before any
  filter. The simulator ligates at cut sites after a fill-in (`--fill-in`,
  `--fill-in-methylated`); `bulk_pe_ctot_co_fill_in` and `_kept` test the filter on and off.
- `nextflow_schema.json`: every setting as a JSON schema (nf-schema's format), grouped as in
  the params block, with allowed values and ranges, for the Seqera Platform launch form and
  other tools that read one. The params block stays the source and hich does not load the
  nf-schema plugin: its own checks run at launch. `tests/test_schema.py` keeps the two in
  agreement and checks the test datasets' params against the schema.
- `hich run`: runs the pipeline installed with hich (`share/hich`), or the checkout in a
  development install; nextflow run's options follow it.
- `packaging/conda/hich/`: hich's conda package, the `hich` command and the pipeline,
  depending on every tool a run calls (hictk, minibwa, alnbase and alnbase-agg from
  `bskubi`): `mamba create -n hich -c bskubi -c conda-forge -c bioconda hich`.

### Added (2026-12-08)

- `hich params`: writes a params file from an example (`bulk-hic`, `micro-c`,
  `bulk-methylation`, `bulk-taps`, `snm3c-seq`) or from nothing, with `--input`,
  `--reference` and `--set KEY=VALUE`, and checks every setting against
  `nextflow_schema.json`: names, types, allowed values, limits, that files exist, and the
  required settings. Files are written as absolute paths. PyYAML is a dependency.
- A documentation website built with MkDocs (`mkdocs.yml`, `.readthedocs.yaml` for Read the
  Docs), arranged as a tutorial (`quick-start.md`), how-to guides (`run-your-data.md`,
  `resources.md`, `choose-thresholds.md`, `cram-reference.md`), reference (`config.md`, and
  the new `outputs.md`, every output file and its columns) and explanation (architecture,
  decisions). `config.md` keeps every setting; its resources, CRAM-reference and outputs
  sections moved to their own pages. The README is a short front page.
- `tests/check.py`: the complexity check reads the summary's empty columns (a library with no
  duplicates) as numbers, the bedGraph check reads levels as decimals (it read 33.33 as 33
  when the sampled rows were whole numbers), and a bedGraph difference prints examples.

### Added (2026-12-09)

- `NODE_CHECK`: a task at the start of every run measures the work directory's write speed,
  small-file speed and free space, and the node's CPUs and memory, and prints them on one
  line. It warns when the work directory is slow (under 100 MB/s or over 0.5 ms per small
  file) and asks whether a faster scratch drive is available; when its drive has less free
  than 8 times the inputs; and when `PREP_FILE`, as the config sets it, asks for under half
  the node's CPUs (inputs over 1 GB), less memory than alignment needs, or more than the
  machine has. `lib/NodeCheck.groovy` reads the request from the config.
- `docs/resources.md`: where to put the work directory (`-w`, `workDir`), and what hich
  checks when a run starts.

### Fixed (2026-12-10)

- A DuckDB step that was stopped left DuckDB's temp files in its task folder: a `METH_BULK`
  task Nextflow killed left 965 GB in the work directory. Every step that runs `alnbase-agg`
  now removes its `duckdb_tmp` folder when its script ends, also when Nextflow stops it
  (`cleanTemp()` in `modules/local/common.nf`). A process killed outright (signal 9) still
  cannot.
- The single-cell CH outputs needed about six times the size of the hits in scratch space
  while they ran, because each sorted every site in one query. alnbase-agg 0.9.2, now
  required, writes the bedGraph one contig at a time and the Amethyst file one range of
  cells at a time. On 200 million synthetic calls (2.2 GB of hits) the peak fell from 12.0
  to 1.1 GB for the CH bedGraph and from 12.2 to 1.8 GB for the Amethyst CH group, and both
  ran faster (278 to 180 s, 388 to 340 s). The bedGraph is the same file; the Amethyst file
  holds the same rows.
- Amethyst H5: two rows of one cell at one position (a context counted per strand, covered
  on both) now come in a fixed order, plus strand first. Their order used to vary from run
  to run.

### Fixed (2026-12-09)

- `METH_SC` and `METH_BULK` ran out of memory on large runs (a single-cell mouse sciMET run,
  55 GB of hits, failed at 12 and at 48 GB). The region mask was a correlated subquery,
  which DuckDB runs by first collecting every distinct (contig, position) of the input,
  with or without a mask. `mask.sql` now gives `mask_lists`, the intervals per contig and
  1 Mb bin, which `meth_common.sql` and `contacts_selected.sql` join; `masked()` takes the
  joined intervals. On 30 million calls at distinct positions the query's peak fell from
  1.3 GB to 0.2 GB, and the single-cell methylation script on 30 million calls, which
  failed after spilling the 4 GB of disk free, finishes. Same masked positions, on DuckDB
  1.5.6 and 2.0.
- With the mask fixed, the same run's CH bedGraph still ran out of memory at 48 GB. Each
  methylation output counted its sites and then sorted or summed them in one query, which
  DuckDB could not spill. Fixed in alnbase-agg 0.9.0, now required: each format counts its
  sites once into a table, and `alnbase-agg run` keeps its database in a file in the task's
  DuckDB temp folder, deleted at the end, so the table can spill. The bedGraph also counts the
  run as one block, since it sums over cells. On 200 million synthetic single-cell calls
  (2.2 GB of hits), the CH bedGraph, the Amethyst H5 and the cellInfo failed at 2 GB and now
  finish. The bedGraph and the Amethyst H5 hold the same values as before.
- The same run (10.8 billion calls) then ran out of memory at 48 GB in the Amethyst CH file.
  DuckDB splits a count that does not fit in memory into at most 256 parts and must hold a
  whole part in memory to finish it; with about one site per call, several parts at once
  filled the limit. alnbase-agg 0.9.1, now required, counts the sites one contig at a time,
  and the reads that fail the conversion filter are stored once in a table
  (`sql/meth_common.sql`). On the 200 million synthetic calls, the Amethyst CH file and the
  cellInfo failed at 1000 MB with 8 threads (the cluster run's memory per call) and now
  finish, as do the Amethyst CG file and the CH bedGraph. At 400 MB the cellInfo finishes
  and the Amethyst CH file fails in its sort.
- The cellInfo's `all_calls` counted each CH call twice: it summed the relations' calls, and
  a CH call is in both mCH and mCHG or mCHH. alnbase-agg 0.9.0 counts the calls themselves,
  once each, however the relations overlap.

### Changed (2026-12-09)

- A DuckDB step that stops at its memory limit (exit 1, `Out of Memory Error`) runs again with
  more memory, as a task killed for its memory does. It used to stop the run: a single-cell
  mouse methylation run's `METH_SC` stopped at 12 GB.
- `tests/run.py` writes under the folder `HICH_TEST_WORK` names, when set, in place of
  `tests/work/`.

### Changed (2026-12-08)

- Runs no longer warn `Type checking found 11 error(s)`: Nextflow's checker rejected
  `task.memory` passed to `aggRun` as a `MemoryUnit`; it now takes megabytes.
- The docs and `examples/configs/slurm-launch.sh` run hich with `hich run`, not
  `nextflow run hich`, which Nextflow reads as the GitHub pipeline `bskubi/hich` and runs
  from a downloaded copy, possibly an old one, instead of the installed pipeline.
- Hooks: a hook file can define just `barcode(read)`, which returns a read's barcode
  (`read.name`, `read.tag(...)`, `read.file`, `read.row`, `read.records`) or `None` to
  drop it. hich sets `<library>:<barcode>` on every record of the read. The built-in
  hooks are one such function each. `edit(records, ctx)` still works for hooks that
  change records or the header. `PREFIX_LIBRARY = False` in a hook file writes its
  barcodes unchanged, as the built-in `tag` hook does. Dropped reads are counted as
  `reads_dropped`.
- `hich params`: repeated `--set` options add up (only the last one used to count); the
  example's own files are checked and written as absolute paths too; a gzipped
  `reference_fasta` stops it, as it now stops a run, with the `gunzip` advice.
- The cached restriction digest joins its enzymes with `_`, not `+`
  (`hg38.fa.DpnII_HinfI.digest.parquet`). A digest cached under the old name is not read,
  and is rebuilt once under the new one.
- The co-assay is `assay: hic_methylation`, not `hic+methylation`, so the value needs no
  escaping in a regex, a shell or a file name. A params file with the old value stops the
  run, naming the allowed values.
- `hich samplesheet`: a pattern with `/` matches the last parts of each file's path, as many
  as it has, wherever the file is and whichever folders are given. Fields can come from
  folder names when the folders are listed or globbed, e.g. `demultiplex/45*/` with
  `--pattern '{run}-{}/{name}.fastq.gz' --library '{run}_{name}'`. It used to match the
  path below the folder given.
- DuckDB 2.0 support. DuckDB 2.0 binds a macro's body when the macro is created, and could
  not bind `fragment()` in `sql/contacts_selected.sql`, so every Hi-C run failed in
  `FILTERED` with "Unimplemented type for min/max aggregate". Its parameters are now typed.
  The quick tier gives identical results on DuckDB 1.5.6 and 2.0.0. The conda package
  requires `python-duckdb >=1.5.6,<2.1`, so a later DuckDB cannot be installed untested.
- The `layout` setting is now `endedness` (`paired` or `single`): in the params file, the
  schema, `qc/run_settings.json` and the settings each final file records. A params file
  that still says `layout` stops the run as an unknown setting.
- hich's conda packages (hich, hictk, minibwa, alnbase, alnbase-agg) are on the `bskubi`
  channel, not `omictools`: `mamba create -n hich -c bskubi -c conda-forge -c bioconda hich`.

### Changed (2026-12-07)

- The cached restriction digest is now `<fasta>.<enzymes>.digest.parquet`, with each bin's
  cut sites and fill-in lengths; an older `.fragments.parquet` is no longer read, and is
  rebuilt once under the new name.
- `biopython` is a dependency of the conda package: `cooler digest` needs it, and bioconda's
  cooler does not install it.

- `docs/development.md` installs alnbase, alnbase-agg and minibwa from the `bskubi`
  channel (alnbase's recipes are in the alnbase repository, `packaging/conda/`) rather than
  building them from source: the environment is one `micromamba create` and hich's
  `pip install -e .`.

### Fixed (2026-12-07)

- `-resume` after a run that built reference files reran every task: that run's tasks
  read the files where they were built, later runs from the reference cache. Tasks now read
  the cached copies in the building run too.

- DuckDB 2.0 (conda-forge's current) removed the `x -> ...` lambda syntax; the two lambdas
  in `sql/contacts_selected.sql` and `sql/qc_sum.sql` now use `lambda x: ...` (DuckDB
  1.3 and later).

### Changed (2026-11-18 cleanup)

- Settings removed: `barcode_tag` (it only ever worked as `CB`, which the SQL reads by name;
  remapping a tag is a hook's job), `overlap_keep` (always `r1`), `reference_aref` and
  `reference_chrom_sizes` (found beside the FASTA or in the reference cache, or built).
  `stop_after: qc` is now `stop_after_qc: true`.
- Contig sizes are no longer a reference file: hictk and `cooler digest` take them from the
  FASTA index.
- The built-in hooks moved from `examples/hooks/` to `hooks/`.
- The reference lookup moved out of `main.nf` into `workflows/reference.nf`; the declared
  conversion and the startup summary into `workflows/inputs.nf`; the modules share one
  `aggRun` (`modules/local/common.nf`); `hich edit` and `hich tag` share one grouping check
  (`src/hich/grouping.py`).
- Tests: a quick tier (`tests/run.py --quick`); the real-data assets and the bwa and bwameth
  indexes left the repository (`~/hich_test_data/`); `.gitignore` no longer drops
  `tests/assets/mask.bed` and `barcodes.txt`.
- Docs: `features.md` lists only what is still to do (what is built is below); the headway
  diagram (`docs/headway/`) was removed; `CITATIONS.md` filled in.
- Second pass: `hich edit` and `hich tag` lose `--barcode-tag` (always CB) and share their
  header and counts code (`src/hich/output.py`); ALNBASE_QUERY and QC_COMBINE take plain
  inputs instead of settings records that carried constants; the SQL views `pair_kept` and
  `call_kept` are now `pairs_judged` and `calls_judged`; stale comments fixed.

## The rebuild (2026-10 to 2026-11)

What was built in rebuilding hich, by part of the pipeline, moved here from
`docs/features.md` (which now lists what is still to do). The decisions behind it are in
`docs/decisions/`.

### 0. Code principles

- [x] [py] Package skeleton: one file per tool, `argparse` from the standard library; dependency `pysam` only (and `cooler` for tests only)
- [x] [nf] Every tool command and its flags written out in a module's `script:` block; no wrapper scripts
- [x] [sql] Each SQL file readable on its own: a header comment listing its variables and inputs; parameters as DuckDB variables, never built by string assembly

### 1. Configuration and inputs

- [x] [py] Tags hich adds: `CB` (barcode, by the hook), uppercase
- [x] [py] Read names made unique across a run's files: `hich edit` appends `:f<row>` after the hook (`hich tag` without a hook)
- [x] [py] `hich tag`: bulk runs without a hook skip `hich edit` and its hook machinery; one loop writes the library as `CB`, the suffix, the grouping check and the counts (11 s per 1M pairs against 20 s); `hich edit` now requires `--hook`
- [x] [nf] Built-in hooks by name (`read_name`, `tag`, `file`); a single-cell run without a hook stops
- [x] [nf] `layout` from the sample sheet when unset (a mix stops the run; BAM-only sheets need it set)
- [x] [nf] Sample-sheet column hints: `fastq_1`, `sample`, `R1`, … stop the run naming the column hich expects
- [x] [test] No hook in single-cell mode, a misspelled column, layout left to the sheet (single- and paired-end)
- [x] [nf] Typed `params` block in `main.nf` (replaces nf-schema for the params file): names, types, defaults and required settings checked at launch; no default for `conversion_chemistry` (methylation assays must state it); `conversion_r1`/`conversion_r2` detected when not declared

### 2. Stage 1: per input file

- [x] [nf] Base counts over the first 100,000 reads of each FASTQ, or of `samtools fastq` output for pre-aligned files, with a short command visible in the module
- [x] [nf] `CtoT`: the declared `CT` read is C-depleted relative to G, the `GA` read G-depleted relative to C; stop on mismatch unless `--force`
- [x] [nf] Write `qc/conversion_check.tsv` (measured and expected composition) for every run
- [x] [nf] Detect `conversion_r1`/`conversion_r2` when not declared: each read must show one clearly (paired, one of each), every file the same; alignment waits for all checks; declaring either declares both
- [x] [nf] `mCtoT` detection from `TG` versus `CA` (margin 1.1, from simulated data)
- [x] [test] Detection: PBAT-like CtoT and mCtoT co-assays, single-end GA, an unconverted library declared CtoT (stops), single-end GA Hi-C detected (stops)
- [x] [nf] minibwa, the only aligner: one `minibwa map` command, `--meth` for `CtoT`, `--hic -s 20 -m 20` with paired-end Hi-C (`--hic` single-end), `-5` otherwise; the declared `CT` read is passed first; interleaved pairs detected by minibwa
- [x] [nf] `MINIBWA_INDEX`: `<fasta>.l2b` + `.mbw`, and `.meth.mbw` (`--meth`) for CtoT; libsais when the task's memory holds 20 bytes per base (40 with `--meth`), else the low-memory `-l`
- [x] [nf] Strand for `CtoT` from `directional.toml` (minibwa writes no strand tag)
- [x] [test] All datasets realigned with minibwa (bwa, bwa-mem2 and bwameth removed; the bwa-mem2 dataset dropped)
- [x] [nf] Single-end `GA` reads (methylation only): reverse-complement before alignment (`seqtk seq -r`)
- [x] [nf] Read group per input file set by minibwa's `-R`: file name, path, sample-sheet row
- [x] [nf] Pre-aligned BAM/CRAM used as they are (for example Ultima sciMET, directional), with `samtools addreplacerg`
- [x] [nf] samtools sort's memory in PREP_FILE from the task's: what minibwa's index (its files' size) and a 3 GB reserve leave, 256 MB to 2 GB per sort thread (no fixed 768 MB)
- [x] [nf] hictk threads clamped to what hictk accepts (1-20; `load` and `convert` 2-20), and none passed to `balance vc`: a 1-CPU or >20-CPU HICTK task, or VC normalization, used to fail (found by `tests/scaling.py` at 1 CPU)
- [x] [test] `tests/scaling.py`: a whole run at several CPU levels, one task at a time, per-step speedup, Amdahl serial fraction, knee (efficiency >= 0.7) and peak memory
- [x] [nf] `samtools collate -O -u` for pre-aligned BAM/CRAM only (never `-f`); minibwa's output is already grouped, and `hich edit` stops if a read name comes back (last 100,000 names; `tests/test_edit.py`)
- [x] [nf] `alnbase overlap --contained flag --split-secondary --keep r1 --stats`: paired-end only; optional for Hi-C-only runs; `--stale-tags` at alnbase's default; overlap rule in decision 0003
- [x] [nf] `prepped_i.bam` stays in the work directory, never published
- [x] [py] Hook API: `edit(records, ctx)` generator over one input file's record stream; optional `header(header, ctx)`; `ctx.path`, `ctx.filename`, `ctx.row`, `ctx.count()`
- [x] [py] Without a hook: `CB` set to the library name (bulk)
- [x] [py] `hich.hook.templates()` helper that groups a stream by read name
- [x] [py] Hook loader: import the user file, report errors with the input file and the record count
- [x] [py] Example hooks in `examples/hooks/` (no built-in barcode options): remap a tag into `CB`, barcode from a read-name regex, barcode from the file name or sample-sheet row; default form `<library>:<cell barcode>`, or `<library>` for bulk
- [x] [py] Output checks: barcode tag present, and identical across a template
- [x] [py] Uncompressed BAM in and out, for pipes
- [x] [py] Hook statistics written directly as tidy `hook.tsv`

### 3. Stage 2: merge and mark duplicates

- [x] [nf] `samtools merge -u prepped_*.bam | samtools markdup -c -S --barcode-tag CB -s -f markdup.txt --write-index` → `run.bam`, published and indexed

### 4. Split alignments and duplicates

- [x] [agg] Primary record = neither secondary nor supplementary (covers bwa `-M` output and pre-aligned supplementary output)
- [x] [agg] Duplicate status: methylation filters each hit on its record's flag (`meth_common.sql`), since `markdup -S` marks every record of a duplicate read; contacts take it from the read's primary record (`contacts.sql`)

### 5. Stage 3: extraction

- [x] [nf] Reference files the params file does not give are found beside the FASTA (`<fasta>.fai`, `.chrom.sizes`, `.aref`, minibwa's index) or built (`modules/local/reference`) and published to `reference/`; only what the run needs
- [x] [test] Runs from the FASTA alone: Hi-C, and a CtoT co-assay (minibwa's methylation index built)
- [x] [agg] Methylation query files: `CtoT` (read C = methylated) and `mCtoT` (read T = methylated, from the asTair validation `taps.toml`), each with CG, CHG and CHH queries
- [x] [nf] Strand file by data: `directional.toml` (`CtoT` and `mCtoT`; pre-aligned directional input such as Ultima sciMET), `unconverted.toml` (Hi-C only)
- [x] [nf] CH queries always run when the conversion filter is on; `methylation_contexts` (default CG) only selects what is written
- [x] [nf] `alnbase query --parquet --partition-by CB:Z` (single-cell; bulk keeps the default `qname`) on the coordinate-sorted `run.bam`: methylation query files + `query/extract/pairs.toml` + the strand file (`directional.toml`, or `unconverted.toml` for Hi-C only); fields `qname,is_first_in_template,mapq,is_reverse,is_secondary,is_supplementary,is_duplicate,is_qc_fail,CB:Z,XL:i`
- [x] [sql] Paired-end primary-only contacts, done in `contacts.sql` by giving `lib/hic_pairs.sql` only primary records (no new alnbase-agg file needed): each mate's primary record (not secondary or supplementary), 5′-end position, strand, MAPQ; `M` below `min_mapq`, `N` if unmapped; `dup` from the records' duplicate flag; includes records flagged QC-fail by `--contained flag`
- [x] [sql] `contacts.sql`: paired-end → primary records only; single-end → `lib/hic_pairs.sql` with `single_end = true`; flip and sort as `formats/pairs.sql` does; write one pairs parquet per partition (1-based, like every position hich writes) with `readID`, both sides' chrom/pos/strand/MAPQ, `pair_type`, `dup`, `barcode`, and for single-end the walk index and `gap_bp`
- [x] [nf] Read layout set once per run; input checks refuse runs mixing single-end and paired-end libraries (decided: no mixing)
- [x] [sql] In `contacts.sql`, not alnbase-agg: every alignment of a read judged by the read's primary MAPQ (primary = neither secondary nor supplementary, which covers bwa `-M` output); `contacts.sql` sets it for single-end Hi-C

### 6. Per-modality filters

- [x] [sql] Drop duplicates: `dup` per pair; each record's `is_duplicate` per call
- [x] [sql] Minimum MAPQ: `least(mapq1, mapq2)` per pair (single-end: the read's primary MAPQ); each record's own `mapq` per call
- [x] [sql] Region mask (`mask`, one BED): either side of a pair; the call's position (`mask.sql`, intervals binned by 1 Mb)
- [x] [sql] Chromosome include list (`chromosomes`; unset keeps all): either side of a pair; the call's contig
- [x] [sql] Barcode allow-list (`cells_barcodes`, a file), applied with the cell thresholds
- [x] [sql] Pair type `UU` (fixed: only pairs with both sides placed can go into a matrix)
- [x] [sql] Short pieces: a side aligned over fewer than `contacts_short_piece_length` read bases (50) needs MAPQ `contacts_short_piece_min_mapq` (60). The spans come from alnbase-agg's `span1`/`span2`. In simulated pairs every wrong MAPQ ≥ 30 contact had a 5' piece of 50 bp or less, mostly in interspersed repeats; MAPQ 60 for those removed 63% (bwa) and 81% (minibwa) of them for 5–7% of correct ones (`hich_planning/minibwa/README.md`). To do: recheck on observed spans and real data
- [x] [sql] Minimum cis distance per orientation (`+-`, `-+`, `++`, `--`)
- [x] [sql] Same restriction fragment (`contacts_enzymes`; restriction digests only): `cooler digest` per enzyme, fragment starts binned by 1 kb
- [x] [sql] QC-fail (a mate inside the other)
- [x] [sql] Minimum base quality
- [x] [sql] Read-end trimming (`methylation_trim_*`), per mate, from `read_5p` / `read_3p`
- [x] [sql] Conversion filter: fail a read with at least `min_ch_calls` CH calls and a methylated fraction above `max_ch_fraction` (under-conversion for `CtoT`, over-conversion for `mCtoT`); fixed defaults
- [x] [sql] A cell reaches `cells_min_reads` non-duplicate mapped read pairs and each of `min_contacts`, `min_cg_calls`, `max_ch_level` that is set; `qc/cells.tsv`; `is_cell` in `qc/summary.tsv`
- [x] [nf] `.scool`, Amethyst H5 and cellInfo hold only cells; `filtered.tsv` counts the rest as not kept

### 7. Aggregation

- [x] [nf] Bulk `.pairs`: alnbase-agg `formats/pairs.sql` over all partitions, with `hic_selected` from `contacts_selected.sql`
- [x] [nf] Bulk `.cool`: `hictk load` from that `.pairs` file
- [x] [nf] Bulk `.mcool`: `hictk zoomify`
- [x] [nf] `hictk balance --mode cis` for each method in `normalization` (default SCALE) on `.mcool`; `hictk convert` carries the weights into `.hic`; raw counts unchanged
- [x] [nf] Bulk `.hic`: `hictk convert` from the balanced `.mcool`
- [x] [nf] Single-cell `.scool`: alnbase-agg `formats/scool.sql` + `formats/scool.py` per partition (with `hic_selected` from `contacts_selected.sql`, cells only), then `alnbase-agg merge-scool`; one `.scool` per resolution
- [x] [sql] `meth_bedgraph.sql` bulk output: alnbase-agg `formats/bedgraph.sql` (CG strands merged; CH optional)
- [x] [sql] `meth_amethyst.sql` and `meth_cellinfo.sql` single-cell output: alnbase-agg `formats/amethyst_h5.sql`, `formats/cellinfo.sql`
- [x] [nf] Amethyst H5: one alnbase-agg run over all partition files (glob), streaming cells into one file
- [x] [nf] Resolutions on the 1–2–5 series: `.mcool`/`.hic` 1 kb–5 Mb; `.scool` 50 kb–1 Mb, one file per resolution
- [x] [nf] Stored the hit and pairs tables kept in the output directory; documented as safe for the user to delete after the run

### 8. QC metrics (tidy TSV)

- [x] [sql] `reads.tsv`: library × barcode × mapped × duplicate, read pairs counted at the first mate's primary record (alnbase writes a row for every record, unmapped ones too)
- [x] [sql] `mapq.tsv`: library × MAPQ of mapped primary records
- [x] [sql] `contact_types.tsv`: library × barcode × pair type × duplicate
- [x] [sql] `contact_cis.tsv`: library × barcode × duplicate × class (trans; cis <1, 1-10, 10-20, >=20 kb), UU
- [x] [sql] `contact_distance.tsv`: library × orientation × 0.1-log10 distance bin × duplicate, UU cis
- [x] [sql] `contact_chroms.tsv`: library × chrom1 × chrom2 × duplicate, UU
- [x] [sql] `meth_calls.tsv`: library × barcode × context × methylated
- [x] [sql] `mbias.tsv`: library × mate × 5′ offset × context × methylated
- [x] [sql] `conversion.tsv`: library × CH calls × CH methylated, per read (capped at 30)
- [x] [sql] `filtered.tsv`: library × barcode × modality × context × kept (a barcode that is not a cell keeps nothing)
- [x] [sql] Sum per-partition tables
- [x] [sql] `summary.tsv`: one row per barcode: read pairs, mapped, duplicates, non-duplicate mapped; contacts, cis and >=20 kb cis fractions; CG and CH calls and levels; `is_cell`
- [x] [test] Read pairs per barcode equal the truth; summary counts, cells and kept counts recounted independently from the hits and pairs; kept counts equal the outputs
- [x] [py] `*.hook.tsv`, written by `hich edit`; `*.overlap.tsv`, alnbase overlap `--stats`; `*.conversion_check.tsv`; `markdup.txt`

### 9. Nextflow orchestration

- [x] [nf] Static typing throughout: typed processes with per-module settings records, typed entry workflow, `output` block in place of `publishDir`
- [x] [nf] Assay switches: Hi-C only, methylation only, co-assay
- [x] [nf] Mode switches: bulk (`.mcool`/`.hic`/bedGraph) vs single-cell (`.scool`/Amethyst H5)
- [x] [nf] `--stop_after qc`: every QC table, no final file
- [x] [nf] `cells_min_reads` defaults to 10,000
- [x] [nf] Every process receives only the setting values it uses (never the whole params file), so `-resume` after changing a later setting reruns only later steps
- [x] [nf] DuckDB threads, memory limit and spill directory per task (`alnbase-agg run --threads --memory-limit --temp-dir`, from the task's cpus and memory)
- [x] [nf] CPUs and memory in `nextflow.config` by process (not params); `-profile small` caps tasks at 2 CPUs and 4 GB; no `MemoryUnit` in settings or records, which `nextflow run`'s type check rejects (Nextflow 26.10.2 to 26.10.6)
- [x] [nf] Default resources from measured scaling (2026-11-17): DuckDB per-partition steps at 4 CPUs and 8 GB, whole-run DuckDB steps at 8 CPUs and 12 GB, `HICTK` at 4 CPUs (`convert` is slower at 8, `balance` is single-threaded)
- [x] [doc] Resources guide in `config.md` (how work is divided, one machine without a scheduler, SLURM, checking a run's use), and a "set CPUs and memory" section in the README
- [x] [nf] The restriction digest is a reference file, `<fasta>.<enzymes>.fragments.parquet`: `DIGEST` (`cooler digest` per enzyme, then `sql/fragment_bins.sql`) runs once per reference and set of enzymes and is cached; the contact filters only read the binned table (they used to rebuild it, about 5 s per task); `bulk_pe_ctot_co_mask_cached` checks that a second run (enzymes listed in another order) finds it in the cache
- [x] [nf] Launch summary (assay, layout, files and libraries, conversion, reference building, barcodes, cell threshold) and `qc/run_settings.json` (every setting plus what the run resolved)
- [x] [doc] `examples/params/`: starting params files for bulk Hi-C, Micro-C, WGBS/EM-seq, TAPS and snm3C-seq
- [x] [doc] `examples/quickstart/run.sh`: a single-cell co-assay from a simulated FASTA and reads, with every reference file built, the conversion detected and the default cell threshold

### 10. Removal of the old implementation

- [x] Delete `src/hich/core/` (engine, TileDB, namespace, statistics), `sam_engine.py`, `pysam_utils.py`
- [x] Delete `src/hich/extract/`, `src/hich/export/`
- [x] Delete `bin/dedup.py`, `bin/edit_sam.py`, and modules `mergeDedup`, `extract3DPairs`, `extractDNAMethylation`
- [x] Remove `tiledb`, `loky` and `polars` dependencies
- [x] Remove `old/`, the stray result TSVs at the repository root, and `__pycache__` directories

### Known issues from the test datasets

- [x] Junction tails aligned through under bwameth's `-B 2 -L 10`: overridden with `-B4 -L5`
  (decision 0001).
- [x] Bases called by both mates where the old alnbase overlap left an overlap unresolved
  (1–3 base overlaps, or a junction inside the overlap with a clipped tail): none left
  with the overlap rule of decision 0003. Its known limit appears once in the test data:
  a walk that reads a locus twice lost 11 read-2 calls (the checker allows this).
- [x] Split pieces labelled secondary by `-M` were ignored by alnbase overlap: alnbase
  overlap's `--split-secondary` (decision 0001, section 8).
- [x] Duplicate flags already present in an input BAM were kept: `samtools markdup -c`.
- [x] minibwa (decision 0007) places a few ~20 bp pieces wrongly at MAPQ 4–16 in the CtoT
  co-assays (16–42 calls, and one stored contact whose mate is from outside the reference).
  The stored hits and pairs are unfiltered by design; these fall below `methylation_min_mapq`
  and `contacts_min_mapq`, so no output has them. The checker reports them ("below the MAPQ
  filter") and fails only wrong records at or above the filters.
- [x] TAPS residues, explained: junction pieces of 40–60 bp can fail to align under TAPS,
  because converted bases are mismatches to a standard aligner (the checker now allows
  this); the one differing bedGraph site was the checker leaving out an over-converted
  molecule that did partly map.
- [x] Most "overlap kept on read 2" calls were not double counts: read 1's copy of those
  bases was soft-clipped past a junction, so read 2's is the only call.
