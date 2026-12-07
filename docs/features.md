# hich: what is still to do

What remains to build, test or decide for the pipeline described in
[`architecture.md`](architecture.md). What is built is in [`CHANGELOG.md`](../CHANGELOG.md),
and the decisions behind it in [`decisions/`](decisions/). Tags:

- **[py]** new code in hich's Python tools (`src/hich/`)
- **[agg]** new code in alnbase-agg (in the alnbase repository), where contact views belong
- **[sql]** a new SQL file in `sql/`, run by the `duckdb` CLI or `alnbase-agg run`
- **[nf]** a Nextflow module or wiring only; the work is done by an existing tool
- **[test]** a test or validation
- **[decide]** a decision needed before the dependent item can be built

New code is kept to a minimum and must be easy to read. Use an existing
tool first, then a SQL file, and write Python only when neither works. See
[Code principles](architecture.md#code-principles).

## 1. Configuration and inputs

- [ ] [decide] Review the draft configuration in [`config.md`](config.md): params file, sample sheet, `--force`
- [ ] [nf] (not for now) nf-schema for params and the sample sheet (one condition per run; `library`, `fastq1`/`fastq2`/`interleaved`, `bam`/`cram`, free columns)

## 2. Stage 1: per input file

Conversion check (methylation inputs, before alignment):

- [ ] [nf] `mCtoT`: CpG-restricted comparison (CG versus TG in the `CT` read)
- [ ] [decide] `mCtoT` check thresholds, from the first TAPS data
- [ ] [decide] `mCtoT` detection margin, from the first TAPS data
- [ ] [test] A directional and a PBAT-like library each pass with the right declaration and stop with the wrong one; `--force` overrides
- [ ] [test] Realign the snm3C test cells with the `CT` read (R2) first; the existing test BAMs were aligned in the wrong orientation

Alignment ([decision 0001](decisions/0001-alignment-and-bam-prep.md), aligner from [decision 0007](decisions/0007-minibwa.md)):

- [ ] [test] Single-end, paired-end and interleaved inputs; FASTQ, BAM and CRAM
- [ ] [test] minibwa's speed and memory on a full-size library and the hg38 methylation index (`--meth`, with and without `-l`) on a cluster node
- [ ] [test] Whether `minibwa map --mmap` lets concurrent alignment tasks on one node share the index
- [ ] [test] Run `tests/scaling.py` on a cluster node and an Adey lab node with a few million read pairs; then group processes into resource classes sized from one CPU/memory budget

Per-file preparation, one pipe: `minibwa` → `samtools view -u`, or `addreplacerg` → `samtools collate` → `hich edit` (or `hich tag` without a hook) → `alnbase overlap` → `samtools fixmate -m` → `samtools sort` → `prepped_i.bam`:

- [ ] [test] `samtools fixmate -m` and `markdup` on single-end input

Record hook (`hich edit`):

- [ ] [test] Hooks for the real snm3C-seq and bulk data (`~/hich_test_data/`), including one that reads the file name

## 3. Stage 2: merge and mark duplicates

- [ ] [test] No duplicates marked across libraries or barcodes
- [ ] [test] **Risk:** markdup calls and contacts with and without overlap (promotion moves 5′ positions)

## 5. Stage 3: extraction

One alnbase run for both modalities, partitioned by cell (single-cell) or read name (bulk):

- [ ] [test] Ultima sciMET CRAM with `directional.toml`: CH methylation is low (a wrong strand rule makes nearly every CH call look methylated)
- [ ] [test] TAPS calls match the asTair validation demo (`alnbase-validation/demos/astair-strand`)
- [ ] [test] alnbase calls on the synthetic set match ground truth (port the existing validation)

Contacts (`contacts.sql`, an alnbase-agg script per partition):

- [ ] [test] Paired-end: contact positions equal pairtools `parse --walks-policy 5unique` on real data, apart from known differences (5′ tails of ~21–27 bp; multimapping 5′ pieces)
- [ ] [test] Single-end: consecutive-alignment contacts on synthetic walks (A|B|C gives A–B and B–C, never A–C)
- [ ] [test] Paired-end methylation and contacts from one alnbase run: methylation excludes QC-fail contained mates; contacts keep their 5′ ends
- [ ] [test] Single-end: a low-MAPQ split piece of a read with a confident primary gives `UU` contacts; a read with a low-MAPQ primary gives none

## 6. Per-modality filters

Each modality's filters mark every unit kept or not (`pairs_judged` in `contacts_selected.sql`, `calls_judged` in `meth_common.sql`); the outputs read the kept units and `filtered.tsv` counts kept and not kept.

Common to both modalities (one setting each, applied in each modality's filter):


Contacts (`contacts_selected.sql`):

- [ ] [sql] Custom filter: a user `.sql` file read afterwards that redefines `hic_selected`

Methylation (`meth_common.sql`):

- [ ] [decide] Junction-proximal call filter for fill-in chemistries: needed, and how is it measured?

Cells (`qc_summary.sql`, from the QC tables):


## 7. Aggregation

- [ ] [nf] Filter settings and hich version recorded with each output
- [ ] [test] Raw counts unchanged by balancing: pixel sums equal filtered pair counts; SCALE weights present in `.mcool` and `.hic`; `.scool` has none
- [ ] [test] `.scool` cells open in `cooler` and `hictk` (the two alnbase-agg tests that need `cooler`)
- [ ] [test] `.mcool` and `.scool` do not depend on N
- [ ] [decide] Pseudobulk outputs for single-cell runs?
- [ ] [nf] Region include lists (`regions`); meanwhile a mask of the complement does the same

## 8. QC metrics (tidy TSV)

Every table has `library` (the barcode up to its first `:`), and those per barcode a `barcode` column; a bulk run's barcode is its library. Each partition writes counts as parquet; `qc_sum.sql` sums them into `qc/*.tsv`.

Per partition, before any filter (`qc_hits.sql`, `qc_pairs.sql`):


Per partition, with the filters (`filtered_pairs.sql`, `filtered_meth.sql`):


Combined (`qc_sum.sql`, `qc_summary.sql`):

- [ ] [test] Additivity: tables over N partitions equal tables over 1 partition

Per input file, as written (no parser needed):


## 9. Nextflow orchestration

- [ ] [nf] (not for now) subworkflows `prepare`, `extract`, `contacts`, `methylation`, `qc`
- [ ] [nf] Restart from the published `run.bam`
- [ ] [test] Stop with `stop_after_qc`, change `cells_min_reads` and a contact filter, resume: only final-output tasks rerun
- [ ] [nf] (later) Split large input files into chunks, so alignment runs in parallel when a library is one large FASTQ pair: read from the original files via a gzip access-point index, no chunk files ([decision 0006](decisions/0006-chunked-alignment-input.md), proposed)
- [ ] [nf] Installation: one container image per release, profiles, a tool check at startup, hich on PyPI, bioconda recipes ([decision 0008](decisions/0008-installation.md), proposed)
- [ ] [test] `-stub-run` for every module in CI
- [ ] [nf] The run after a reference build reruns every task: that run's tasks read the indexes
  from `work/`, later runs from the reference cache, so the input paths and task hashes
  differ. From the run after that, `-resume` reuses everything.

## 11. Planned analyses

- [ ] Distance decay by orientation, methylation correlation over distance (also by same vs
  different molecule), contact neighbourhood: designs in [planned-analyses.md](planned-analyses.md).

## Known issues from the test datasets

All datasets pass. One effect remains, explained, which the checker measures and reports as
WARN.

- [ ] [test] **Calls placed past a ligation junction:** the aligner extends a piece a few bases
  into the next fragment: bases that happen to match both fragments, which no aligner can
  place with certainty. With minibwa, 241–281 calls per paired-end bisulfite co-assay dataset,
  681 single-end, 71–112 TAPS (with bwameth and `-B4 -L5`: 234–275, 691 and 73–112).
