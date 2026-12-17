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

## 2. Stage 1: per input file

Conversion check (methylation inputs, before alignment):

- [ ] [test] The `mCtoT` threshold (`cpg_converted` at least 0.3 either way, set a priori for mammals) on the first real TAPS data
- [ ] [test] A directional and a PBAT-like library each pass with the right declaration and stop with the wrong one; `--force` overrides
- [ ] [test] Realign the snm3C test cells with the `CT` read (R2) first; the existing test BAMs were aligned in the wrong orientation

Alignment ([decision 0001](decisions/0001-alignment-and-bam-prep.md), aligner from [decision 0009](decisions/0009-bwa-mem3.md)):

- [ ] [test] Single-end, paired-end and interleaved inputs; FASTQ, BAM and CRAM
- [x] minibwa, the only aligner until 2026-12-16, on a cluster node: measured on nissa (56 CPUs), 1M single-end sciMET reads, GRCm38 methylation index, alignment only: 9.7k reads/s at 4 threads, 18.9k at 8, 36.8k at 16, 68.7k at 32 (88% efficiency), no gain at 48; 14.2 GB peak. bsbolt on the same reads was 3.4–4.9 times slower and stopped scaling past 16 threads
- [x] bwa-mem3 0.19 is the default aligner, for every assay, with its index found, built and cached as minibwa's is; `aligner: minibwa` keeps minibwa (2026-12-16)
- [ ] [test] bwa-mem3 against minibwa on real data: mapping rate, MAPQ, contacts and methylation calls. Only speed is measured so far. On teferi (2 × Xeon Gold 6326, 32 cores), 8M single-end bisulfite reads of a 420M-read sciMET file, GRCm38 methylation index, alignment only, total reads/s: minibwa 18.8k with 1 × 8 threads, 48.2k with 4 × 8, about 46k with 1 × 32, no gain at 64; bwa-mem3 57.1k, 150.6k and 124.8k for the first three. Four 8-thread alignments at once slow each by 1.56 (minibwa) and 1.52 (bwa-mem3); pinning each to a socket made it worse
- [ ] [test] bwa-mem3's memory in `PREP_FILE` on a human genome: the 16 and 32 GB requests are estimates from a mouse index's file sizes
- [ ] [test] bwa-mem3's index build on a human genome: its memory (hich asks for 26 bytes per base, 52 for the methylation index, from bwa-mem3's estimate on mouse) and time
- [x] A way to run on a machine that cannot build bwa-mem3's index, which has no bounded-memory build yet: `aligner: minibwa` (its `-l` built hg38 in 8.4 GB)
- [ ] [perf] bwa-mem3's options for short 5' pieces in paired-end Hi-C: hich passes `-T 20` where minibwa had `-s 20 -m 20`, untuned; the short-piece contact filter's defaults were set on minibwa's placements
- [ ] [test] bwa-mem3's `--meth=taps` for mCtoT against plain alignment, as hich runs it
- [ ] [test] Run `tests/scaling.py` on a cluster node and an Adey lab node with a few million read pairs; then group processes into resource classes sized from one CPU/memory budget

Per-file preparation, one pipe: `bwa-mem3` → `samtools view -u`, or `addreplacerg` → `samtools collate` → `hich edit` (or `hich tag` without a hook) → `alnbase overlap` → `samtools fixmate -m` → `samtools sort` → `prepped_i.bam`:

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


Methylation (`meth_common.sql`):

- [ ] [test] Fill-in filter on real fill-in data (Methyl-HiC, scMethyl-HiC or a TAPS Hi-C): `qc/meth_cut_distance.tsv` shows the dip within the overhang, and how many filled-in bases the aligner pushes just outside it (in the simulated data a smaller dip at -1 and +4)
- [ ] [decide] (later) Widen the fill-in window by a margin on both sides, if real data shows filled-in bases outside it
- [ ] [decide] (later) Find each read's junction instead of dropping calls on every cut site: keeps the calls on uncut sites and covers Micro-C, whose MNase ends are also filled in; needs each record's aligned query span from alnbase

Cells (`qc_summary.sql`, from the QC tables):


## 7. Aggregation

- [ ] [test] Raw counts unchanged by balancing: pixel sums equal filtered pair counts; SCALE weights present in `.mcool` and `.hic`; `.scool` has none
- [ ] [test] `.scool` cells open in `cooler` and `hictk` (the two alnbase-agg tests that need `cooler`)
- [ ] [test] `.mcool` and `.scool` do not depend on N

## 8. QC metrics (tidy TSV)

Every table has `library` (the barcode up to its first `:`), and those per barcode a `barcode` column; a bulk run's barcode is its library. Each partition writes counts as parquet; `qc_sum.sql` sums them into `qc/*.tsv`.

Per partition, before any filter (`qc_hits.sql`, `qc_pairs.sql`):


Per partition, with the filters (`filtered_pairs.sql`, `filtered_meth.sql`):


Combined (`qc_sum.sql`, `qc_summary.sql`):

- [ ] [test] Additivity: tables over N partitions equal tables over 1 partition

Per input file, as written (no parser needed):


## 9. Nextflow orchestration

- [ ] [nf] (not for now) subworkflows `prepare`, `extract`, `contacts`, `methylation`, `qc`
- [ ] [test] Stop with `stop_after_qc`, change `cells_min_reads` and a contact filter, resume: only final-output tasks rerun
- [ ] [nf] (later) Split large input files into chunks, so alignment runs in parallel when a library is one large FASTQ pair: read from the original files via a gzip access-point index, no chunk files ([decision 0006](decisions/0006-chunked-alignment-input.md), proposed)
- [ ] [nf] Installation: one container image per release, profiles, a tool check at startup, hich on PyPI, bioconda recipes ([decision 0008](decisions/0008-installation.md), proposed). Done: conda packages for hich and every tool it needs on the `bskubi` channel (`mamba create -n hich -c bskubi -c conda-forge -c bioconda hich`)
- [ ] [test] `-stub-run` for every module in CI

- [ ] [docs] Publish the documentation site on hich's existing Read the Docs project, replacing the old version's docs: push, check the project builds `main` from `.readthedocs.yaml` (MkDocs), hide the old versions, then link the site from the README and the conda package's `doc_url`

- [ ] [nf] Explained, Nextflow's behaviour (26.10.7): `-resume` reran a finished `PREP_FILE` after an old work directory was deleted. The task was interrupted in the old directory (hash 1), so the next run finished it under hash 2 in the new one; once the old folder was gone, `-resume` looked up hash 1, found no folder and ran it again without checking hash 2. Documented in `docs/resources.md`. Possibly report upstream; hich could warn when a cached task's folder is missing, but cannot see Nextflow's lookup

- [ ] [perf] `PREP_FILE`'s single-threaded stages may cap alignment on large machines. Measured on 1M records of 150 bp bisulfite pairs (dev machine): `alnbase overlap` 145k records/s, `hich edit` with the `read_name` hook 225k, `samtools fixmate` 330k; minibwa `--meth` at 8 threads about 143k. Paired-end runs given many more than 8 CPUs are likely held at `alnbase overlap`'s rate; measure on a real large run (records in `hook.tsv` over `realtime`), and thread or split it if so

- [ ] [nf] Upgrading hich makes `-resume` rerun every step, alignment included (seen 0.2.0.dev5 to dev6, 2026-12-09). Nextflow keys an input file on its path, size and modification time, and a new package gives every file under `share/hich` a new time: the built-in hook that `PREP_FILE` reads, the `bin/` scripts, the SQL files. A step should rerun only when a file it reads changed in content. Options: give the installed files fixed times in the conda recipe; or pass hich's own small files so that Nextflow hashes their content. Workaround used: `touch -r` each unchanged file from the old package in conda's package cache.
- [ ] [test] Compare hich with other single-cell methylation pipelines on CH calls at very large sizes: where each runs out of memory or time, and how the outputs differ. hich's known next limits are the Amethyst file's final sort and the read filter's one count over every call (10.8 billion calls finished at 48 GB with alnbase-agg 0.9.1).
- [ ] [test] `tests/check.py`: "fill-in bases lie where the filter drops calls" fails on freshly simulated datasets that simulate no fill-in (`sc_pe_ctot_co_filters`, `bulk_pe_ctot_co_mask_cached`): their truth table has the `fill_in` column with no fill-in calls, and the check wants at least one. It passed on data simulated before the column existed.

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
