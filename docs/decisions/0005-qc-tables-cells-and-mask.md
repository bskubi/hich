# 0005. QC tables, cell calling and the region mask

Status: Accepted
Date: 2026-10-23

## Context

hich needed the QC tables users expect from Hi-C and methylation pipelines
(reads, duplicates, MAPQ; pair types, cis/trans and distance by
orientation; calls and levels per context, M-bias, conversion), in tidy
tables rather than a report, for bulk and single-cell runs alike. The cells
of a single-cell run are chosen from those tables, and a region mask was
wanted for both modalities.

The earlier plan counted reads with a new Python tool over `run.bam`
(`hich qc bam`). alnbase already writes a row for every record of
`run.bam`, unmapped ones included, so each partition's hit table holds
every read of its barcodes.

## Decision

- **One set of tables for both modes.** Every table has `library` and, if
  counted per barcode, `barcode`; a bulk run's barcode is its library.
  Distributions with many bins (MAPQ, distance by orientation, chromosome
  pairs, M-bias, conversion) are per library; counts that decide cells are
  per barcode. The library is the barcode up to its first `:`.
- **QC from the stored tables, per partition, before any filter.**
  `qc_hits.sql` (reads, MAPQ, calls, M-bias, conversion) and `qc_pairs.sql`
  (pair types, cis classes, distance, chromosome pairs) write counts as
  parquet; `qc_sum.sql` sums them into `qc/*.tsv`. No `hich qc bam`.
- **Filters mark each unit kept or not.** `contacts_selected.sql` and
  `meth_common.sql` mark each contact and call kept if it passes every
  filter. Which filter removed a unit is not recorded. The outputs read the
  kept units; `filtered_*.sql` counts kept and not kept per partition, with
  the run's settings, into `qc/filtered.tsv`, so the counts and the outputs
  cannot disagree.
- **Cells from the summary.** `qc_summary.sql` writes `summary.tsv` (one row
  per barcode) and `cells.tsv`: a cell reaches `cells.min_reads`
  (non-duplicate mapped read pairs) and each of `min_contacts`,
  `min_cg_calls` and `max_ch_level` that is set. `.scool`, Amethyst H5 and
  cellInfo hold only cells; a barcode that is not a cell keeps nothing.
  Without `cells.min_reads` a single-cell run writes the QC tables and no
  per-cell output, and warns when it starts.
- **One region mask** (`mask`, a BED) removes contacts with either side in
  it and calls in it. Intervals are listed under each 1 Mb bin they touch,
  so a lookup is a join and a range check (0.6 s for 13M calls).
- **The other filters:**
  - read-end trimming per mate (`methylation.trim`);
  - a chromosome include list (`outputs.chromosomes`; unset keeps every
    contig) for both modalities, with no exclude list;
  - a barcode allow-list (`cells.barcodes`) in cell calling;
  - for restriction digests, a same-fragment filter on cis pairs
    (`contacts.enzymes`). The fragments come from `cooler digest`, with
    their starts listed per 1 kb bin.

  The conversion filter judges a read only if it has at least
  `min_ch_calls` CH calls, and removes it if more than `max_ch_fraction` of
  them are methylated. Whether the unconverted CH are consecutive is not
  used. Region include lists are left out: a mask of the complement does
  the same. Matrices hold `UU` pairs only.
- **`--stop_after qc`** writes every QC table and no final file.
- **DuckDB limits per task.** `alnbase-agg run` gains `--threads`,
  `--memory-limit` and `--temp-dir`; every hich module passes its task's
  cpus and memory, and DuckDB spills inside the task directory.

## Consequences

- Read QC exists only after calling, so there is no stop point before it;
  `--stop_after global_qc` is dropped from the plan.
- QC tasks take no filter settings; changing a filter reruns the kept
  counts, the summary and the outputs, never the QC counts.
- `-resume` needs Nextflow's work directory; there is no restart from the
  published outputs (`--from stored` is dropped).
- New test datasets:
  - `sc_pe_ctot_co_filters`: mask, `max_ch_level`, an allow-list, trimming,
    a chromosome list and a DpnII digest; 5 of 8 cells.
  - `bulk_pe_ctot_co_mask`: mask, trimming, a chromosome list and a DpnII
    and HinfI digest.
  - `sc_pe_ctot_co_nocells` and `bulk_pe_ctot_co_stop`.

  Both digest datasets lower cis distance minimums so that the fragment
  filter removes pairs. The checker compares read pairs per barcode with
  the truth, and recounts the summary, the cells and the kept counts from
  the hits and pairs. It also applies the mask, the digest and the cells
  in its own expected outputs.
- Changed with this record:
  - `sql/`: new `mask.sql`, `qc_hits.sql`, `qc_pairs.sql`,
    `filtered_meth.sql`, `filtered_pairs.sql`, `qc_sum.sql`,
    `qc_summary.sql`; changed `contacts_selected.sql`, `contacts_scool.sql`,
    `meth_common.sql`, `meth_amethyst.sql`, `meth_cellinfo.sql`.
  - Modules `qc`, `filtered`, `qc_combine`, `digest` and the four output
    modules.
  - `workflows/hich.nf`, which also adds `is_unmapped` to alnbase's fields.
  - `nextflow.config`.
  - `assets/`: `NO_MASK`, `NO_FRAGMENTS`, `NO_PAIRS`, `NO_BARCODES`,
    `qc_empty/`.
  - alnbase-agg's `cli.py` and a test of it.
  - `tests/`, and `docs/architecture.md`, `config.md`, `features.md`.

## To verify

- Memory of `qc_hits.sql` per partition on real data: it keeps one row per
  record (`DISTINCT record_id`) to count reads.
- That `<library>:<cell>` holds for the barcodes users' hooks write; a hook
  that writes another form gets libraries named after its barcodes.
