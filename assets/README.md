# assets

Files the pipeline reads, not code:

- `query/`: alnbase query files: the methylation queries per chemistry (`ctot.toml`,
  `mctot.toml`) and copies of alnbase's own (`query/alnbase/`, see its README).
- Empty stand-ins for optional inputs the SQL reads, since DuckDB cannot skip reading a
  file: `NO_MASK` (no region mask), `NO_BARCODES` (no barcode allow-list), `NO_FRAGMENTS`
  (no restriction digest: an empty binned-fragment table, with the columns of
  `sql/fragment_bins.sql`'s output), and `qc_empty/` (the QC tables of a modality the run
  does not have).
- `contacts_filter.sql`: the default of the `contacts_filter` setting, which changes
  nothing, and the example to copy for a run's own contact rule.
