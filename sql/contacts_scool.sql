-- hich: one .scool from one partition's selected contacts, at one resolution.
--
--     alnbase-agg run contacts_scool.sql -s pairs=pairs_0_0.parquet \
--         -s fai=genome.fa.fai -s mask=mask.bed -s cells=cells.tsv \
--         -s resolution=100000 -s out=pairs_0_0.100000.scool
--
-- Each cell is in one partition, so the per-partition files hold whole cells and
-- `alnbase-agg merge-scool` combines them. Only the barcodes in `cells` (qc/cells.tsv,
-- from qc_summary.sql) are written. See contacts_selected.sql for which contacts are
-- written and its variables.

.read contacts_selected.sql

CREATE OR REPLACE VIEW hic_selected AS
SELECT * FROM pairs_kept
WHERE block IN (SELECT barcode FROM read_csv(getvariable('cells'), delim = '\t', header = true));

.read formats/scool.sql
.python formats/scool.py
