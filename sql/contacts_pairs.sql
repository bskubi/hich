-- hich: one 4DN .pairs file from the selected contacts of every partition, for hictk.
--
--     alnbase-agg run contacts_pairs.sql -s pairs='pairs_*.parquet' \
--         -s fai=genome.fa.fai -s cells=cells.tsv -s out=run.pairs
--
-- Only the barcodes in `cells` (qc/cells.tsv, from qc_summary.sql) are written: every
-- library in a bulk run, the cells in a single-cell run's pseudobulk. See
-- contacts_selected.sql for which contacts are written and its variables.

.read contacts_selected.sql

CREATE OR REPLACE VIEW hic_selected AS
SELECT * FROM pairs_kept
WHERE block IN (SELECT barcode FROM read_csv(getvariable('cells'), delim = '\t', header = true));
.read formats/pairs.sql
