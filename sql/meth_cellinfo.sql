-- hich: the Amethyst cellInfo table, one row per barcode, for single-cell runs.
--
--     alnbase-agg run meth_cellinfo.sql -s hits='hits_*.parquet' -s fai=genome.fa.fai \
--         -s mask=mask.bed -s cells=cells.tsv -s out=run.cellInfo.txt
--
-- See meth_common.sql for the filters.

SET VARIABLE cg_relation = 'mCG';
SET VARIABLE ch_relation = 'mCH';
.read meth_common.sql

-- Only the barcodes in `cells` (qc/cells.tsv, from qc_summary.sql) are written.
CREATE OR REPLACE VIEW resolved AS
SELECT * FROM resolved_all
WHERE block IN (SELECT barcode FROM read_csv(getvariable('cells'), delim = '\t', header = true));
.read formats/cellinfo.sql
