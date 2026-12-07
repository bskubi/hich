-- hich: one context of an Amethyst H5 file, for single-cell runs.
--
--     alnbase-agg run meth_amethyst.sql -s hits='hits_*.parquet' -s fai=genome.fa.fai \
--         -s mask=mask.bed -s cells=cells.tsv -s relation=mCG -s context=CG -s out=run.h5
--
-- Run once per context into the same file: each run replaces only its own context's group.
-- See meth_common.sql for the filters.

.read meth_common.sql

-- Only the barcodes in `cells` (qc/cells.tsv, from qc_summary.sql) are written.
CREATE OR REPLACE VIEW resolved AS
SELECT * FROM resolved_all
WHERE block IN (SELECT barcode FROM read_csv(getvariable('cells'), delim = '\t', header = true));

.read formats/amethyst_h5.sql
.python formats/amethyst_h5.py
