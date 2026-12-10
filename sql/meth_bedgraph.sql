-- hich: one bedGraph for one context, for bulk runs.
--
--     alnbase-agg run meth_bedgraph.sql -s hits='hits_*.parquet' -s fai=genome.fa.fai \
--         -s cells=cells.tsv -s relation=mCG -s out=run.CG.bedGraph
--
-- `relation` is mCG, mCHG, mCHH or mCH. Only the barcodes in `cells` (qc/cells.tsv) are
-- written: every library in a bulk run, the cells in a single-cell run's pseudobulk. See
-- meth_common.sql for the filters.

.read meth_common.sql

-- One block for the whole run: a bedGraph sums over the cells, so counting sites per cell
-- first only made more of them.
CREATE OR REPLACE VIEW resolved AS
SELECT * REPLACE ('run' AS block) FROM resolved_all
WHERE block IN (SELECT barcode FROM read_csv(getvariable('cells'), delim = '\t', header = true));
.read formats/bedgraph.sql
