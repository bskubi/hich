-- hich: one bedGraph for one context, for bulk runs.
--
--     alnbase-agg run meth_bedgraph.sql -s hits='hits_*.parquet' -s fai=genome.fa.fai \
--         -s relation=mCG -s out=run.CG.bedGraph
--
-- `relation` is mCG, mCHG, mCHH or mCH. See meth_common.sql for the filters.

.read meth_common.sql
.read formats/bedgraph.sql
