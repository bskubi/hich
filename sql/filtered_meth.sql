-- hich: how many methylation calls of one partition pass the filters.
--
--     alnbase-agg run filtered_meth.sql -s hits=hits_0_0.parquet -s fai=genome.fa.fai \
--         -s mask=mask.bed -s out=hits_0_0.filtered_methylation.parquet
--
-- Counts `calls_judged` and `failed_reads` from meth_common.sql, whose variables it takes, so
-- it counts exactly what the outputs hold. Columns: library, barcode, modality, context
-- (CG, CHG, CHH), kept, count.

SET VARIABLE cg_relation = 'mCG';
SET VARIABLE ch_relation = 'mCH';
.read meth_common.sql

COPY (
  SELECT split_part(block, ':', 1) AS library, block AS barcode, 'methylation' AS modality,
         CASE WHEN starts_with(name, 'CpG') THEN 'CG' ELSE left(name, 3) END AS context,
         kept AND read NOT IN (SELECT read FROM failed_reads) AS kept,
         count(*) AS count
  FROM calls_judged GROUP BY ALL
) TO (getvariable('out')) (FORMAT parquet);
