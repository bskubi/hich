-- hich: one QC table, from every partition's, summed.
--
--     alnbase-agg run qc_sum.sql -s parts='*.reads.parquet' -s out=reads.tsv
--
-- Every per-partition table (qc_hits.sql, qc_pairs.sql, filtered_*.sql) ends in a `count`
-- column and its other columns are the grain, so combining partitions is a sum over the
-- rest. The result is a tidy, tab-separated table, sorted.
--
-- VARIABLES
--   parts    the per-partition parquet files of one table (a glob).
--   out      the TSV to write.

COPY (
  SELECT COLUMNS(lambda c: c <> 'count'), sum("count")::BIGINT AS "count"
  FROM read_parquet(getvariable('parts'))
  GROUP BY ALL ORDER BY ALL
) TO (getvariable('out')) (FORMAT csv, DELIMITER '\t', HEADER true);
