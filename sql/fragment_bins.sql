-- hich: the restriction fragments, binned for the same-fragment filter. Run once per
-- reference and set of enzymes (DIGEST), and kept as a reference file.
--
--     alnbase-agg run fragment_bins.sql -s fragments=fragments.bed -s out=fragments.parquet
--
-- One row per 1 kb bin of each contig: the fragment starts (the cut sites) in the bin, and
-- the last start before it, so contacts_selected.sql finds a side's fragment with an
-- equality join and a search of a short list (6 s and 1.3 GB for 50M pairs; a DuckDB ASOF
-- join took 40 s and 6 GB).
--
-- VARIABLES
--   fragments  a BED of restriction fragments that tile each contig, from `cooler digest`
--              (one per enzyme, concatenated: the union of their cut sites is used).
--   out        the parquet file to write.

COPY (
  WITH f AS (SELECT l[1] AS chrom, l[2]::BIGINT AS start, l[3]::BIGINT AS "end"
             FROM (SELECT string_split(line, chr(9)) AS l
                   FROM read_csv(getvariable('fragments'), header = false, columns = {'line': 'VARCHAR'},
                                 delim = chr(1), quote = '', escape = ''))),
       s AS (SELECT chrom, start // 1000 AS bin, list(DISTINCT start ORDER BY start) AS starts
             FROM f GROUP BY ALL),
       b AS (SELECT chrom, unnest(range(0, max("end") // 1000 + 1)) AS bin FROM f GROUP BY chrom)
  SELECT chrom, bin, coalesce(starts, []) AS starts,
         max(list_max(starts)) OVER (PARTITION BY chrom ORDER BY bin
                                    ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) AS before
  FROM b LEFT JOIN s USING (chrom, bin)
  ORDER BY chrom, bin
) TO (getvariable('out')) (FORMAT parquet);
