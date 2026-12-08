-- hich: the restriction fragments, binned for the same-fragment filter. Run once per
-- reference and set of enzymes (DIGEST), and kept as a reference file.
--
--     alnbase-agg run fragment_bins.sql -s fragments=fragments.bed -s out=digest.parquet
--
-- One row per 1 kb bin of each contig: the fragment starts (the cut sites) in the bin, and
-- the last start before it, so contacts_selected.sql finds a side's fragment with an
-- equality join and a search of a short list (6 s and 1.3 GB for 50M pairs; a DuckDB ASOF
-- join took 40 s and 6 GB).
--
-- Each bin also lists the cut sites within 50 bp of it, as {cut, fill}: the
-- cut's 0-based position on the top strand (the first base after it) and the bases a
-- fill-in synthesizes there, the enzyme's 5' overhang (0 for blunt and 3' overhangs). The
-- methylation filters drop calls on [cut, cut + fill), and qc_hits.sql measures calls by
-- their distance from the nearest cut. cooler digest puts each fragment start 2 bp after
-- the cut (it adds one to Biopython's 1-based positions), so the cut is the start minus 2.
--
-- VARIABLES
--   fragments  a BED of restriction fragments that tile each contig, from `cooler digest`
--              (one per enzyme, concatenated: the union of their cut sites is used), with a
--              fourth column: the fill-in length of the enzyme that cut at the start.
--   out        the parquet file to write.

COPY (
  WITH f AS (SELECT l[1] AS chrom, l[2]::BIGINT AS start, l[3]::BIGINT AS "end",
                    coalesce(l[4]::INTEGER, 0) AS fill
             FROM (SELECT string_split(line, chr(9)) AS l
                   FROM read_csv(getvariable('fragments'), header = false, columns = {'line': 'VARCHAR'},
                                 delim = chr(1), quote = '', escape = ''))),
       s AS (SELECT chrom, start // 1000 AS bin, list(DISTINCT start ORDER BY start) AS starts
             FROM f GROUP BY ALL),
       b AS (SELECT chrom, unnest(range(0, max("end") // 1000 + 1)) AS bin FROM f GROUP BY chrom),
       -- A contig's first fragment starts at 0, not at a cut.
       cut AS (SELECT chrom, start - 2 AS cut, max(fill) AS fill FROM f WHERE start > 0 GROUP BY ALL),
       c AS (SELECT chrom, bin, list({'cut': cut, 'fill': fill} ORDER BY cut) AS cuts
             FROM (SELECT *, unnest(range(greatest(cut - 50, 0) // 1000, (cut + 50) // 1000 + 1)) AS bin FROM cut)
             GROUP BY ALL)
  SELECT chrom, bin, coalesce(starts, []) AS starts,
         max(list_max(starts)) OVER (PARTITION BY chrom ORDER BY bin
                                    ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) AS before,
         coalesce(cuts, []) AS cuts
  FROM b LEFT JOIN s USING (chrom, bin) LEFT JOIN c USING (chrom, bin)
  ORDER BY chrom, bin
) TO (getvariable('out')) (FORMAT parquet);
