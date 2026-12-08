-- hich: QC counts from one alnbase partition's hits, before any filter.
--
--     alnbase-agg run qc_hits.sql -s hits=hits_0_0.parquet -s endedness=paired -s out=hits_0_0
--
-- Writes one table per file, `<out>.<table>.parquet`. Every table holds only counts, in a
-- last column `count`, so the tables of all partitions combine by summing (qc_sum.sql):
--
--   reads       library, barcode, mapped, duplicate        read pairs (single-end: reads)
--   mapq        library, mapq                              mapped primary records
--   meth_calls  library, barcode, context, methylated      methylation calls
--   mbias       library, mate, offset, context, methylated methylation calls by their
--                                                          offset from the read's 5' end
--   conversion  library, ch_calls, ch_methylated           reads (each mate on its own) by
--                                                          their CH calls; capped at 30
--   meth_cut_distance  library, context, distance, methylated
--                                                          methylation calls within 50 bp of a
--                                                          restriction cut site, by their
--                                                          distance from the nearest: 0 is the
--                                                          first base after the cut, negative
--                                                          before it; empty without a digest
--
-- A read pair is counted once, at its first mate's primary record (single-end: the read's
-- primary record), and `mapped` and `duplicate` are that record's. alnbase writes a row for
-- every record, unmapped ones included, so every read is here. The library is the barcode
-- up to its first ':' (hich's barcodes are `<library>` or `<library>:<cell>`).
-- The methylation tables are empty for a Hi-C-only run.
--
-- VARIABLES
--   hits     one partition's hit table.
--   endedness   'paired' or 'single'.
--   fragments  the binned restriction digest (fragment_bins.sql), or assets/NO_FRAGMENTS.
--   out      the prefix of the files written.

CREATE OR REPLACE VIEW hits AS
SELECT *, CB AS barcode, split_part(CB, ':', 1) AS library,
       NOT is_secondary AND NOT is_supplementary AS is_primary,
       CASE WHEN is_first_in_template OR getvariable('endedness') = 'single' THEN 1 ELSE 2 END AS mate
FROM read_parquet(getvariable('hits'));

-- One row per record: a record's fields are repeated on each of its hits.
CREATE OR REPLACE TEMP TABLE records AS
SELECT DISTINCT record_id, library, barcode, mate, is_primary, is_unmapped, is_duplicate, mapq
FROM hits;

COPY (
  SELECT library, barcode, NOT is_unmapped AS mapped, is_duplicate AS duplicate, count(*) AS count
  FROM records WHERE is_primary AND mate = 1
  GROUP BY ALL
) TO (getvariable('out') || '.reads.parquet') (FORMAT parquet);

COPY (
  SELECT library, mapq, count(*) AS count
  FROM records WHERE is_primary AND NOT is_unmapped
  GROUP BY ALL
) TO (getvariable('out') || '.mapq.parquet') (FORMAT parquet);

CREATE OR REPLACE VIEW calls AS
SELECT *, CASE WHEN starts_with(name, 'CpG') THEN 'CG' ELSE left(name, 3) END AS context,
       name IN ('CpG_methylated', 'CHG_methylated', 'CHH_methylated') AS methylated
FROM hits
WHERE name IN ('CpG_methylated', 'CpG_unmethylated', 'CHG_methylated',
               'CHG_unmethylated', 'CHH_methylated', 'CHH_unmethylated');

COPY (
  SELECT library, barcode, context, methylated, count(*) AS count
  FROM calls GROUP BY ALL
) TO (getvariable('out') || '.meth_calls.parquet') (FORMAT parquet);

COPY (
  SELECT library, mate, read_5p AS offset, context, methylated, count(*) AS count
  FROM calls GROUP BY ALL
) TO (getvariable('out') || '.mbias.parquet') (FORMAT parquet);

COPY (
  SELECT library, least(n, 30) AS ch_calls, least(m, 30) AS ch_methylated, count(*) AS count
  FROM (SELECT library, qname, mate, count(*) AS n, count(*) FILTER (WHERE methylated) AS m
        FROM calls WHERE context <> 'CG' GROUP BY ALL)
  GROUP BY ALL
) TO (getvariable('out') || '.conversion.parquet') (FORMAT parquet);

-- The cut sites near each call: fragment_bins.sql lists those within 50 bp of each 1 kb bin.
COPY (
  WITH near AS (
    SELECT library, context, methylated,
           refr_pos - list_max(list_filter(cuts, lambda x: x <= refr_pos)) AS after,
           list_min(list_filter(cuts, lambda x: x > refr_pos)) - refr_pos AS before
    FROM calls c
    JOIN (SELECT chrom, bin, list_transform(cuts, lambda x: x.cut) AS cuts
          FROM read_parquet(getvariable('fragments'))) b
      ON b.chrom = c.ref_name AND b.bin = c.refr_pos // 1000
  )
  SELECT library, context,
         CASE WHEN after IS NOT NULL AND (before IS NULL OR after <= before) THEN after ELSE -before END AS distance,
         methylated, count(*) AS count
  FROM near
  WHERE abs(distance) <= 50
  GROUP BY ALL
) TO (getvariable('out') || '.meth_cut_distance.parquet') (FORMAT parquet);
