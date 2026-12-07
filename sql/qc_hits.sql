-- hich: QC counts from one alnbase partition's hits, before any filter.
--
--     alnbase-agg run qc_hits.sql -s hits=hits_0_0.parquet -s layout=paired -s out=hits_0_0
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
--
-- A read pair is counted once, at its first mate's primary record (single-end: the read's
-- primary record), and `mapped` and `duplicate` are that record's. alnbase writes a row for
-- every record, unmapped ones included, so every read is here. The library is the barcode
-- up to its first ':' (hich's barcodes are `<library>` or `<library>:<cell>`).
-- The methylation tables are empty for a Hi-C-only run.
--
-- VARIABLES
--   hits     one partition's hit table.
--   layout   'paired' or 'single'.
--   out      the prefix of the files written.

CREATE OR REPLACE VIEW hits AS
SELECT *, CB AS barcode, split_part(CB, ':', 1) AS library,
       NOT is_secondary AND NOT is_supplementary AS is_primary,
       CASE WHEN is_first_in_template OR getvariable('layout') = 'single' THEN 1 ELSE 2 END AS mate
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
