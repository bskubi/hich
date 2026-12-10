-- hich: the region mask and the chromosome selection, read by meth_common.sql and
-- contacts_selected.sql.
--
--     SET VARIABLE mask = 'blacklist.bed';
--     SET VARIABLE chromosomes = 'chr1,chr2';
--     .read mask.sql
--
-- `mask` is a BED file: 0-based, half-open intervals, as every BED is. Columns after the
-- third, and comment, track and browser lines, are ignored; intervals may overlap. A run
-- without a mask passes assets/NO_MASK, which is empty.
--
-- Defines `mask_lists`, one row per contig and 1 Mb bin with the intervals that touch it,
-- and `masked(intervals, pos0)`: whether a 0-based position lies in one of them. A caller
-- LEFT JOINs mask_lists on contig and bin (pos0 // 1000000) and passes its `intervals`;
-- a bin without intervals passes NULL, which is not masked.
--
-- A join, not a subquery per position: DuckDB runs a correlated subquery by first
-- collecting every distinct (contig, position) of its input in memory, even with an empty
-- mask. Over a whole single-cell run's methylation calls that ran out of 48 GB.

CREATE OR REPLACE TABLE mask_bins AS
SELECT chrom, start, "end", unnest(range(start // 1000000, ("end" - 1) // 1000000 + 1)) AS bin
FROM (
  -- One string per line, split on tabs, so a BED with any number of columns reads.
  SELECT f[1] AS chrom, f[2]::BIGINT AS start, f[3]::BIGINT AS "end"
  FROM (SELECT string_split(line, chr(9)) AS f
        FROM read_csv(getvariable('mask'), header = false, columns = {'line': 'VARCHAR'},
                      delim = chr(1), quote = '', escape = '')
        WHERE trim(line) <> '' AND NOT starts_with(line, '#')
          AND NOT starts_with(line, 'track') AND NOT starts_with(line, 'browser')))
WHERE "end" > start;

-- `chromosomes` is a comma-separated list of the contigs to keep; unset keeps every contig.
CREATE OR REPLACE MACRO chrom_selected(contig) AS
  getvariable('chromosomes') IS NULL
  OR list_contains(string_split(getvariable('chromosomes'), ','), contig);

CREATE OR REPLACE TABLE mask_lists AS
SELECT chrom, bin, list({'start': start, 'end': "end"}) AS intervals
FROM mask_bins
GROUP BY chrom, bin;

-- Typed, because DuckDB 2.0 binds a macro's body when it is created.
CREATE OR REPLACE MACRO masked(intervals STRUCT("start" BIGINT, "end" BIGINT)[], pos0 BIGINT) AS
  coalesce(list_bool_or(list_transform(intervals,
    lambda iv: pos0 >= iv.start AND pos0 < iv."end")), false);
