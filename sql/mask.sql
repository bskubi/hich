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
-- Defines `masked(contig, pos0)`: whether a 0-based position lies in any interval. Each
-- interval is listed under every 1 Mb bin it touches, so a lookup joins on contig and bin
-- and checks the range, rather than comparing against the whole mask.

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

CREATE OR REPLACE MACRO masked(contig, pos0) AS EXISTS (
  SELECT 1 FROM mask_bins m
  WHERE m.chrom = contig AND m.bin = pos0 // 1000000 AND pos0 >= m.start AND pos0 < m."end");
