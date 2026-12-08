-- hich: the mask of a run with `regions`: the run's mask, plus every part of the reference
-- outside the regions.
--
--     alnbase-agg run regions_mask.sql -s mask=mask.bed -s regions=regions.bed \
--         -s fai=genome.fa.fai -s out=regions_mask.bed
--
-- Every filter reads only the mask (mask.sql), so keeping the regions is masking the rest.
-- Both inputs are BEDs read as mask.sql reads them; regions may overlap. A contig without
-- a region is masked whole. Writes a three-column BED, in no particular order.

.read lib/load_contigs.sql

CREATE OR REPLACE MACRO bed_lines(line) AS
  trim(line) <> '' AND NOT starts_with(line, '#')
  AND NOT starts_with(line, 'track') AND NOT starts_with(line, 'browser');

CREATE OR REPLACE TABLE regions AS
SELECT f[1] AS chrom, f[2]::BIGINT AS start, f[3]::BIGINT AS "end"
FROM (SELECT string_split(line, chr(9)) AS f
      FROM read_csv(getvariable('regions'), header = false, columns = {'line': 'VARCHAR'},
                    delim = chr(1), quote = '', escape = '')
      WHERE bed_lines(line))
WHERE "end" > start;

COPY (
  -- The run's own mask.
  SELECT f[1] AS chrom, f[2]::BIGINT AS start, f[3]::BIGINT AS "end"
  FROM (SELECT string_split(line, chr(9)) AS f
        FROM read_csv(getvariable('mask'), header = false, columns = {'line': 'VARCHAR'},
                      delim = chr(1), quote = '', escape = '')
        WHERE bed_lines(line))
  UNION ALL
  -- The gap before each region that no earlier region covers.
  SELECT chrom, gap_start, gap_end
  FROM (SELECT chrom, start AS gap_end,
               coalesce(max("end") OVER (PARTITION BY chrom ORDER BY start, "end"
                                         ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING), 0) AS gap_start
        FROM regions)
  WHERE gap_end > gap_start
  UNION ALL
  -- After the last region; the whole contig when it has none.
  SELECT name, coalesce(max(r."end"), 0), length
  FROM contigs LEFT JOIN regions r ON r.chrom = name
  GROUP BY name, length
  HAVING coalesce(max(r."end"), 0) < length
) TO (getvariable('out')) (FORMAT csv, delim E'\t', header false);
