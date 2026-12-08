-- hich: one row of QC per barcode, the cells, and what the filters kept.
--
--     alnbase-agg run qc_summary.sql -s reads=reads.tsv -s contact_cis=contact_cis.tsv \
--         -s meth_calls=meth_calls.tsv -s filtered=filtered_counts.tsv -s mode=single_cell \
--         -s min_reads=1000
--
-- Reads the combined tables (qc_sum.sql). A run without contacts or without methylation
-- passes the empty tables in assets/qc_empty instead. Writes:
--
--   summary.tsv        one row per barcode: read pairs, mapped, duplicates, non-duplicate
--                      mapped pairs; UU contacts that are not duplicates, the fraction cis
--                      and the fraction cis at 20 kb or more; CG and CH calls and the
--                      fraction methylated; the library's complexity (below); and is_cell
--   cells.tsv          library, barcode of every cell; read by the per-cell outputs
--   filtered.tsv       library, barcode, modality, context, kept, count: the contacts and
--                      calls the outputs hold (kept) and the rest; a barcode that is not a
--                      cell keeps nothing
--
-- Complexity: library_size estimates the distinct molecules among the mapped read pairs,
-- by the Lander-Waterman model Picard and samtools markdup use: unique = C (1 - e^(-mapped/C)),
-- solved for C by Newton's method. unique_2x and unique_10x are the non-duplicate mapped read
-- pairs expected at 2 and 10 times the depth. The model assumes every molecule is equally
-- likely to be read, so with PCR bias it overestimates the gain. Empty without duplicates.
--
-- A barcode is a cell if its non-duplicate mapped read pairs reach `min_reads`, it passes
-- each other threshold that is set, and, with an allow-list, the list names it. Without `min_reads` no barcode is called a cell
-- (is_cell is empty), and the run writes no per-cell output. In a bulk run every library is
-- its one barcode, and is_cell is true.
--
-- VARIABLES
--   reads, contact_cis, meth_calls, filtered   the combined tables.
--   mode           'bulk' or 'single_cell'.
--   min_reads      non-duplicate mapped read pairs (single-end: reads).
--   min_contacts   UU contacts that are not duplicates.
--   min_cg_calls   CG calls.
--   max_ch_level   the fraction of CH calls that are methylated (conversion).
--   barcodes       a file of allowed barcodes, one per line, read when use_barcodes is
--                  true (a run without a list passes an empty file and no use_barcodes).

-- Typed, so the empty tables of a missing modality read like full ones.
CREATE OR REPLACE VIEW reads AS SELECT * FROM read_csv(getvariable('reads'), delim = '\t',
  header = true, types = {'mapped': 'BOOLEAN', 'duplicate': 'BOOLEAN', 'count': 'BIGINT'});
CREATE OR REPLACE VIEW contact_cis AS SELECT * FROM read_csv(getvariable('contact_cis'), delim = '\t',
  header = true, types = {'duplicate': 'BOOLEAN', 'count': 'BIGINT'});
CREATE OR REPLACE VIEW meth_calls AS SELECT * FROM read_csv(getvariable('meth_calls'), delim = '\t',
  header = true, types = {'methylated': 'BOOLEAN', 'count': 'BIGINT'});
CREATE OR REPLACE VIEW filtered AS SELECT * FROM read_csv(getvariable('filtered'), delim = '\t',
  header = true, types = {'context': 'VARCHAR', 'kept': 'BOOLEAN', 'count': 'BIGINT'});

CREATE OR REPLACE TABLE summary AS
WITH r AS (
  SELECT library, barcode, sum(count) AS read_pairs,
         sum(count) FILTER (WHERE mapped) AS mapped,
         sum(count) FILTER (WHERE mapped AND duplicate) AS duplicates
  FROM reads
  GROUP BY ALL
), c AS (
  SELECT barcode, sum(count) AS contacts,
         sum(count) FILTER (WHERE class <> 'trans') AS cis,
         sum(count) FILTER (WHERE class = 'cis >=20 kb') AS cis_20kb
  FROM contact_cis
  WHERE NOT duplicate GROUP BY ALL
), m AS (
  SELECT barcode,
         sum(count) FILTER (WHERE context = 'CG') AS cg_calls,
         sum(count) FILTER (WHERE context = 'CG' AND methylated) AS cg_methylated,
         sum(count) FILTER (WHERE context <> 'CG') AS ch_calls,
         sum(count) FILTER (WHERE context <> 'CG' AND methylated) AS ch_methylated
  FROM meth_calls
  GROUP BY ALL
)
SELECT r.library, r.barcode, r.read_pairs, coalesce(r.mapped, 0) AS mapped,
       coalesce(r.duplicates, 0) AS duplicates,
       coalesce(r.mapped, 0) - coalesce(r.duplicates, 0) AS nondup_mapped,
       coalesce(c.contacts, 0) AS contacts,
       round(c.cis / c.contacts, 4) AS cis_fraction,
       round(c.cis_20kb / c.contacts, 4) AS cis_20kb_fraction,
       coalesce(m.cg_calls, 0) AS cg_calls,
       round(m.cg_methylated / m.cg_calls, 4) AS cg_level,
       coalesce(m.ch_calls, 0) AS ch_calls,
       round(m.ch_methylated / m.ch_calls, 4) AS ch_level
FROM r LEFT JOIN c USING (barcode) LEFT JOIN m USING (barcode);

-- x = mapped / C solves (1 - e^(-x)) / x = nondup_mapped / mapped; Newton from x = 1 / ratio,
-- above the root, converges without overshooting.
CREATE OR REPLACE TABLE summary AS
SELECT * EXCLUDE (x), round(mapped / x)::BIGINT AS library_size,
       round(mapped / x * (1 - exp(-2 * x)))::BIGINT AS unique_2x,
       round(mapped / x * (1 - exp(-10 * x)))::BIGINT AS unique_10x
FROM (
  SELECT *, CASE WHEN duplicates > 0 AND nondup_mapped > 0 THEN
    list_reduce(range(40), lambda x, i: x - (1 - exp(-x) - x * nondup_mapped / mapped)
                                           / (exp(-x) - nondup_mapped / mapped),
                mapped / nondup_mapped) END AS x
  FROM summary
);

CREATE OR REPLACE TABLE summary AS
SELECT *, CASE
    WHEN getvariable('mode') = 'bulk' THEN true
    WHEN getvariable('min_reads') IS NULL THEN NULL
    ELSE nondup_mapped >= getvariable('min_reads')
         AND (getvariable('min_contacts') IS NULL OR contacts >= getvariable('min_contacts'))
         AND (getvariable('min_cg_calls') IS NULL OR cg_calls >= getvariable('min_cg_calls'))
         AND (getvariable('max_ch_level') IS NULL OR coalesce(ch_level, 0) <= getvariable('max_ch_level'))
         AND (NOT coalesce(getvariable('use_barcodes'), false)
              OR barcode IN (SELECT trim(barcode) FROM read_csv(getvariable('barcodes'), header = false,
                                                                columns = {'barcode': 'VARCHAR'},
                                                                delim = chr(1), quote = '')))
  END AS is_cell
FROM summary;

COPY (SELECT * FROM summary ORDER BY library, barcode)
  TO 'summary.tsv' (FORMAT csv, DELIMITER '\t', HEADER true);
COPY (SELECT library, barcode FROM summary WHERE is_cell ORDER BY library, barcode)
  TO 'cells.tsv' (FORMAT csv, DELIMITER '\t', HEADER true);

-- A barcode that is not a cell loses what the filters kept.
COPY (
  SELECT library, barcode, modality, context, kept AND coalesce(is_cell, true) AS kept,
         sum(count) AS count
  FROM filtered JOIN summary USING (library, barcode)
  GROUP BY ALL
  ORDER BY library, barcode, modality, context NULLS FIRST, kept DESC
) TO 'filtered.tsv' (FORMAT csv, DELIMITER '\t', HEADER true);
