-- hich: contacts from one alnbase partition.
--
--     alnbase-agg run contacts.sql -s hits=hits_0_0.parquet -s fai=genome.fa.fai \
--         -s endedness=paired -s out=pairs_0_0.parquet
--
-- Reads the hits of one `alnbase query` partition (run with assets/query/alnbase/pairs.toml) and
-- writes one row per contact, flipped into the upper triangle and sorted by contig order,
-- then position. Nothing is filtered: every contact is stored, with the columns the
-- filters need.
--
-- The rule depends only on the endedness (paired or single-end):
--
--   paired   one contact per read pair, from each mate's primary alignment (neither
--            secondary nor supplementary), at its 5' end. Restricting the input to
--            primary records makes alnbase-agg's walk a single segment per mate, so
--            lib/hic_pairs.sql reports exactly that one mate-to-mate pair.
--   single   one contact per pair of consecutive alignments along the read. Every
--            alignment of a read is judged by the MAPQ of the read's primary alignment,
--            because aligners often give split pieces a low MAPQ even when the read's
--            primary is confident.
--
-- A read's duplicate status is taken from its primary record, as its MAPQ is. samtools
-- markdup -S flags every record of a duplicate read, split pieces included, so this
-- gives the same answer as each record's own flag.
--
-- VARIABLES
--   hits     one partition's hit table (or a glob of them).
--   fai      the reference index, for contig order.
--   endedness   'paired' or 'single'.
--   out      the parquet file to write.
--
-- The hit tables need the fields qname, is_first_in_template, mapq, is_reverse,
-- is_secondary, is_supplementary, is_duplicate, CB:Z and XL:i.

CREATE OR REPLACE VIEW hits AS
SELECT *, ref_name AS contig, CB AS block,
       NOT is_secondary AND NOT is_supplementary AS is_primary
FROM read_parquet(getvariable('hits'));

SET VARIABLE single_end = getvariable('endedness') = 'single';

CREATE OR REPLACE VIEW src AS
SELECT * REPLACE (
  CASE WHEN getvariable('single_end')
       THEN max(mapq) FILTER (WHERE is_primary) OVER (PARTITION BY qname)
       ELSE mapq END AS mapq)
FROM hits
WHERE getvariable('single_end') OR is_primary;

CREATE OR REPLACE TEMP TABLE fragment_dup AS
SELECT qname AS fragment, bool_or(is_duplicate) AS dup
FROM hits WHERE is_primary
GROUP BY qname;

.read lib/hic_overlap.sql
.read lib/hic_pairs.sql

CREATE OR REPLACE VIEW hic_selected AS
SELECT p.*, coalesce(d.dup, false) AS dup
FROM hic_pairs p LEFT JOIN fragment_dup d USING (fragment);

.read lib/load_contigs.sql
.read lib/hic_flip.sql

COPY (
  SELECT * EXCLUDE (i1, i2) FROM hic_pairs_flipped
  ORDER BY i1, i2, pos1, pos2
) TO (getvariable('out')) (FORMAT parquet);
