-- hich: QC counts from one partition's stored contacts, before any filter.
--
--     alnbase-agg run qc_pairs.sql -s pairs=pairs_0_0.parquet -s out=pairs_0_0
--
-- Writes one table per file, `<out>.<table>.parquet`, each ending in a `count` column (see
-- qc_hits.sql). Every table but the first counts UU contacts only, both sides unique:
--
--   contact_types     library, barcode, pair_type, duplicate
--   contact_cis       library, barcode, duplicate, class     trans, or cis by distance:
--                                                           <1 kb, 1-10 kb, 10-20 kb, >=20 kb
--   contact_distance  library, orientation, distance, duplicate   cis contacts by distance,
--                                                           in bins of 0.1 log10; `distance`
--                                                           is the bin's lower edge in bp
--   contact_chroms    library, chrom1, chrom2, duplicate
--
-- The orientation-by-distance counts are what `contacts.cis_min_distance` is chosen from:
-- the four orientations converge above the distance where ligation artefacts stop.
--
-- VARIABLES
--   pairs    one partition's pairs table (contacts.sql).
--   out      the prefix of the files written.

CREATE OR REPLACE VIEW pairs AS
SELECT *, block AS barcode, split_part(block, ':', 1) AS library, dup AS duplicate,
       abs(pos2 - pos1) AS distance_bp
FROM read_parquet(getvariable('pairs'));

COPY (
  SELECT library, barcode, pair_type, duplicate, count(*) AS count
  FROM pairs GROUP BY ALL
) TO (getvariable('out') || '.contact_types.parquet') (FORMAT parquet);

COPY (
  SELECT library, barcode, duplicate,
         CASE WHEN chrom1 <> chrom2 THEN 'trans'
              WHEN distance_bp < 1000 THEN 'cis <1 kb'
              WHEN distance_bp < 10000 THEN 'cis 1-10 kb'
              WHEN distance_bp < 20000 THEN 'cis 10-20 kb'
              ELSE 'cis >=20 kb' END AS class,
         count(*) AS count
  FROM pairs WHERE pair_type = 'UU' GROUP BY ALL
) TO (getvariable('out') || '.contact_cis.parquet') (FORMAT parquet);

COPY (
  SELECT library, strand1 || strand2 AS orientation,
         CASE WHEN distance_bp = 0 THEN 0
              ELSE round(10 ** (floor(log10(distance_bp) * 10) / 10))::BIGINT END AS distance,
         duplicate, count(*) AS count
  FROM pairs WHERE pair_type = 'UU' AND chrom1 = chrom2 GROUP BY ALL
) TO (getvariable('out') || '.contact_distance.parquet') (FORMAT parquet);

COPY (
  SELECT library, chrom1, chrom2, duplicate, count(*) AS count
  FROM pairs WHERE pair_type = 'UU' GROUP BY ALL
) TO (getvariable('out') || '.contact_chroms.parquet') (FORMAT parquet);
