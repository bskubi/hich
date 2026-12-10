-- hich: the contacts that go into matrices.
--
--     SET VARIABLE pairs = 'pairs_*.parquet';
--     SET VARIABLE fai = 'genome.fa.fai';
--     SET VARIABLE mask = 'mask.bed';
--     SET VARIABLE fragments = 'digest.parquet';
--     .read contacts_selected.sql
--
-- Defines `pairs_judged`, every stored contact with whether it passes the filters (`kept`),
-- and `hic_selected`, the kept ones, which alnbase-agg's formats/pairs.sql and
-- formats/scool.sql write. filtered_pairs.sql counts `pairs_judged`, so the matrices and the
-- counts cannot disagree. A contact is kept if:
--
--   both sides are unique (UU)
--   the read pair is not a duplicate
--   least(mapq1, mapq2) reaches min_mapq
--   a side whose alignment covers fewer than short_piece_length read bases (span1, span2)
--     reaches short_piece_min_mapq: short pieces in interspersed repeats are the ones that
--     get placed wrongly with a confident MAPQ
--   a cis pair is at least the minimum distance for its orientation apart: unligated
--     fragments and dangling ends (inward, +-) and self-circles (outward, -+) are removed
--     without needing to know the digest
--   with a digest, a cis pair's sides are on different restriction fragments
--   both sides are on selected contigs and outside the mask
--
-- `pairs_judged_hich` holds hich's own verdict. A run's own rule (the contacts_filter
-- setting) is a file named contacts_filter.sql, found on the include path (alnbase-agg run
-- -I DIR), read after it, that may redefine `pairs_judged` from `pairs_judged_hich`. Without
-- one, the task is given assets/contacts_filter.sql, which changes nothing.
--
-- VARIABLES
--   pairs              the stored pairs tables (a file or a glob).
--   fai                the reference index; read by lib/load_contigs.sql.
--   mask               a BED of regions to remove; read by mask.sql.
--   fragments          the binned restriction fragments (parquet, from fragment_bins.sql). A
--                      run without a digest passes assets/NO_FRAGMENTS, an empty table.
--   chromosomes        comma-separated contigs to keep; unset keeps every contig.
--   min_mapq           default 30.
--   short_piece_length    a side covering fewer read bases is a short piece. Default 50; 0
--                         turns the rule off.
--   short_piece_min_mapq  minimum MAPQ of a short piece. Default 60.
--   min_distance_in    minimum cis distance for inward pairs (+-). Default 1000.
--   min_distance_out   minimum cis distance for outward pairs (-+). Default 1000.
--   min_distance_same  minimum cis distance for same-strand pairs (++, --). Default 0.

.read mask.sql

-- The restriction fragments, binned once per reference and set of enzymes by
-- fragment_bins.sql (DIGEST): per 1 kb bin, its fragment starts and the last start before it.
CREATE OR REPLACE TABLE fragment_bins AS SELECT * FROM read_parquet(getvariable('fragments'));

-- The start of the fragment holding a 0-based position. The parameters are typed because
-- DuckDB 2.0 binds a macro's body when it is created, and cannot bind list_max over a list
-- of unknown type.
CREATE OR REPLACE MACRO fragment(starts BIGINT[], before BIGINT, pos0 BIGINT) AS
  coalesce(list_max(list_filter(starts, lambda x: x <= pos0)), before);

CREATE OR REPLACE VIEW pairs_judged_hich AS
SELECT p.*,
       pair_type = 'UU'
       AND NOT dup
       AND least(mapq1, mapq2) >= coalesce(getvariable('min_mapq'), 30)
       AND (span1 >= coalesce(getvariable('short_piece_length'), 50)
            OR mapq1 >= coalesce(getvariable('short_piece_min_mapq'), 60))
       AND (span2 >= coalesce(getvariable('short_piece_length'), 50)
            OR mapq2 >= coalesce(getvariable('short_piece_min_mapq'), 60))
       AND (chrom1 <> chrom2 OR abs(pos2 - pos1) >= CASE strand1 || strand2
              WHEN '+-' THEN coalesce(getvariable('min_distance_in'), 1000)
              WHEN '-+' THEN coalesce(getvariable('min_distance_out'), 1000)
              ELSE coalesce(getvariable('min_distance_same'), 0) END)
       -- Without a digest the fragments are NULL, and the test passes.
       AND (chrom1 <> chrom2 OR NOT coalesce(fragment(b1.starts, b1.before, pos1 - 1)
                                             = fragment(b2.starts, b2.before, pos2 - 1), false))
       AND chrom_selected(chrom1) AND chrom_selected(chrom2)
       -- Pair positions are 1-based; the mask is a BED.
       AND NOT masked(m1.intervals, pos1 - 1) AND NOT masked(m2.intervals, pos2 - 1) AS kept
FROM read_parquet(getvariable('pairs')) p
LEFT JOIN fragment_bins b1 ON b1.chrom = p.chrom1 AND b1.bin = (p.pos1 - 1) // 1000
LEFT JOIN fragment_bins b2 ON b2.chrom = p.chrom2 AND b2.bin = (p.pos2 - 1) // 1000
LEFT JOIN mask_lists m1 ON m1.chrom = p.chrom1 AND m1.bin = (p.pos1 - 1) // 1000000
LEFT JOIN mask_lists m2 ON m2.chrom = p.chrom2 AND m2.bin = (p.pos2 - 1) // 1000000;

CREATE OR REPLACE VIEW pairs_judged AS SELECT * FROM pairs_judged_hich;
.read contacts_filter.sql

-- What the matrices hold. contacts_scool.sql narrows it to the run's cells.
CREATE OR REPLACE VIEW pairs_kept AS SELECT * EXCLUDE (kept) FROM pairs_judged WHERE kept;
CREATE OR REPLACE VIEW hic_selected AS SELECT * FROM pairs_kept;

.read lib/load_contigs.sql
