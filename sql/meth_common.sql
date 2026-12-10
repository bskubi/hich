-- hich: methylation calls from every alnbase partition, filtered and counted into sites.
--
--     .read meth_common.sql
--
-- Read by meth_bedgraph.sql, meth_amethyst.sql and meth_cellinfo.sql, which each add one
-- alnbase-agg format writer. The hits come from one `alnbase query` run with
-- assets/query/ctot.toml or mctot.toml, whose query names are the same, so this file reads
-- either chemistry. "Methylated" means methylated in both: the query file decides which
-- read base that is.
--
-- `calls_judged` marks whether each call passes the call filters (`kept`); `resolved_all`
-- then drops the reads that fail the conversion filter. filtered_meth.sql counts both, so
-- the outputs and the counts cannot disagree. A call is kept if:
--
--   its record is not a duplicate (samtools markdup flags every record of a duplicate read)
--   its record is not QC-failed (a mate alnbase overlap found entirely inside the other)
--   its record's own MAPQ reaches min_mapq
--   its base quality reaches min_base_quality
--   it is outside the trimmed bases at either end of its read
--   it is on a selected contig and outside the mask
--   it is not on a base a fill-in synthesized: within [cut, cut + fill) of a restriction cut
--   site (fragment_bins.sql), on either strand. The fill-in copies the enzyme's 5' overhang
--   from unmethylated (or methylated) nucleotides at every junction and dangling end, so
--   those calls report the nucleotides, not the genome. A site that was not cut loses its
--   calls there too.
--   its read passes the conversion filter (`failed_reads`), judged on the read's calls
--   that pass the filters above
--
-- The conversion filter drops a read with at least min_ch_calls CH calls of which more
-- than max_ch_fraction are methylated: under CtoT that is under-conversion, under mCtoT
-- over-conversion. In mammalian cells outside neurons, real CH methylation is low. A read
-- with fewer CH calls is not judged.
--
-- Only the calls of the relations the format writes are kept after the filter, so a CG file
-- never holds the CH calls in memory: `relation` (Amethyst H5, bedGraph), or `cg_relation`
-- and `ch_relation` (cellInfo).
--
-- VARIABLES
--   hits              every partition's hit table (a glob).
--   fai               the reference index; read by lib/load_contigs.sql.
--   mask              a BED of regions to remove; read by mask.sql.
--   fragments         the binned restriction digest (fragment_bins.sql), whose cut sites
--                     give the fill-in bases; assets/NO_FRAGMENTS without a digest.
--   fill_in           the bases dropped from each cut site; unset uses each enzyme's fill-in
--                     length (its 5' overhang), 0 keeps them all.
--   chromosomes       comma-separated contigs to keep; unset keeps every contig.
--   trim_r1_5p, trim_r1_3p, trim_r2_5p, trim_r2_3p
--                     bases to ignore at each end of each mate. Default 0.
--   single_end        true for single-end reads, which are trimmed as read 1.
--   min_mapq          default 30.
--   min_base_quality  default 20.
--   max_ch_fraction   default 0.5.
--   min_ch_calls      CH calls a read needs to be judged. Default 3.
--   relation          the relation written (mCG, mCHG, mCHH or mCH); cellInfo sets
--                     cg_relation and ch_relation instead.
--
-- The hit tables need the fields qname, is_first_in_template, mapq, is_duplicate,
-- is_qc_fail and CB:Z.

.read mask.sql

CREATE OR REPLACE TABLE fragment_bins AS SELECT chrom, bin, cuts FROM read_parquet(getvariable('fragments'));

-- Whether a 0-based position lies on the fill-in bases of one of `cuts`.
CREATE OR REPLACE MACRO filled_in(cuts, pos0) AS coalesce(list_bool_or(list_transform(cuts,
  lambda c: c.cut <= pos0 AND pos0 < c.cut + coalesce(getvariable('fill_in'), c.fill))), false);

CREATE OR REPLACE VIEW calls_judged AS
SELECT h.*, ref_name AS contig, CB AS block,
       {'qname': qname, 'mate': is_first_in_template} AS read,
       NOT is_duplicate
       AND NOT is_qc_fail
       AND mapq >= coalesce(getvariable('min_mapq'), 30)
       AND qual >= coalesce(getvariable('min_base_quality'), 20)
       -- read_5p and read_3p count from each end of the read as sequenced, from 0.
       AND CASE WHEN is_first_in_template OR coalesce(getvariable('single_end'), false)
                THEN read_5p >= coalesce(getvariable('trim_r1_5p'), 0)
                     AND read_3p >= coalesce(getvariable('trim_r1_3p'), 0)
                ELSE read_5p >= coalesce(getvariable('trim_r2_5p'), 0)
                     AND read_3p >= coalesce(getvariable('trim_r2_3p'), 0) END
       AND chrom_selected(ref_name)
       AND NOT masked(mk.intervals, refr_pos)
       AND NOT filled_in(b.cuts, refr_pos) AS kept
FROM read_parquet(getvariable('hits')) h
LEFT JOIN fragment_bins b ON b.chrom = h.ref_name AND b.bin = h.refr_pos // 1000
LEFT JOIN mask_lists mk ON mk.chrom = h.ref_name AND mk.bin = h.refr_pos // 1000000
WHERE name IN ('CpG_methylated', 'CpG_unmethylated', 'CHG_methylated',
               'CHG_unmethylated', 'CHH_methylated', 'CHH_unmethylated');

CREATE OR REPLACE VIEW src AS SELECT * EXCLUDE (kept) FROM calls_judged WHERE kept;

CREATE OR REPLACE VIEW measure (measure, name, category) AS VALUES
  ('mCG',  'CpG_methylated', 'methylated'), ('mCG',  'CpG_unmethylated', 'unmethylated'),
  ('mCHG', 'CHG_methylated', 'methylated'), ('mCHG', 'CHG_unmethylated', 'unmethylated'),
  ('mCHH', 'CHH_methylated', 'methylated'), ('mCHH', 'CHH_unmethylated', 'unmethylated'),
  ('mCH',  'CHG_methylated', 'methylated'), ('mCH',  'CHG_unmethylated', 'unmethylated'),
  ('mCH',  'CHH_methylated', 'methylated'), ('mCH',  'CHH_unmethylated', 'unmethylated');

CREATE OR REPLACE VIEW relation (relation, measure, main, other) AS VALUES
  ('mCG',  'mCG',  ['methylated'], ['unmethylated']),
  ('mCHG', 'mCHG', ['methylated'], ['unmethylated']),
  ('mCHH', 'mCHH', ['methylated'], ['unmethylated']),
  ('mCH',  'mCH',  ['methylated'], ['unmethylated']);

.read lib/filters.sql

-- The query names of the relations written, as a constant list: DuckDB filters with it as
-- it reads the file, where a subquery here became a join and held every call in memory.
SET VARIABLE written = (SELECT list(DISTINCT name) FROM relation_names
                         WHERE relation IN (getvariable('relation'), getvariable('cg_relation'),
                                            getvariable('ch_relation')));
SELECT CASE WHEN getvariable('written') IS NULL
            THEN error('meth_common.sql: set `relation`, or `cg_relation` and `ch_relation`')
       END;

-- A table, not a view. alnbase-agg counts the sites one contig at a time (0.9.1), and a view
-- here would be counted again for every contig. Stored, it is also counted in a query of its
-- own, so it does not share the memory limit with the site count.
CREATE OR REPLACE TABLE failed_reads AS
SELECT read FROM read_relation
WHERE relation = 'mCH'
  AND den >= coalesce(getvariable('min_ch_calls'), 3)
  AND num::DOUBLE / den > coalesce(getvariable('max_ch_fraction'), 0.5);

-- What the outputs count. The per-cell files narrow it to the run's cells.
CREATE OR REPLACE VIEW resolved_all AS
SELECT * FROM src
WHERE list_contains(getvariable('written'), name)
  AND read NOT IN (SELECT read FROM failed_reads);
CREATE OR REPLACE VIEW resolved AS SELECT * FROM resolved_all;

.read lib/count_sites.sql

-- The two cytosines of a CG are added together onto the plus-strand one. CH contexts are
-- not palindromic and stay per strand.
SET VARIABLE merge = 'mCG';
.read lib/merge_strands.sql

.read lib/load_contigs.sql
