-- hich: how many contacts of one partition pass the filters.
--
--     alnbase-agg run filtered_pairs.sql -s pairs=pairs_0_0.parquet -s fai=genome.fa.fai \
--         -s mask=mask.bed -s fragments=fragments.parquet -s out=pairs_0_0.filtered_contacts.parquet
--
-- Counts `pairs_judged` from contacts_selected.sql, whose variables it takes, so it counts
-- exactly what the matrices hold. Columns: library, barcode, modality, context, kept, count.

.read contacts_selected.sql

COPY (
  SELECT split_part(block, ':', 1) AS library, block AS barcode, 'contacts' AS modality,
         NULL::VARCHAR AS context, kept, count(*) AS count
  FROM pairs_judged GROUP BY ALL
) TO (getvariable('out')) (FORMAT parquet);
