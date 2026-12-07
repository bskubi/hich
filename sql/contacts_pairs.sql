-- hich: one 4DN .pairs file from the selected contacts of every partition, for hictk.
--
--     alnbase-agg run contacts_pairs.sql -s pairs='pairs_*.parquet' \
--         -s fai=genome.fa.fai -s out=run.pairs
--
-- See contacts_selected.sql for which contacts are written and its variables.

.read contacts_selected.sql
.read formats/pairs.sql
