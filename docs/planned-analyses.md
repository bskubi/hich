# Planned analyses (not started)

Four analyses to make easy, proposed 2026-11-15. Every one can be computed from what a run
already stores: `results/hits/*.parquet` keeps each methylation call with its fragment
(`qname`), alignment (`record_id`), cell (`CB`), position, state, duplicate flag and MAPQ,
and `results/pairs/*.parquet` keeps every contact with both strands, pair type and duplicate
flag. Nothing new needs capturing at alignment.

## Shape

A command over a finished run's results, not pipeline steps, since bin sizes, ranges and
baselines change often while exploring:

```
hich analyze decay        results/ [--per cell|library|run] [--bins-per-decade 10]
hich analyze meth-corr    results/ [--max-distance 1Mb] [--context CG]
hich analyze meth-pairs   results/ [--baseline same-cell|other-cells|any]
hich analyze neighbours   results/ --resolution 10kb [--radius 1]
```

Each is a SQL file run by DuckDB that reuses hich's filters (`meth_common.sql`, the contact
selection), so the calls and contacts are exactly those in the outputs. Output: tidy TSV
with counts as well as rates, so results pool and get confidence intervals; optional PNG.
They can become pipeline steps later.

## 1. Distance decay, by orientation

Cis contacts passing the filters, in log-spaced distance bins, split into +-, -+, ++, --:
counts and contact probability (count / bin width / total cis), per cell, library or run.
Optionally before the filters too, to show where the orientations converge (choosing the
cis distance minimums). `qc/contact_distance.tsv` already has the unfiltered per-library
version.

## 2. Methylation correlation over linear distance

- Short range (within a read): pairs of calls on the same alignment; per distance: pairs,
  both-methylated rate, each end's rate, phi (Pearson on binary calls).
- Long range (kb to Mb): all-pairs is too costly. For log-spaced lags, ASOF-join each CpG
  site to the first site at least that lag away (about one partner per site per lag), and
  correlate per-site levels (coverage-weighted, minimum coverage). Single-cell: the same per
  cell on its calls, pooled as counts.
- Long-range correlation mostly reflects regional methylation (PMDs, CpG islands); compare
  with a shuffled-region baseline.

## 3. As 2, stratified by same molecule vs different molecules

Three strata:

1. Same alignment: both calls on one contiguous piece of DNA (the short-range curve of 2).
2. Same molecule across a junction: one fragment, different alignments (mates or split
   pieces); distance is the contact's genomic distance, or trans.
3. Different molecules: the baseline.

- Not every two-alignment fragment is ligated: inward mates within ~1 kb are usually one
  unligated piece. Restrict stratum 2 to fragments passing the contact filters, or split it
  by orientation.
- Matched-site baseline: for each same-molecule pair (site a, site b), pair the call at a
  with a call at b from another molecule, so site and regional effects cancel. Single-cell:
  other molecule from the same cell (only two alleles) or other cells (population); offer
  both. Bulk: any other read covering b, sampled.
- Output per distance bin and stratum: pairs, molecules, phi, concordance; pairs weighted
  per molecule so CpG-dense molecules do not dominate.

## 4. Contact neighbourhood: is one contact predictive of others nearby?

Per cell, at a resolution (e.g. 10 kb): P(a bin pair within +-k bins has a contact | bin
pair (i, j) has one) vs | it has none, and their odds ratio, by distance |j - i|. Contacts of
the same fragment and duplicates excluded (a multi-contact single-end read would count as
its own neighbour). Baselines: distance-preserving shuffle (expected from P(s) alone), and
other cells (separates the cell's own structure from population features: TADs, loops).

## Open decisions

1. A standalone `hich analyze` (proposed) or pipeline steps.
2. Analysis 3: are the three strata right, and is "passes the contact filters" the test for
   a real junction?
3. Analysis 4: "nearby" as +-k bins in both dimensions (k = 1 default), or a bp radius.
4. Output: TSV only, or PNGs too (adds matplotlib).
