# 0003. Finding mate overlap

Status: Accepted
Date: 2026-10-21

## Context

Where the two mates of a read pair reach far enough to meet, the same
fragment bases were read twice. `alnbase overlap` soft-clips one mate's copy
so methylation calls count each base once. Contacts are not affected:
paired-end contacts come from each mate's primary alignment, one per pair.

The earlier `alnbase overlap` estimated a fragment length from every pair of
bases the two mates aligned to the same reference position, then accepted it
only if it passed six tests (support, past-end, anchor, span, mismatch
fraction, rival lengths). On the test datasets it left overlaps unresolved
when a ligation junction fell inside the overlap and one mate's tail was
clipped, and when the overlap was 1–3 bases. Simulations of single read pairs,
aligned with bwa and bwameth as hich runs them, showed it also left overlaps
unresolved whenever one mate had an indel in the overlap, and in read-through
when bwa aligned a few adapter bases. Each refusal leaves the whole overlap
counted twice. The tests' thresholds had no principled values, and the
estimator, with quality consensus and its options, was about 1,500 lines.

Alternatives considered and rejected:

- Counting each reference position once per pair at aggregation (what Bismark's
  `--no_overlap` does): every downstream aggregation would have to apply it.
- Sequence-only overlap detection (FLASH, NGmerge, fastp): ignores the
  alignments; in the simulations it fails on indels and short overlaps and
  merges pairs that do not overlap.
- Requiring the overlap to reach a read end, with a mismatch allowance and a
  read-through check: catches more repeated-locus cases, but leaves the whole
  overlap counted twice when a tail error or indel sits at R1's 3' end, and
  adds three thresholds.

## Decision

`alnbase overlap` finds the overlap with one rule, stated for R1 kept
(`--keep r2` swaps the mates):

1. A base of R2 is pairable when it is aligned to the same reference position
   as a base of R1, on the opposite strand.
2. Take R2's pairable base nearest its 5' end, and its partner in R1 (the one
   nearest R1's 3' end if there are several).
3. Step R2 toward its 5' end and R1 toward its 3' end while the bases read as
   copies of one fragment base. This carries the edge through bases the
   aligner clipped. It stops at the first disagreement or at the end of either
   read.
4. Soft-clip R2 from there through its 3' end, in every record of R2.

Removed from `alnbase overlap`: the fragment-length estimator and its options,
quality consensus (raising or lowering qualities where the mates agree or
disagree), `--keep score`, clipping the kept mate's adapter, trimming indels
at the kept mate's 3' end, `--on-unresolved` and the per-template diagnostic
tags. Kept: `--keep r1|r2` (default now `r1`), `--contained`,
`--split-secondary`, `--clip-mode`, `--stale-tags`, the `XL` length tag and a
smaller statistics file.

## Consequences

- Known limits, all rare:
  - a locus read twice in one molecule (sister chromatids, homologues,
    concatemers) can clip R2 from a copy R1 did not read, so R2 loses bases
    only it read; none is counted twice;
  - a disagreement in a clipped tail stops step 3 early; the R2 bases left
    copy R1 bases that are not aligned, so nothing is counted twice;
  - bases next to a junction that each mate aligned to a different side are
    not pairable, so a few bases per affected pair are counted twice;
  - mates placed on different copies of a repeat are left alone; MAPQ below
    30 removes them downstream.
- Bases in the overlap keep their original qualities, so slightly different
  numbers of calls pass the base-quality filter (20).
- `XL` is the fragment length implied by where the clip starts. It is the true
  length whenever the clip starts in the right place.
- Statistics (`overlap.tsv`): templates, resolved, no overlap, inconsistent
  length, bases clipped, records dropped, records flagged contained.
- Changed with this record: `docs/architecture.md` (Overlap masking, tags),
  `docs/features.md` (known issues), `tests/check.py` (double-call wording, and
  read-2 calls allowed to be missing when a pair reads a locus twice).

## To verify

- On real data, the share of read pairs with a pairable base near R2's 5' end
  that is not part of the overlap (the repeated-locus limit).
