# 0007. minibwa as the only aligner

Status: Amended by [0009](0009-bwa-mem3.md) on 2026-12-16: bwa-mem3 is the default aligner, and minibwa runs with `aligner: minibwa`, as described here.
Date: 2026-11-17

## Context

hich aligned with three tools: bwa or bwa-mem2 for Hi-C and TAPS (`mCtoT`), and bwameth
(running bwa or bwa-mem2 on a converted genome) for bisulfite and EM-seq (`CtoT`). Each
brought its own index, options and workarounds: bwameth's scoring overrides and
`--do-not-penalize-chimeras`, its single-token option parsing, its `YD` strand tag, bwa's
`-M` labelling split pieces secondary (which needed `alnbase overlap --split-secondary`),
and an `aligner` setting choosing between bwa and bwa-mem2.

minibwa (Li and Homer, arXiv 2606.15357, 2026) is bwa-mem's successor: the same
variable-length FM-index seeds, with minimap2-style chaining, ungapped-first SIMD
alignment, batched and prefetched seeding, and native directional bisulfite mapping
(`--meth`, a three-letter index of the genome). It writes bwa-mem-style SAM. `--hic` is
`-5P`, the 5'-most piece as primary and no pairing; split pieces are supplementary.

Measured in `hich_planning/` (2026-11-17), against hich's settings at the time:

- **Hi-C** (`bwa_sweep/README.md`, follow-up 5; 100k real HindIII pairs and 50k simulated
  DpnII pairs, hg38): `minibwa --hic -s 20 -m 20` against `bwa mem -5SPM -T 20 -c 50`.
  - CPU: 2-3.5x less.
  - Contacts kept by hich's filters: 57.2% against 58.0% of pairs.
  - Simulation, MAPQ >= 30: 70.8% correct against 70.7%; wrong pairs 0.33% against 0.09%.
  - minibwa's defaults (`-s 30 -m 25`) lose about 12% of contacts: a 20-25 bp 5' piece
    before a junction has one seed, which scores below `-m 25`.
- **Wrong placements** (`minibwa/README.md`): every wrong MAPQ >= 30 pair, from either
  aligner, has a mate whose 5' piece is <= 50 bp, mostly in interspersed repeats; none fall
  in the ENCODE blacklist. minibwa's MAPQ is overconfident for those pieces. Requiring MAPQ
  60 for them leaves 31 wrong pairs (bwa: 17) of about 33,000 correct. This is the contact
  filter `contacts_short_piece_length` / `contacts_short_piece_min_mapq` (50 / 60).
- **Methylation** (`minibwa/README.md`; hich's own test datasets, and chr21 sequence
  simulated by hich's simulator, run through hich): `minibwa --meth` against bwameth.
  - Test datasets: methylation-only calls identical (all correct, none wrong or missing).
  - chr21, calls at MAPQ >= 30: 88.06% of truth calls correct against 88.02%
    (methylation), 86.00% against 85.47% (co-assay); no wrong calls from either.
  - Aligner CPU: about 7x less (methylation), 3x (co-assay), on a 40 Mb reference.
  - SEQ is the read as sequenced and NM is conversion-aware. There is no `YD` tag;
    directional libraries do not need one (alnbase's `directional.toml` takes the strand
    from the mate and the alignment's orientation).
- **Against bsbolt 1.6.1** (2026-12-08; the same chr21 simulations, 20,000 pairs, hich 0.2.0.dev1,
  CG and CH calls, scored by `tests/check.py`). minibwa ran inside hich. bsbolt (defaults; co-assay
  `-M -S -P -L 5,5`) was given to hich as BAM input.
  - bsbolt sets read 2's `0x10` flag to read 1's strand, so each pair looks same-strand. hich then
    restores read 2 as the wrong sequence, and the conversion check rejects it. Read 2's flag was
    flipped (and fixmate rerun) to make the BAM usable at all.
  - Methylation: 94.93% of truth calls correct against 92.60%; wrong 13 against 28.
  - Co-assay: calls 92.71% against 90.82%, wrong 14 against 10. Contacts in the .mcool: 11,695
    against 5,819 (not investigated; likely bsbolt has no `-5`, so the primary piece is often the 3' one and the pair's
    MAPQ falls below the filter).
  - Speed: see the table below.
- **Against bwa-mem3 0.18.0** (2026-12-08; Fulcrum Genomics' bwa-mem2 fork with `--meth` and
  `--meth=taps`; the same harness, plus two TAPS simulations made the same way; bwa-mem3 BAMs
  given to hich, which reads them without changes). Calls correct (% of truth) / wrong,
  minibwa against bwa-mem3:
  - bisulfite methylation (`--meth -5`): 94.93% / 13 against 94.94% / 20;
  - bisulfite co-assay (`--meth --hic`): 92.71% / 14 against 91.68% / 11; contacts in the
    .mcool 11,695 against 11,670; wrong contacts at MAPQ >= 30 436 against 291;
  - TAPS methylation (minibwa without `--meth`, as hich runs it; bwa-mem3 `--meth=taps -5`):
    94.54% / 3 against 94.87% / 8;
  - TAPS co-assay (`--meth=taps --hic`): 91.81% / 16 against 91.49% / 7; contacts 11,321
    against 11,584; wrong contacts 436 against 291.
- **Speed** (2026-12-08; 200k read pairs, 8 threads on 8 cores, best of 3, aligner only, SAM to
  `/dev/null`; the machine was shared, so +-10-20%). Wall s / CPU s / peak MB:

  | | minibwa | bwa-mem3 | bsbolt | bwameth |
  |---|---|---|---|---|
  | bisulfite methylation | 2.8 / 13 / 440 | 3.7 / 24 / 876 | 18.5 / 102 / 616 | 21.1 / 110 / 721 |
  | bisulfite co-assay | 6.3 / 41 / 516 | 4.0 / 25 / 938 | 23.9 / 129 / 738 | 24.9 / 136 / 854 |
  | TAPS methylation | 5.0 / 31 / 483 | 3.7 / 23 / 904 | | |
  | TAPS co-assay | 6.9 / 46 / 536 | 3.8 / 24 / 942 | | |

  bsbolt and bwameth were timed in an earlier round of the same benchmark; bsbolt wrote its
  own BAM. bwameth 0.2.10 reads an option starting with a digit (`-5M`) as a FASTQ path;
  `-M5` works.
- **Index size** on the 41.7 Mb reference: bwa-mem3 `index --meth` 418 MB (6.5 bytes per base
  for the converted index, which methylation alignment loads, plus 3.3 for the plain one);
  minibwa's `.meth.mbw` 167 MB (4 bytes per base). Scaled to hg38 that is roughly 20 GB
  against 12.5 GB for a methylation index (not measured on hg38).

minibwa supports directional bisulfite libraries only, as bwameth does.

## Decision

- **minibwa is hich's only aligner.** bwa, bwa-mem2 and bwameth are no longer run. The
  `aligner` setting is removed, and `reference_aligner_index` becomes
  `reference_minibwa_index`.
- **One alignment command for every modality**, `minibwa map -t T -R <rg>` with:

  | Chemistry | Assay | Options |
  |---|---|---|
  | none | Hi-C | `--hic -s 20 -m 20` (single-end: `--hic`) |
  | `CtoT` | methylation | `--meth -5` |
  | `CtoT` | Hi-C + methylation | `--meth --hic -s 20 -m 20` (single-end: `--meth --hic`) |
  | `mCtoT` | methylation | `-5` |
  | `mCtoT` | Hi-C + methylation | `--hic -s 20 -m 20` (single-end: `--hic`) |

  - `-s 20 -m 20` with paired-end Hi-C: align 5' pieces of 20-30 bp before a junction
    (the role `-T 20` had for bwa). The contact filter on short pieces removes the ones
    placed with an unwarranted MAPQ.
  - Single-end Hi-C keeps minibwa's defaults (`--hic` alone). Its contacts come from every
    consecutive pair of pieces, each judged by the read's primary MAPQ, so a spurious short
    piece gives two contacts that neither MAPQ filter can see. In the test data minibwa
    placed a 22 bp piece, overlapping its neighbour, at its own MAPQ 4, inside a read
    whose primary had MAPQ 60. A dropped short piece only loses one junction.
  - The read declared `CT` goes first, as before: minibwa converts read 1 C->T and read 2
    G->A. Single-end `GA` reads are reverse-complemented first (methylation-only runs).
  - Interleaved FASTQ needs no option: minibwa detects interleaved pairs.
- **One index:** `minibwa index` writes `<prefix>.l2b` (the 2-bit genome) and
  `<prefix>.mbw` (its FM-index); `--meth` adds `<prefix>.meth.mbw`. A CtoT run needs
  `.l2b` and `.meth.mbw`; any other run `.l2b` and `.mbw`. hich builds it with libsais
  when the task's memory holds about 20 bytes per base (40 with `--meth`), else with the
  low-memory algorithm (`-l`): 46 min and 8.4 GB for hg38 without `--meth`.
- **Methylation strands come from `directional.toml`** for `CtoT` as well as `mCtoT`.
  `bwameth.toml` is no longer used.
- **minibwa's output is not collated** (amended 2026-11-17, after the comparison rerun).
  minibwa writes every record of a read pair together, in input order; `samtools collate`
  read all of it before writing anything, so `hich edit`, overlap and fixmate waited for
  alignment to end. `hich edit` checks the grouping instead (the last 100,000 finished read
  names; about 9% of its time). Pre-aligned BAM/CRAM input is still collated.
- `alnbase overlap --split-secondary` stays: pre-aligned input made with bwa `-M` still
  labels split pieces secondary.

## Consequences

- One aligner to install, configure and document. The environment needs minibwa >= 0.7
  and the fixes after it; since 2026-12-07 it is installed as `bskubi::minibwa=0.7=*r429*`
  ([0008](0008-installation.md)).
- Memory per alignment task: the index (about 7 GB for hg38, 13.3 GB with `--meth`), about
  1.8 GB of minibwa's read batches, and samtools sort, which takes what the task's memory
  leaves (256 MB to 2 GB per thread).
- A methylation index takes about twice the disk and memory of a Hi-C one.
- Non-directional bisulfite libraries remain unsupported.
- Split pieces in hich's own alignments are supplementary (`0x800`), as the SAM
  specification has them. Everything downstream already handled both labels.
- Superseded parts of [0001](0001-alignment-and-bam-prep.md): the alignment table, the
  bwameth facts and options, and bwa `-M` as the source of secondary split pieces.
- Changes: `modules/local/prep_file`, `modules/local/reference` (`MINIBWA_INDEX` replaces
  `ALIGNER_INDEX` and `BWAMETH_INDEX`), `main.nf`, `workflows/inputs.nf`,
  `nextflow.config`, the test harness and datasets, `architecture.md`, `config.md`,
  `development.md`, `features.md`, examples.

## To verify

- Peak memory of `minibwa index --meth` on hg38, with and without `-l`.
- minibwa's speed against bwa-mem2 on a full-size library on a cluster node.
- Whether `--mmap` lets concurrent alignment tasks on one node share the index's pages,
  and what it costs in speed.
- The short-piece filter defaults on observed spans and real data.
