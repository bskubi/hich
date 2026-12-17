# 0009. bwa-mem3 as the default aligner, minibwa as the alternative

Status: Accepted
Date: 2026-12-16

## Context

minibwa was hich's only aligner ([0007](0007-minibwa.md)). bwa-mem3 is Fulcrum Genomics'
derivative of bwa-mem2. It has bisulfite alignment built in (`--meth`, with `index --meth`)
and a Hi-C mode (`--hic`), and the two combine, so it covers every assay hich runs with one
command, as minibwa did.

**Speed** (2026-12-16; `teferi`, 2 × Xeon Gold 6326, 32 cores; 8 million single-end bisulfite
reads of a sciMET library, GRCm38 methylation index, the aligner alone with its output
discarded, `dev/socket_test.sh`). Seconds per alignment:

| Arrangement | minibwa 0.7 r429 | bwa-mem3 0.19.0 | Ratio |
|---|---|---|---|
| 1 alignment × 8 threads | 424.5 | 140.2 | 3.0 |
| 4 alignments × 8 threads at once | 663.4 each | 212.5 each | 3.1 |
| 1 alignment × 32 threads | about 170 | 64.1 | 2.7 |

Four alignments at once slowed each by 1.56 times with minibwa and 1.52 with bwa-mem3.

**Accuracy** was compared once, on 2026-12-08, with bwa-mem3 0.18.0 and chr21 reads from
hich's simulator ([0007](0007-minibwa.md), "Against bwa-mem3 0.18.0"). Correct methylation
calls were within 1.1 percentage points of minibwa's in every arm, and contacts in the
`.mcool` within 2.5%. That run gave bwa-mem3's BAMs to hich as pre-aligned input, with
`--meth=taps` for TAPS, which is not how hich runs it now. Nothing has been compared on real
data.

**The index** (same day, same node): `bwa-mem3 index --meth --meth-only` on GRCm38 took 5
minutes on 32 threads and wrote 19.1 GB. bwa-mem3 estimated 122.1 GiB of memory for the
build. Given a `--max-memory` below its estimate it stops at once: "Bounded-memory SA
construction is not yet implemented."

**hich's test datasets** (2026-12-16, bwa-mem3 0.19.0 inside hich): all 55 pass, against the simulator's contacts and
methylation calls, with the thresholds set for minibwa. 47 run bwa-mem3, 7 run minibwa
and one checks that an unknown `aligner` stops the run.

The user chose on 2026-12-16 to make bwa-mem3 the default and keep minibwa as an alternative.

## Decision

- **bwa-mem3 is the default aligner, and minibwa the alternative.** `aligner: bwa-mem3`
  (the default) or `aligner: minibwa`. Each has its own index setting,
  `reference_bwamem3_index` and `reference_minibwa_index`. hich reads only the one that
  belongs to the run's aligner. Defaults, examples and documentation describe bwa-mem3.
- **minibwa runs as [0007](0007-minibwa.md) decided:** its option table, its index
  (`MINIBWA_INDEX`, with the low-memory build) and its memory requests (12 GB, or 20 GB for
  CtoT). The rest of this decision is about bwa-mem3.
- **One alignment command for every modality**, `bwa-mem3 mem -t T -R <rg>` with:

  | Chemistry | Assay | Options |
  |---|---|---|
  | none | Hi-C | `--hic -T 20` (single-end: `--hic`) |
  | `CtoT` | methylation | `--meth -5` |
  | `CtoT` | Hi-C + methylation | `--meth --hic -T 20` (single-end: `--meth --hic`) |
  | `mCtoT` | methylation | `-5` |
  | `mCtoT` | Hi-C + methylation | `--hic -T 20` (single-end: `--hic`) |

  - `--hic` is `-5SP`: the 5'-most piece primary, no pairing, no mate rescue.
  - `-T 20` with paired-end Hi-C reports 5' pieces of 20-30 bp before a junction, the role
    `-s 20 -m 20` had for minibwa. It is not tuned. Single-end Hi-C keeps the default
    (`-T 30`), for the reason [0007](0007-minibwa.md) gives.
  - `mCtoT` is aligned without `--meth`, as before. bwa-mem3's `--meth=taps` is not used.
  - The read declared `CT` goes first, as before. Single-end `GA` reads are
    reverse-complemented first.
  - Interleaved FASTQ is passed with `-p`. Without it bwa-mem3 aligns the file's reads as
    single-end.
- **bwa-mem3's index:** `bwa-mem3 index` writes `<prefix>.amb`, `.ann`, `.pac` and `.bwt.2bit.64`.
  `--meth` adds `<prefix>.meth.amb`, `.meth.ann`, `.meth.pac` and `.meth.bwt.2bit.64`. A
  CtoT run needs `.amb`, `.ann`, `.pac` and the four `.meth.*` files; any other run the four
  plain files. For a CtoT run hich builds with `--meth --meth-only`, which leaves out the
  plain `.bwt.2bit.64`.
- **The index task asks for the memory the build needs:** 26 bytes per base of the FASTA,
  or 52 with `--meth`, and 8 GB at least. bwa-mem3's own estimates are 24 and 48 (12 bytes
  per base of the text it indexes, which is both strands, and for `--meth` both
  conversions).
- **Split pieces keep bwa-mem3's labels.** Without `--meth` they are supplementary
  (`0x800`). With `--meth` they are secondary (`0x100`) and hard-clipped, with an `SA` tag,
  as bwa's `-M` writes them. `alnbase overlap --split-secondary`, already in the pipe for
  pre-aligned bwa `-M` input, handles them.
- **bwa-mem3's output is not collated.** It writes every record of a read pair together, in
  input order, as minibwa did. `hich edit` and `hich tag` still check the grouping.
- **Methylation strands and calls still come from alnbase** (`directional.toml`). bwa-mem3
  `--meth` writes Bismark's `XR`, `XG` and `XM` tags on each record; hich does not read them.

## Consequences

- With the default aligner, alignment is about three times as fast on the one library measured.
- **Building an index needs a large-memory machine.** About 70 GiB for a human genome and
  140 GiB for its methylation index, by bwa-mem3's formula. minibwa's low-memory build took
  8.4 GB for hg38. A user without such a machine sets `aligner: minibwa`, or gets the index
  from elsewhere and sets `reference_bwamem3_index`.
- A run with the default aligner does not read an index minibwa built. The first such run
  on each genome builds bwa-mem3's. The two indexes have different file names and share a
  reference-cache folder.
- The index is larger: about 3.5 bytes per base on disk, or 7 for the methylation one
  (19.1 GB for GRCm38), against 2.3 and 4.3 in memory for minibwa. `PREP_FILE` asks for
  16 GB, or 32 GB for CtoT (12 and 20 GB with minibwa).
- hich's conda package depends on both: bwa-mem3 0.19 from bioconda, and
  `bskubi::minibwa=0.7=*r429*` (`packaging/conda/minibwa/`).
- Two aligners to test. Seven test datasets run with `aligner: minibwa`, and the others
  with bwa-mem3.
- With bwa-mem3, CtoT runs' `run.bam` labels split pieces secondary. Tools that skip secondary records by
  default leave those bases out when they read it directly.
- Non-directional bisulfite libraries remain unsupported.
- Superseded: [0007](0007-minibwa.md)'s choice of minibwa as the only aligner. Its option table and its index stand for `aligner: minibwa`.
- Changes: `modules/local/prep_file`, `modules/local/reference` (`BWAMEM3_INDEX` beside
  `MINIBWA_INDEX`), `workflows/reference.nf`, `main.nf`, `nextflow.config`,
  `lib/NodeCheck.groovy`, `nextflow_schema.json`, the test harness and datasets, the conda
  recipe, `architecture.md`, `config.md`, `resources.md`, `development.md`, examples.

## To verify

- Accuracy against minibwa on real data: mapping rate, MAPQ, contacts and methylation calls.
- The short-piece contact filter (`contacts_short_piece_length`,
  `contacts_short_piece_min_mapq`, 50 / 60). Its defaults were set on minibwa's wrong
  placements, and `-T 20` is untuned.
- Memory of `PREP_FILE` and of the index build on a human genome. Both requests are
  estimates from a mouse index.
- `--meth=taps` against plain alignment for `mCtoT`.
- Whether hich's single-threaded steps after the aligner now set the pace of `PREP_FILE`.
