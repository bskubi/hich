"""Simulate reads for one hich test dataset, and write the answers hich should give.

    python tests/sim/simulate.py reference OUT_DIR
    python tests/sim/simulate.py reads REFERENCE_FASTA OUT_DIR --endedness paired --chemistry CtoT ...

Everything is built from molecules, so the truth is known by construction. A molecule is an
ordered list of fragments; each fragment is a stretch of one strand of the reference (or, for
an unmapped fragment, of random sequence). The molecule's top strand is the concatenation of
its fragments, each in its own orientation. Paired-end read 1 reads the top strand from its
start, read 2 the reverse complement of its end; a single-end read reads the whole molecule.

Conversion is applied to the top strand: under CtoT an unmethylated cytosine reads as T, under
mCtoT a methylated one does. Both mates of a directional library report on the top strand's
cytosines. A PBAT-like library is the same reads with the two files swapped.

With --fill-in ENZYME, Hi-C ligations happen at that enzyme's cut sites after a fill-in: each
fragment ends at a junction with its 5' overhang filled in, so the reference spans of the
fragments of a pair or walk run from a cut to the next cut plus the overhang (shear ends stay
random). The fill-in bases on the top strand are the last `overhang` bases of each fragment
before a junction, in molecule orientation; they read as unmethylated, or as methylated with
--fill-in-methylated (5-methyl-dCTP), whatever the genome holds there.

The truth tables follow hich's conventions (docs/architecture.md):

  truth_contacts.tsv  one row per contact hich should report: paired-end, the 5' ends of the
                      first and last fragments; single-end, each pair of consecutive fragments,
                      the first one's 5' end and the second one's 3' end with its strand
                      flipped. Positions 1-based, sides flipped into the upper triangle, a
                      masked side ('!') first.
  truth_calls.tsv     one row per cytosine a read observes: 0-based reference position, the
                      cytosine's strand, its context, and the call the read shows (methylated or
                      not, by the chemistry's meaning).
  truth_molecules.tsv one row per read name: its molecule, cell, library, kind and duplicate
                      group.
"""

import argparse
import gzip
import random
import re
from pathlib import Path

COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


# ---------------------------------------------------------------------------------- reference

CONTIGS = [("chr1", 500_000), ("chr2", 300_000), ("chr3", 150_000)]
DUPLICATED = ("chr1", 100_000, 102_000, "chr2", 200_000)   # source start, end; copy contig, start
# Recognition site (a regular expression), the cut's offset into it, and the 5' overhang a
# fill-in synthesizes.
ENZYMES = {"DpnII": ("GATC", 0, 4), "HinfI": ("GA.TC", 1, 3)}


def random_sequence(rng, n):
    """Random sequence with CpG depleted to about a quarter of its expected frequency."""
    out = []
    for _ in range(n):
        base = rng.choice("ACGT")
        if base == "G" and out and out[-1] == "C" and rng.random() < 0.75:
            base = rng.choice("ACT")
        out.append(base)
    return "".join(out)


def make_reference(out_dir):
    rng = random.Random(20261020)
    contigs = {name: random_sequence(rng, n) for name, n in CONTIGS}
    src, start, end, dst, at = DUPLICATED
    piece = contigs[src][start:end]
    contigs[dst] = contigs[dst][:at] + piece + contigs[dst][at + len(piece):]
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "ref.fa", "w") as f:
        for name, seq in contigs.items():
            f.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                f.write(seq[i:i + 60] + "\n")


def read_fasta(path):
    contigs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            contigs[name] = []
        else:
            contigs[name].append(line)
    return {k: "".join(v) for k, v in contigs.items()}


# ---------------------------------------------------------------------------------- molecules

class Fragment:
    """A stretch of one strand of a contig (0-based, half-open), or of random sequence."""

    def __init__(self, contig, start, end, strand, seq):
        self.contig, self.start, self.end, self.strand = contig, start, end, strand
        self.top = seq if strand == "+" else revcomp(seq)    # in molecule orientation
        self.multimap = False
        self.filled = 0         # fill-in bases at the fragment's 3' end (molecule orientation)

    def __len__(self):
        return self.end - self.start

    def ref_pos(self, i):
        """Reference position (0-based) of the fragment's i-th base in molecule orientation."""
        return self.start + i if self.strand == "+" else self.end - 1 - i

    def end5(self):
        """The fragment's 5' end in molecule orientation, as a contact side (1-based)."""
        if self.contig is None:
            return ("!", 0, "-")
        return (self.contig, self.start + 1, "+") if self.strand == "+" else (self.contig, self.end, "-")

    def end3_flipped(self):
        """The fragment's 3' end in molecule orientation, strand flipped, as a contact side."""
        if self.contig is None:
            return ("!", 0, "-")
        return (self.contig, self.end, "-") if self.strand == "+" else (self.contig, self.start + 1, "+")


def context(genome, contig, pos, strand):
    """CG, CHG or CHH for the cytosine at pos on strand, from the reference alone."""
    seq = genome[contig]
    if strand == "+":
        nxt = seq[pos + 1] if pos + 1 < len(seq) else "N"
        nxt2 = seq[pos + 2] if pos + 2 < len(seq) else "N"
    else:
        nxt = revcomp(seq[pos - 1]) if pos >= 1 else "N"
        nxt2 = revcomp(seq[pos - 2]) if pos >= 2 else "N"
    return "CG" if nxt == "G" else ("CHG" if nxt2 == "G" else "CHH")


class Simulator:
    def __init__(self, genome, args):
        self.genome, self.args = genome, args
        self.rng = random.Random(args.seed)
        self.contigs = [(c, len(s)) for c, s in genome.items()]
        self.state = {}         # (cell, contig, pos, strand) -> methylated
        if args.fill_in:
            site, offset, self.overhang = ENZYMES[args.fill_in]
            self.cuts = {c: [m.start() + offset for m in re.finditer(f"(?={site})", seq)]
                         for c, seq in genome.items()}

    def methylated(self, cell, contig, pos, strand, ctx):
        key = (cell, contig, pos, strand)
        if key not in self.state:
            rate = self.args.cg_rate if ctx == "CG" else self.args.ch_rate
            self.state[key] = self.rng.random() < rate
        return self.state[key]

    def placeable(self, contig, start, end):
        """Random placement avoids both copies of the duplicated segment (with a margin), so
        only the molecules built to multimap do, and the contig ends."""
        src, d_start, d_end, dst, at = DUPLICATED
        avoid = [(src, d_start - 300, d_end + 300), (dst, at - 300, at + (d_end - d_start) + 300)]
        return (start >= 1_000 and end <= len(self.genome[contig]) - 1_000
                and not any(c == contig and start < e and end > b for c, b, e in avoid))

    def fragment(self, length, contig=None, start=None, strand=None):
        if contig is None:
            while True:
                contig, size = self.rng.choice(self.contigs)
                start = self.rng.randrange(1_000, size - length - 1_000)
                if self.placeable(contig, start, start + length):
                    break
        strand = strand or self.rng.choice("+-")
        return Fragment(contig, start, start + length, strand, self.genome[contig][start:start + length])

    def ligated_fragment(self, length, at_start, at_end):
        """A fragment of a fill-in ligation: a junction at its 5' end (`at_start`) starts it at
        a cut, one at its 3' end (`at_end`) ends it at a cut plus the filled-in overhang, both
        in molecule orientation; a fragment between two junctions is a whole restriction
        fragment. On the minus strand the reference coordinates swap ends."""
        k = self.overhang
        while True:
            contig, _ = self.rng.choice(self.contigs)
            cuts = self.cuts[contig]
            i = self.rng.randrange(len(cuts) - 1)
            strand = self.rng.choice("+-")
            c = cuts[i]
            if at_start and at_end:
                start, end = c, cuts[i + 1] + k
                if not 80 <= end - start <= 600:
                    continue
            elif (at_end and strand == "+") or (at_start and strand == "-"):
                start, end = c + k - length, c + k
            else:
                start, end = c, c + length
            if self.placeable(contig, start, end):
                f = Fragment(contig, start, end, strand, self.genome[contig][start:end])
                f.filled = k if at_end else 0
                return f

    def unmapped_fragment(self, length):
        seq = random_sequence(self.rng, length)
        f = Fragment(None, 0, length, "+", seq)
        return f

    def molecule(self):
        """One molecule: its kind and its fragments."""
        a, rng = self.args, self.rng
        if not a.hic:
            if rng.random() < 0.05:   # exactly one read long: in paired-end, a mate inside the other
                return "linear", [self.fragment(a.read_length)]
            return "linear", [self.fragment(rng.randint(a.read_length, 3 * a.read_length))]
        roll = rng.random()
        if roll < 0.05:      # unligated: one fragment, short enough to fail the distance filter
            return "unligated", [self.fragment(rng.randint(a.read_length, 800))]
        if roll < 0.08:      # self-circle: a fragment's end ligated to its own start, then sheared,
            # so the molecule is the fragment's tail [k1, n) followed by its head [0, k2), k2 < k1.
            # The two reads face outward, k1 - k2 apart.
            n = rng.randint(2 * a.read_length + 200, 900)
            f = self.fragment(n, strand="+")
            k2 = rng.randint(80, n - 280)
            k1 = rng.randint(k2 + 100, n - 80)
            return "self_circle", [self.fragment(n - k1, f.contig, f.start + k1, "+"),
                                   self.fragment(k2, f.contig, f.start, "+")]
        if roll < 0.11:      # one fragment inside the duplicated segment: multimapping
            src, start, end, _, _ = DUPLICATED
            n = rng.randint(a.read_length, 600)
            f = self.fragment(n, src, rng.randrange(start, end - n))
            f.multimap = True
            return "multimap", [f, self.fragment(rng.randint(150, 400))]
        if roll < 0.13:      # one fragment from outside the reference
            return "unmapped", [self.fragment(rng.randint(150, 400)), self.unmapped_fragment(rng.randint(a.read_length, 400))]
        n = rng.choice([3, 3, 4]) if roll < 0.30 else 2
        if a.fill_in:
            frags = [self.ligated_fragment(rng.randint(80, 300), i > 0, i < n - 1) for i in range(n)]
        else:
            frags = [self.fragment(rng.randint(80, 300)) for _ in range(n)]
        return ("walk" if n > 2 else "pair"), frags


# ---------------------------------------------------------------------------------- reads

def convert(sim, cell, frags, failure):
    """The converted top strand, and every cytosine on it as (index, contig, pos, strand,
    context, call, multimap, fragment start, fragment end, filled in). `failure` is a
    conversion failure: nothing converted (CtoT) or everything converted (mCtoT)."""
    chem = sim.args.chemistry
    seq, sites, offset = [], [], 0
    for k, f in enumerate(frags):
        for i, base in enumerate(f.top):
            out = base
            if base == "C" and f.contig is not None:
                pos, strand = f.ref_pos(i), f.strand
                ctx = context(sim.genome, f.contig, pos, strand)
                filled = i >= len(f) - f.filled
                meth = sim.args.fill_in_methylated if filled else sim.methylated(cell, f.contig, pos, strand, ctx)
                if chem == "CtoT":
                    converted = False if failure else not meth
                elif chem == "mCtoT":
                    converted = True if failure else meth
                else:
                    converted = False
                if converted:
                    out = "T"
                # The call the read shows, in the chemistry's meaning.
                call = (not converted) if chem == "CtoT" else converted
                sites.append((offset + i, f.contig, pos, strand, ctx, call, f.multimap, offset, offset + len(f), filled))
            seq.append(out)
        offset += len(f)
    return "".join(seq), sites


def flipped(side1, side2, order):
    """Order two contact sides as hich does: a masked side first, else by contig, then position."""
    def key(side):
        return (side[0] != "!", order.get(side[0], -1), side[1])
    return (side1, side2) if key(side1) <= key(side2) else (side2, side1)


def main_reads(args):
    genome = read_fasta(args.reference)
    order = {c: i for i, c in enumerate(genome)}
    sim = Simulator(genome, args)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    libraries = [f"lib{i + 1}" for i in range(args.libraries)]
    cells = [f"cell{i}" for i in range(args.cells)] if args.cells else ["bulk"]
    # Molecules per cell: the same for all, or one count per cell (--cell-molecules).
    per_cell = [args.molecules] * len(cells)
    if args.cell_molecules:
        per_cell = [int(n) for n in args.cell_molecules.split(",")]
        cells = [f"cell{i}" for i in range(len(per_cell))]
    lanes = {}
    for lib in libraries:
        for lane in range(args.lanes):
            names = [f"{lib}_L{lane + 1}_R1.fastq.gz"]
            if args.endedness == "paired":
                names.append(f"{lib}_L{lane + 1}_R2.fastq.gz")
            lanes[(lib, lane)] = [gzip.open(out / n, "wt", compresslevel=1) for n in names]

    contacts = open(out / "truth_contacts.tsv", "w")
    calls = open(out / "truth_calls.tsv", "w")
    molecules = open(out / "truth_molecules.tsv", "w")
    contacts.write("read\twalk_index\tchrom1\tpos1\tstrand1\tchrom2\tpos2\tstrand2\tpair_type\tjunction_end\n")
    calls.write("read\tmate\tchrom\tpos\tstrand\tcontext\tcall\toverlap\tcontained\tconversion_failure"
                "\tnear_junction\tmultimap\toffset\tpiece\tfill_in\n")
    molecules.write("read\tmolecule\tlibrary\tcell\tkind\tcopies\tlength\tlane\tconversion_failure\n")

    L = args.read_length
    for lib in libraries:
        for cell, n_molecules in zip(cells, per_cell):
            for m in range(n_molecules):
                kind, frags = sim.molecule()
                failure = sim.rng.random() < args.conversion_failure and args.chemistry != "none"
                seq, sites = convert(sim, f"{lib}:{cell}", frags, failure)
                M = len(seq)
                if args.endedness == "paired" and M < L:
                    continue
                junctions = []
                pos = 0
                for f in frags[:-1]:
                    pos += len(f)
                    junctions.append(pos)
                mtype = ["U" if f.contig is not None and not (kind == "multimap" and i == 0) else
                         ("M" if f.contig is not None else "N") for i, f in enumerate(frags)]

                # Contacts, the same for every copy of the molecule.
                if args.endedness == "paired":
                    # Read 1 starts at the molecule's 5' end, read 2 at its 3' end.
                    a, b = frags[0].end5(), frags[-1].end3_flipped()
                    ta, tb = mtype[0], mtype[-1]
                    rows = [(1, a, b, ta, tb, False)]
                elif len(frags) == 1:
                    rows = [(1, frags[0].end5(), ("!", 0, "-"), mtype[0], "N", False)]
                else:
                    rows = [(i + 1, frags[i].end5(), frags[i + 1].end3_flipped(), mtype[i], mtype[i + 1], True)
                            for i in range(len(frags) - 1)]
                if args.endedness == "single" and mtype[0] in "UM":
                    # Single-end: every alignment of a read is judged by the MAPQ of its primary,
                    # the 5'-most piece (bwa-mem3 -5), so the first fragment decides for all.
                    mtype = [mtype[0] if t != "N" else "N" for t in mtype]
                    rows = [(w, a, b, mtype[w - 1], mtype[w] if len(frags) > 1 else tb, j)
                            for w, a, b, ta, tb, j in rows]
                # Masked sides are reported as '!'.
                rows = [(w, a if ta == "U" else ("!", 0, "-"), b if tb == "U" else ("!", 0, "-"), ta, tb, j)
                        for w, a, b, ta, tb, j in rows]

                copies = 1 + (sim.rng.choice([1, 1, 2]) if sim.rng.random() < args.duplicate_rate else 0)
                for copy in range(copies):
                    # Unique across the run: hich groups reads by name.
                    name = f"{cell}:{lib}-{m}:{copy}" if args.cells or args.cell_molecules else f"{lib}-{m}:{copy}"
                    lane = sim.rng.randrange(args.lanes)
                    files = lanes[(lib, lane)]
                    qual = "I" * L
                    if args.endedness == "paired":
                        r1, r2 = seq[:L], revcomp(seq[M - L:])
                        if args.orientation == "pbat":
                            r1, r2 = r2, r1
                        files[0].write(f"@{name}\n{r1}\n+\n{qual}\n")
                        files[1].write(f"@{name}\n{r2}\n+\n{qual}\n")
                    else:
                        read = revcomp(seq) if args.orientation == "pbat" else seq
                        files[0].write(f"@{name}\n{read}\n+\n{'I' * M}\n")
                    barcode = f"{lib}:{cell}" if args.cells or args.cell_molecules else lib
                    molecules.write(f"{name}\t{lib}:{cell}:{m}\t{lib}\t{barcode}\t{kind}\t{copies}\t{M}\t{lane + 1}\t{failure}\n")
                    for w, a, b, ta, tb, j in rows:
                        (s1, s2) = flipped(a, b, order)
                        ptype = ta + tb if (s1, s2) == (a, b) else tb + ta
                        contacts.write(f"{name}\t{w}\t{s1[0]}\t{s1[1]}\t{s1[2]}\t{s2[0]}\t{s2[1]}\t{s2[2]}\t{ptype}\t{j}\n")
                    for idx, contig, p, strand, ctx, call, mm, f0, f1, filled in sites:
                        near = any(abs(idx - j) <= 10 for j in junctions)
                        # `offset`: the call's position in the read, from its 5' end. `piece`:
                        # how many bases of this fragment the read covers.
                        base = f"{name}\t{{mate}}\t{contig}\t{p}\t{strand}\t{ctx}\t{call}"
                        if args.endedness == "paired":
                            in_r1, in_r2 = idx < L, idx >= M - L
                            contained = M <= L
                            if in_r1:
                                piece = min(f1, L) - f0
                                calls.write(base.format(mate=1) + f"\t{in_r2}\tFalse\t{failure}\t{near}\t{mm}\t{idx}\t{piece}\t{filled}\n")
                            if in_r2:
                                piece = f1 - max(f0, M - L)
                                calls.write(base.format(mate=2) + f"\t{in_r1}\t{contained}\t{failure}\t{near}\t{mm}\t{M - 1 - idx}\t{piece}\t{filled}\n")
                        else:
                            calls.write(base.format(mate=1) + f"\tFalse\tFalse\t{failure}\t{near}\t{mm}\t{idx}\t{f1 - f0}\t{filled}\n")
    for files in lanes.values():
        for f in files:
            f.close()
    for f in (contacts, calls, molecules):
        f.close()


def main():
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="command", required=True)
    r = sub.add_parser("reference")
    r.add_argument("out")
    s = sub.add_parser("reads")
    s.add_argument("reference")
    s.add_argument("out")
    s.add_argument("--endedness", choices=["paired", "single"], default="paired")
    s.add_argument("--chemistry", choices=["none", "CtoT", "mCtoT"], default="CtoT")
    s.add_argument("--orientation", choices=["directional", "pbat"], default="directional")
    s.add_argument("--hic", action="store_true", help="chimeric molecules (Hi-C); otherwise linear")
    s.add_argument("--cells", type=int, default=0, help="cells per library; 0 for bulk")
    s.add_argument("--libraries", type=int, default=1)
    s.add_argument("--lanes", type=int, default=1, help="input files per library")
    s.add_argument("--molecules", type=int, default=300, help="per cell, or per library for bulk")
    s.add_argument("--cell-molecules", help="molecules of each cell, comma-separated (e.g. 12000,12000,800); "
                   "sets the number of cells and overrides --cells and --molecules")
    s.add_argument("--read-length", type=int, default=150)
    s.add_argument("--cg-rate", type=float, default=0.8)
    s.add_argument("--ch-rate", type=float, default=0.02)
    s.add_argument("--duplicate-rate", type=float, default=0.1)
    s.add_argument("--conversion-failure", type=float, default=0.02)
    s.add_argument("--seed", type=int, default=1)
    s.add_argument("--fill-in", choices=sorted(ENZYMES), help="Hi-C ligation at this enzyme's cut sites, "
                   "after a fill-in of its 5' overhang (see the module docstring)")
    s.add_argument("--fill-in-methylated", action="store_true", help="fill in with 5-methyl-dCTP")
    args = p.parse_args()
    if args.command == "reference":
        make_reference(args.out)
    else:
        main_reads(args)


if __name__ == "__main__":
    main()
