#!/usr/bin/env python3
"""Generate the architecture figures as standalone SVG files.

Each figure is its own file, so the same file goes into the paper and is
embedded in docs/architecture.md. Run from anywhere:

    python docs/figures/make_figures.py          # SVG only
    python docs/figures/make_figures.py --pdf    # also PDF, via Inkscape

Figures are sized for a 183 mm double-column width. Text stays as real text in
Arial/Helvetica, so labels can be edited in Illustrator or Inkscape, and every
colour is fixed (no CSS, no dark-mode switching) so print and screen match.
"""

import math
import shutil
import subprocess
import sys
import textwrap
from pathlib import Path
from xml.sax.saxutils import escape

OUT = Path(__file__).resolve().parent
W = 720                      # viewBox width in user units
MM_PER_UNIT = 183 / W        # double-column width in the paper
FONT = "Arial, Helvetica, 'Liberation Sans', sans-serif"
MONO = "'Courier New', Courier, 'Liberation Mono', monospace"

INK = "#1A1A1A"
MUTED = "#555555"
FAINT = "#8A8A8A"

# Okabe-Ito hues (colour-blind safe). Fills are light tints of the stroke hue.
ROLE = {
    "input":  ("#FFFFFF", "#4D4D4D"),
    "shared": ("#EFEFEF", "#4D4D4D"),
    "hic":    ("#DEEBF7", "#0072B2"),
    "met":    ("#FCE6D8", "#C0510A"),
    "store":  ("#FFF3D1", "#9C6B00"),
    "qc":     ("#DDF2EA", "#00785A"),
    "bad":    ("#F8E1EE", "#A8447A"),
}
BARCODE_HUES = ["#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7"]


def esc(s):
    return escape(str(s), {'"': "&quot;"})


def text_width(s, size, kind="n"):
    """Rough rendered width, used only to warn about labels that overflow."""
    per_char = {"m": 0.6, "b": 0.58}.get(kind, 0.53)
    return len(s) * size * per_char


class Fig:
    def __init__(self, name, height, width=W):
        self.name, self.w, self.h = name, width, height
        self.body = []
        self.markers = {}

    # -- primitives ---------------------------------------------------------

    def add(self, s):
        self.body.append(s)

    def text(self, x, y, s, size=11, anchor="start", kind="n", fill=None):
        family = MONO if kind == "m" else FONT
        weight = "bold" if kind in ("b", "mb") else "normal"
        style = "italic" if kind == "i" else "normal"
        if kind == "mb":
            family = MONO
        fill = fill or (MUTED if kind in ("n", "i") else INK)
        self.add(
            f'<text x="{x:g}" y="{y:g}" font-family="{family}" font-size="{size:g}" '
            f'font-weight="{weight}" font-style="{style}" text-anchor="{anchor}" '
            f'fill="{fill}">{esc(s)}</text>'
        )

    def rect(self, x, y, w, h, fill, stroke, rx=5, sw=1.2, dash=None):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        self.add(
            f'<rect x="{x:g}" y="{y:g}" width="{w:g}" height="{h:g}" rx="{rx:g}" '
            f'fill="{fill}" stroke="{stroke}" stroke-width="{sw:g}"{d}/>'
        )

    def line(self, pts, color=MUTED, sw=1.2, dash=None, head=False):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        m = f' marker-end="url(#{self._marker(color)})"' if head else ""
        p = " ".join(f"{x:g},{y:g}" for x, y in pts)
        self.add(
            f'<polyline points="{p}" fill="none" stroke="{color}" stroke-width="{sw:g}" '
            f'stroke-linejoin="round"{d}{m}/>'
        )

    def arrow(self, pts, color=MUTED, sw=1.2, dash=None):
        self.line(pts, color, sw, dash, head=True)

    def circle(self, cx, cy, r, fill, stroke="#333333", sw=0.6):
        self.add(
            f'<circle cx="{cx:g}" cy="{cy:g}" r="{r:g}" fill="{fill}" '
            f'stroke="{stroke}" stroke-width="{sw:g}"/>'
        )

    def path(self, d, fill="none", stroke=INK, sw=1.2, dash=None):
        ds = f' stroke-dasharray="{dash}"' if dash else ""
        self.add(f'<path d="{d}" fill="{fill}" stroke="{stroke}" stroke-width="{sw:g}"{ds}/>')

    def _marker(self, color):
        mid = "ah" + color.lstrip("#")
        self.markers[mid] = color
        return mid

    # -- composites ---------------------------------------------------------

    def lines(self, cx, y, h, lines, size=11, anchor="middle", avail=None):
        """Stack lines vertically centred in [y, y+h].

        A line is a string or (string, kind). Kinds: b bold, n muted, t plain
        dark, m mono, i italic. Unmarked lines are bold first, muted after.
        """
        items = []
        for i, ln in enumerate(lines):
            s, kind = ln if isinstance(ln, tuple) else (ln, "b" if i == 0 else "n")
            sz = size if kind == "b" else size - 1.5
            items.append((s, kind, sz))
        total = sum(sz * 1.3 for _, _, sz in items)
        cur = y + (h - total) / 2
        for s, kind, sz in items:
            base = cur + sz * 1.3 / 2 + sz * 0.35
            fill = INK if kind == "t" else None
            self.text(cx, base, s, sz, anchor, "n" if kind == "t" else kind, fill)
            if avail and text_width(s, sz, kind) > avail:
                print(f"  warning [{self.name}]: may overflow {avail:.0f}u: {s!r}")
            cur += sz * 1.3

    def box(self, x, y, w, h, lines, role="shared", size=11, rx=5, dash=None, sw=1.2):
        fill, stroke = ROLE[role]
        self.rect(x, y, w, h, fill, stroke, rx, sw, dash)
        self.lines(x + w / 2, y, h, lines, size, "middle", w - 10)

    def panel(self, x, y, letter, title):
        self.text(x, y, letter, 15, kind="b", fill=INK)
        if title:
            self.text(x + 16, y, title, 11.5, kind="b", fill=INK)

    def para(self, x, y, text, width_chars, size=9.5, kind="n", lh=1.35, anchor="start"):
        """Wrapped paragraph; returns the y just below it."""
        for ln in textwrap.wrap(text, width_chars):
            self.text(x, y, ln, size, anchor, kind)
            y += size * lh
        return y

    # -- output -------------------------------------------------------------

    def svg(self):
        defs = "".join(
            f'<marker id="{mid}" viewBox="0 0 10 10" refX="9" refY="5" '
            f'markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse">'
            f'<path d="M0,0 L10,5 L0,10 z" fill="{c}"/></marker>'
            for mid, c in self.markers.items()
        )
        wmm, hmm = self.w * MM_PER_UNIT, self.h * MM_PER_UNIT
        return (
            '<?xml version="1.0" encoding="UTF-8"?>\n'
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{wmm:.1f}mm" height="{hmm:.1f}mm" '
            f'viewBox="0 0 {self.w} {self.h}">\n'
            f"<defs>{defs}</defs>\n"
            f'<rect x="0" y="0" width="{self.w}" height="{self.h}" fill="#FFFFFF"/>\n'
            + "\n".join(self.body)
            + "\n</svg>\n"
        )

    def save(self):
        path = OUT / f"{self.name}.svg"
        path.write_text(self.svg())
        return path


# ---------------------------------------------------------------------------
# Figure 1: pipeline overview
# ---------------------------------------------------------------------------

def fig_overview():
    f = Fig("fig1_overview", 940)
    X0, X1, CX = 110, 710, 410

    def stage(y, h, label):
        f.text(100, y + h / 2 + 3.5, label, 10, "end", "b", fill=MUTED)

    # Inputs and alignment
    stage(10, 36, "Inputs")
    f.box(110, 10, 180, 36, ["Run 1", "FASTQ (R1, R2)"], "input")
    f.box(320, 10, 180, 36, ["Run 2", "FASTQ (R1, R2)"], "input")
    f.box(530, 10, 180, 36, ["Run 3", "BAM / CRAM, already aligned"], "input")

    stage(76, 40, "Align")
    for x in (110, 320):
        f.box(x, 76, 180, 40, ["bwa-mem2 mem -SP5M", "bwameth for methylation"], "shared")
        f.arrow([(x + 90, 46), (x + 90, 76)])
    f.arrow([(620, 46), (620, 146)])
    f.text(628, 100, "no alignment", 9, kind="i")

    # Merge
    stage(146, 36, "Merge")
    f.box(X0, 146, 600, 36,
          ["Merge a group's sequencing runs  ·  samtools cat",
           "one pipeline run per condition; a group may span several runs"], "shared")
    f.arrow([(200, 116), (200, 146)])
    f.arrow([(410, 116), (410, 146)])

    # Barcode key
    stage(212, 48, "Barcode")
    f.box(X0, 212, 600, 48,
          ["Barcode key (declarative)  →  barcode tag on every record",
           "from read tags, the read name, or a sample-sheet column; no key = the group name (bulk)",
           "single-cell: split into N BAM shards by crc32(barcode) mod N"], "shared")
    f.arrow([(CX, 182), (CX, 212)])

    # Shared duplicate marking
    stage(290, 88, "Dedup")
    f.rect(X0, 290, 600, 88, "#FAFAFA", "#4D4D4D", 6, 1.2, "4 3")
    f.text(X0 + 10, 306, "Shared duplicate marking", 11, kind="b", fill=INK)
    f.text(X0 + 160, 306, "one duplicate call, used by both the Hi-C and the methylation branch",
           9.5, kind="n")
    steps = [
        ["samtools fixmate", "-m: mate score, MC"],
        ["samtools sort", "by coordinate"],
        ["samtools markdup", "--barcode-tag"],
        ["samtools collate", "regroup by read name"],
    ]
    for i, s in enumerate(steps):
        x = 122 + i * 150
        f.box(x, 320, 132, 44, s, "shared")
        if i:
            f.arrow([(x - 18, 342), (x, 342)])
    f.arrow([(CX, 260), (CX, 290)])

    # Post-markdup pass
    stage(408, 40, "Shard")
    f.box(X0, 408, 600, 40,
          ["Post-markdup pass (pysam)",
           "copy flag 0x400 into the ZD tag  ·  bulk: split into N BAM shards by crc32(qname) mod N"],
          "shared")
    f.arrow([(CX, 378), (CX, 408)])

    # Branch
    HX, MX, BW = 110, 425, 285
    hc, mc = HX + BW / 2, MX + BW / 2
    f.line([(CX, 448), (CX, 460)])
    f.arrow([(CX, 460), (hc, 460), (hc, 490)])
    f.arrow([(CX, 460), (mc, 460), (mc, 490)])
    f.text(HX, 480, "Hi-C contacts", 12, kind="b", fill=ROLE["hic"][1])
    f.text(X1, 480, "DNA methylation", 12, "end", "b", fill=ROLE["met"][1])
    f.text(CX, 479, "co-assay: both branches read the same shard", 9, "middle", "i")

    # Hi-C branch
    f.box(HX, 490, BW, 44, ["pairtools parse2", "--flip  ·  --add-columns mapq,ZD"], "hic")
    f.box(HX, 554, BW, 44, ["hich pairs to-parquet", "pairtools output → parquet, flags kept"], "hic")
    f.box(HX, 690, BW, 50, ["Pairs parquet",
                            "one file per BAM shard  ·  manifest",
                            "duplicates and failing pairs kept, flagged"], "store")
    f.box(HX, 770, BW, 44, ["hich pairs matrix", "pixels per shard, then summed across shards"], "hic")
    outs = [(".cool", "cooler"), (".mcool", "zoomify"), (".scool", "cooler"), (".hic", "hictk")]
    ow = (BW - 3 * 8) / 4
    for i, (a, b) in enumerate(outs):
        f.box(HX + i * (ow + 8), 834, ow, 40, [a, b], "hic", size=10.5)
    f.arrow([(hc, 534), (hc, 554)])
    f.arrow([(hc, 598), (hc, 690)])
    f.text(hc + 8, 640, "shard files, then the manifest", 9, kind="i")
    f.text(hc + 8, 652, "(written last)", 9, kind="i")
    f.arrow([(hc, 740), (hc, 770)])
    f.arrow([(hc, 814), (hc, 834)])

    # Methylation branch
    f.box(MX, 490, BW, 44, ["alnbase overlap", "keep one copy of the mate overlap"], "met")
    f.box(MX, 554, BW, 44, ["samtools view",
                            "drop unmapped, secondary, QC-fail, dup, MAPQ"], "met")
    f.box(MX, 618, BW, 44, ["alnbase query --parquet", "calls against the .aref reference"], "met")
    f.box(MX, 690, BW, 50, ["Hits parquet",
                            "one file set per BAM shard  ·  manifest",
                            "one row per call, 0-based"], "store")
    f.box(MX, 770, BW, 44, ["alnbase-agg", "recipe: contexts, tiered read filters"], "met")
    mw = (BW - 8) / 2
    f.box(MX, 834, mw, 40, ["Amethyst H5", "per barcode"], "met", size=10.5)
    f.box(MX + mw + 8, 834, mw, 40, ["cellInfo", "per-barcode summary"], "met", size=10.5)
    for a, b in ((534, 554), (598, 618), (662, 690), (740, 770), (814, 834)):
        f.arrow([(mc, a), (mc, b)])

    # Which stages run once per shard and which combine shards
    for y0, y1, label in ((490, 740, "Per shard"), (770, 874, "Combine")):
        f.line([(104, y0), (104, y1)], FAINT, 1.2)
        stage(y0, y1 - y0, label)
    f.text(100, 628, "× N, in parallel", 8.5, "end", "i")

    # QC
    qc = ROLE["qc"][1]
    f.arrow([(HX + BW, 715), (404, 715), (404, 884)], qc, dash="4 3")
    f.arrow([(MX, 715), (416, 715), (416, 884)], qc, dash="4 3")
    f.box(X0, 884, 600, 48,
          ["QC  ·  counts per shard, summed across shards; ratios computed last",
           "reads the pairs and hits parquet, plus markdup and overlap statistics",
           ("barcodes · funnel · contact_distance · mbias · chrom_counts · fragment_length  (.tsv)", "t")],
          "qc")
    return f


# ---------------------------------------------------------------------------
# Figure 2: inputs and the barcode key
# ---------------------------------------------------------------------------

def fig_inputs():
    f = Fig("fig2_barcode_key", 430)

    f.panel(12, 22, "a", "Sample sheet: one row per input file, merged by group")
    cols = [("group", 70), ("input", 250)]
    x0, y0, rh = 20, 38, 22
    rows = [("E14", "run1_R1.fq.gz  run1_R2.fq.gz"),
            ("E14", "run2_R1.fq.gz  run2_R2.fq.gz"),
            ("E14", "run3.cram")]
    tw = sum(c[1] for c in cols)
    f.rect(x0, y0, tw, rh * 4, "#FFFFFF", "#4D4D4D", 3)
    f.rect(x0, y0, tw, rh, "#EFEFEF", "#4D4D4D", 3)
    cx = x0
    for name, w in cols:
        f.text(cx + 8, y0 + 15, name, 10, kind="b", fill=INK)
        cx += w
    f.line([(x0 + cols[0][1], y0), (x0 + cols[0][1], y0 + rh * 4)], "#4D4D4D", 0.8)
    for i, (g, inp) in enumerate(rows):
        yy = y0 + rh * (i + 1)
        f.line([(x0, yy), (x0 + tw, yy)], "#BBBBBB", 0.6)
        f.text(x0 + 8, yy + 15, g, 10, kind="m", fill=INK)
        f.text(x0 + cols[0][1] + 8, yy + 15, inp, 10, kind="m", fill=INK)
    f.arrow([(x0 + tw + 8, y0 + rh * 2), (420, y0 + rh * 2)])
    f.box(420, y0 + rh * 2 - 26, 280, 52,
          ["One stream per group (E14)",
           "runs aligned separately, then concatenated",
           "one pipeline run = one condition"], "shared")

    f.panel(12, 160, "b", "Barcode key: where each record's barcode comes from")
    cards = [
        ("Read tags", "e.g. sciMETv3",
         ['key = ["tag:ba",', '  "tag:bb", "tag:RG"]'],
         ["ba:Z:GGAATTCCAA", "bb:Z:GCTTGTCA", "RG:Z:Z0071"],
         "GGAATTCCAA_GCTTGTCA_Z0071"),
        ("Read name", "barcode inside QNAME",
         ['key = ["qname:', '  :([ACGT]+)$"]'],
         ["...:1101:2000:ACGTACGT"],
         "ACGTACGT"),
        ("Sample-sheet column", "one cell per file, e.g. snm3C-seq",
         ['key = ["sheet:cell"]'],
         ["row: cell = P1-1-B11-O13"],
         "P1-1-B11-O13"),
        ("No key", "bulk",
         ["key = []"],
         ["any record in group E14"],
         "E14"),
    ]
    cw, gap, cy, ch = 160, 13.3, 174, 168
    for i, (title, sub, cfg, rec, out) in enumerate(cards):
        x = 20 + i * (cw + gap)
        mid = x + cw / 2
        f.rect(x, cy, cw, ch, "#FFFFFF", "#4D4D4D", 6)
        f.text(mid, cy + 18, title, 11, "middle", "b", fill=INK)
        f.text(mid, cy + 31, sub, 9, "middle", "i")
        f.rect(x + 8, cy + 38, cw - 16, 12 * len(cfg) + 8, "#F4F4F4", "#CCCCCC", 3, 0.6)
        for j, ln in enumerate(cfg):
            f.text(x + 13, cy + 51 + 12 * j, ln, 9, kind="m", fill=INK)
        ry = cy + 72 + 12 * (len(cfg) - 1)
        for j, ln in enumerate(rec):
            f.text(mid, ry + 11 * j, ln, 8.5, "middle", "m", fill=MUTED)
        f.arrow([(mid, cy + 120), (mid, cy + 136)])
        f.box(x + 8, cy + 138, cw - 16, 22, [(out, "mb")], "shared", size=9.5, rx=3)
        f.arrow([(mid, cy + ch), (mid, 372)])
    f.text(700, 160, "key syntax is illustrative", 8.5, "end", "i")

    f.box(20, 372, 680, 48,
          ["Barcode tag on every record",
           "→ samtools markdup --barcode-tag (duplicates are called within a barcode)",
           "→ single-cell: split into N BAM shards by crc32(barcode) mod N; bulk has one barcode"],
          "shared")
    return f


# ---------------------------------------------------------------------------
# Figure 3: where the stream is split, and why that is exact
# ---------------------------------------------------------------------------

def dots(f, x, y, colors, cols, r=4.5, pitch=13, hollow=()):
    for i, c in enumerate(colors):
        cx = x + (i % cols) * pitch
        cy = y + (i // cols) * pitch
        if i in hollow:
            f.circle(cx, cy, r, "#FFFFFF", c, 1.4)
        else:
            f.circle(cx, cy, r, c)


def fig_parallel():
    f = Fig("fig3_parallelism", 625)
    H = BARCODE_HUES

    # a: single-cell
    f.panel(12, 22, "a", "Single-cell: split by barcode before markdup")
    mixed = [H[i % 6] for i in (0, 3, 1, 4, 2, 5, 3, 0, 5, 1, 4, 2, 1, 5, 0, 2, 4, 3)]
    f.rect(20, 62, 104, 72, "#FFFFFF", "#4D4D4D", 5)
    dots(f, 34, 76, mixed, 6, pitch=15)
    f.text(72, 150, "merged group", 9, "middle", "i")
    f.arrow([(124, 98), (150, 98)])
    f.box(150, 76, 130, 44, ["tag + split", ("crc32(barcode) mod N", "m")], "shared")
    lanes = [(40, [H[0], H[3]], "0"), (90, [H[1], H[4]], "1"),
             (160, [H[2], H[5]], "N−1")]
    for ly, cs, name in lanes:
        f.arrow([(280, 98), (300, 98), (300, ly + 17), (318, ly + 17)])
        f.rect(318, ly, 78, 34, "#FFFFFF", "#4D4D4D", 5)
        dots(f, 330, ly + 11, [cs[0], cs[1], cs[0], cs[1], cs[0]], 5, r=4, pitch=13)
        f.text(357, ly - 3, f"shard {name}", 8.5, "middle", "i")
        f.arrow([(396, ly + 17), (414, ly + 17)])
        f.box(414, ly, 110, 34, ["samtools markdup", "per barcode"], "shared", size=10)
        f.arrow([(524, ly + 17), (542, ly + 17)])
        f.box(542, ly, 160, 34, ["parse  ·  overlap  ·  query", f"→ pairs_{name}, hits_{name}"], "shared", size=10)
    f.text(357, 143, "⋮", 12, "middle", "b", fill=MUTED)
    f.para(20, 214, "Every barcode lands in exactly one shard, so duplicate marking, which "
           "only compares reads within a barcode, is exact inside a shard, and so is every "
           "step after it. Shard k of the BAM becomes shard k of both the pairs and the hits "
           "store.", 120, 9.5)

    # b: bulk
    y = 256
    f.panel(12, y + 2, "b", "Bulk: one markdup stream, then split by read name")
    grey = ["#8C8C8C"] * 18
    f.rect(20, y + 30, 104, 72, "#FFFFFF", "#4D4D4D", 5)
    dots(f, 34, y + 44, grey, 6, pitch=15)
    f.text(72, y + 118, "merged group", 9, "middle", "i")
    f.arrow([(124, y + 66), (150, y + 66)])
    f.box(150, y + 44, 110, 44, ["samtools markdup", "one stream"], "shared", size=10.5)
    f.arrow([(260, y + 66), (282, y + 66)])
    f.rect(282, y + 30, 104, 72, "#FFFFFF", "#4D4D4D", 5)
    dots(f, 296, y + 44, grey, 6, pitch=15, hollow=(4, 9, 13))
    f.text(334, y + 118, "duplicates flagged, not removed", 9, "middle", "i")
    f.arrow([(386, y + 66), (406, y + 66)])
    f.box(406, y + 44, 130, 44, ["ZD + split", ("crc32(qname) mod N", "m")], "shared")
    for k, ly in zip(("0", "1", "N−1"), (y + 14, y + 49, y + 84)):
        f.arrow([(536, y + 66), (550, y + 66), (550, ly + 14), (560, ly + 14)])
        f.box(560, ly, 142, 28, ["parse · overlap · query", f"→ pairs_{k}, hits_{k}"],
              "shared", size=9.5)
    f.para(20, y + 142, "Duplicates carry different read names, so the stream can only be "
           "split after markdup has seen all of it. Parsing and calling look at one read "
           "group at a time, so a read-name split after markdup is exact.", 120, 9.5)

    # c: splits that are wrong
    y = 452
    f.panel(12, y, "c", "Two splits that give wrong answers")
    bad = ROLE["bad"][1]

    # c1: read-name split before markdup
    f.text(20, y + 24, "Read-name split before markdup", 10.5, kind="b", fill=INK)
    for k, (lbl, yy) in enumerate((("read A", y + 44), ("read A′ (duplicate of A)", y + 84))):
        f.rect(20, yy, 150, 24, "#FFFFFF", "#4D4D4D", 4)
        f.text(95, yy + 16, lbl, 9.5, "middle", "t")
        f.arrow([(170, yy + 12), (220, yy + 12)])
        f.box(220, yy, 80, 24, [f"shard {k}"], "shared", size=10)
    f.text(318, y + 80, "✗", 20, "middle", "b", fill=bad)
    f.para(20, y + 130, "A and A′ land in different shards, so markdup never compares "
           "them and neither is marked.", 58, 9.5)

    # c2: byte-offset split
    x0 = 380
    f.text(x0, y + 24, "Byte-offset split (previous engine)", 10.5, kind="b", fill=INK)
    recs = [("A", "R1"), ("A", "R2"), ("B", "R1"), ("B", "R2"), ("B", "sup"), ("C", "R1"), ("C", "R2")]
    rw = 44
    for i, (g, r) in enumerate(recs):
        x = x0 + i * rw
        role = "bad" if g == "B" else "input"
        f.box(x, y + 50, rw - 3, 30, [(g, "b"), (r, "n")], role, size=10, rx=3)
    cut = x0 + 4 * rw - 1.5
    f.line([(cut, y + 38), (cut, y + 92)], bad, 1.6, "4 2")
    f.text(cut - 6, y + 104, "batch 0", 9, "end", "i")
    f.text(cut + 6, y + 104, "batch 1", 9, "start", "i")
    f.para(x0, y + 130, "Read group B is cut in two and each half is parsed alone. The "
           "engine then dropped the first and last row of every batch.", 58, 9.5)
    return f


# ---------------------------------------------------------------------------
# Figure 4: pairs storage and the matrix builder
# ---------------------------------------------------------------------------

def doc_icon(f, x, y, w, h, role="store"):
    fill, stroke = ROLE[role]
    c = 10
    f.path(f"M{x},{y} H{x + w - c} L{x + w},{y + c} V{y + h} H{x} Z", fill, stroke, 1.2)
    f.path(f"M{x + w - c},{y} V{y + c} H{x + w}", "none", stroke, 1.0)


def fig_storage():
    f = Fig("fig4_pairs_storage", 600)
    H = BARCODE_HUES

    f.panel(12, 22, "a", "One BAM shard becomes one pairs file and one hits file")
    shards = [("0", [0, 3]), ("1", [1, 5]), ("N−1", [2, 4])]
    for k, members in shards:
        yy = 38 + shards.index((k, members)) * 50
        doc_icon(f, 20, yy, 125, 40)
        f.text(28, yy + 16, f"pairs_{k}.parquet", 9, kind="mb", fill=INK)
        f.arrow([(205, yy + 20), (145, yy + 20)], ROLE["hic"][1])
        f.text(175, yy + 15, "pairtools", 8.5, "middle", "i")
        doc_icon(f, 205, yy, 90, 40, "shared")
        f.text(213, yy + 16, f"shard_{k}.bam", 9, kind="mb", fill=INK)
        f.arrow([(295, yy + 20), (355, yy + 20)], ROLE["met"][1])
        f.text(325, yy + 15, "alnbase", 8.5, "middle", "i")
        doc_icon(f, 355, yy, 125, 40)
        f.text(363, yy + 16, f"hits_{k}.parquet", 9, kind="mb", fill=INK)
        for x in (28, 213, 363):
            for j, m in enumerate(members * 2 if x == 213 else members):
                f.circle(x + 5 + j * 13, yy + 29, 4, H[m % 6])
    f.para(20, 196, "Colours are barcodes. A shard holds the same barcodes in all three "
           "files, because the split happens once, on the BAM.", 100, 9)
    doc_icon(f, 498, 38, 204, 140, "shared")
    f.text(508, 55, "shards.manifest.json", 9.5, kind="mb", fill=INK)
    for j, ln in enumerate(["run_id; shard key: barcode or qname",
                            "crc32(key) mod N, and N",
                            "per shard: BAM, pairs, hits files",
                            "assembly, chromsizes, coordinate base",
                            "parse settings, barcode key",
                            "written last: its presence means",
                            "every shard is complete"]):
        f.text(508, 74 + j * 14, ln, 9, kind="n")
    f.line([(480, 58), (498, 58)], FAINT, 1, "3 2")

    f.panel(12, 222, "b", "Pairs schema")
    rows = [
        ("barcode", "string", "cell; group name for bulk"),
        ("readID", "string", "links walk rows, debugging"),
        ("chrom1, pos1", "string, int", "after --flip"),
        ("chrom2, pos2", "string, int", "base recorded in footer"),
        ("strand1, strand2", "+ / −", "orientation = strand1 strand2"),
        ("pair_type", "UU, UR, RU, UN, …", "pairtools classification"),
        ("mapq1, mapq2", "int", "per end"),
        ("dup", "bool", "from ZD, set by samtools markdup"),
    ]
    tx, ty, rh = 20, 236, 22
    widths = (104, 106, 170)
    f.rect(tx, ty, sum(widths), rh * (len(rows) + 1), "#FFFFFF", "#4D4D4D", 3)
    f.rect(tx, ty, sum(widths), rh, ROLE["store"][0], ROLE["store"][1], 3)
    hx = tx
    for name, w in zip(("column", "type", "note"), widths):
        f.text(hx + 6, ty + 15, name, 9.5, kind="b", fill=INK)
        hx += w
    for i, r in enumerate(rows):
        yy = ty + rh * (i + 1)
        f.line([(tx, yy), (tx + sum(widths), yy)], "#CCCCCC", 0.6)
        hx = tx
        for j, (val, w) in enumerate(zip(r, widths)):
            f.text(hx + 6, yy + 15, val, 9 if j else 9.5, kind="m" if j < 2 else "n",
                   fill=INK if j < 2 else None)
            hx += w
    f.para(tx, ty + rh * (len(rows) + 1) + 18,
           "Duplicates and pairs that fail a filter stay as rows. A filter is a query, so "
           "it can change without re-parsing.", 76, 9.5)

    # c: matrix builder
    f.panel(412, 222, "c", "hich pairs matrix: per shard, then combined")
    x = 420
    f.rect(x, 236, 282, 98, "#FFFFFF", ROLE["hic"][1], 5)
    f.text(x + 10, 252, "named filter set", 10.5, kind="b", fill=INK)
    for j, ln in enumerate(["pair_type in (UU, UR, RU)",
                            "not dup",
                            "mapq1, mapq2 ≥ threshold",
                            "cis distance ≥ cutoff[orientation]",
                            "chrom1, chrom2 in chromsizes"]):
        f.text(x + 10, 268 + j * 13, ln, 9, kind="m", fill=INK)
    f.arrow([(561, 334), (561, 352)])
    f.box(x, 352, 282, 40, ["DuckDB, one job per shard, in parallel",
                            ("WHERE filters  GROUP BY barcode, bin1, bin2", "m")], "hic", size=10.5)
    f.arrow([(490, 392), (490, 414)])
    f.arrow([(632, 392), (632, 414)])
    f.box(x, 414, 140, 40, [".cool", "pixels summed over shards"], "hic", size=10.5)
    f.box(x + 142 + 0, 414, 140, 40, [".scool", "a barcode is in one shard"], "hic", size=10.5)
    f.arrow([(490, 454), (490, 476)])
    f.box(x, 476, 140, 40, [".mcool", "cooler zoomify --balance"], "hic", size=10.5)
    f.arrow([(490, 516), (490, 538)])
    f.box(x, 538, 140, 40, [".hic", "hictk convert"], "hic", size=10.5)
    f.para(x + 150, 484, "The filter set's name and definition are written into "
           "each matrix's metadata.", 26, 9)
    f.para(x + 150, 546, "cooler builds .cool and .scool from pixel tables directly.", 26, 9)
    return f


# ---------------------------------------------------------------------------
# Figure 5: filters by stage
# ---------------------------------------------------------------------------

def fig_filters():
    f = Fig("fig5_filters", 470)
    cols = [
        ("Shared", "shared",
         ["Duplicates: samtools markdup, within each barcode",
          "Marked, never removed",
          "The same call is used by Hi-C and by methylation"],
         "flag 0x400 in the BAM; ZD in pairs"),
        ("Hi-C pairs", "hic",
         ["Pair type in UU, UR, RU",
          "Not a duplicate (ZD)",
          "MAPQ of each end",
          "Minimum cis distance, set per orientation",
          "Same restriction fragment (optional; one or more enzymes)",
          "Chromosome list (chromsizes)"],
         "at matrix build, as a query; every pair is kept in storage"),
        ("Methylation", "met",
         ["Mate overlap resolved (alnbase overlap)",
          "Flags, duplicates, MAPQ (samtools view)",
          "Minimum base quality",
          "M-bias trim by read offset",
          "Per-read conversion ladder (CH)",
          "Calls near ligation junctions (optional)"],
         "samtools upstream of alnbase; hit and read filters in the alnbase-agg recipe"),
        ("Barcode", "qc",
         ["Minimum contacts",
          "Minimum fragments",
          "Minimum CG coverage",
          "Not applied to bulk, which has one barcode"],
         "decides which barcodes enter .scool and H5; QC tables list every barcode"),
    ]
    cw, gap, top, bodyh = 165, 10, 12, 290
    for i, (title, role, items, how) in enumerate(cols):
        x = 20 + i * (cw + gap)
        fill, stroke = ROLE[role]
        f.rect(x, top, cw, bodyh, "#FFFFFF", stroke, 6)
        f.rect(x, top, cw, 30, fill, stroke, 6)
        f.text(x + cw / 2, top + 20, title, 12, "middle", "b", fill=INK)
        y = top + 50
        for it in items:
            lines = textwrap.wrap(it, 27)
            f.rect(x + 10, y - 7, 5, 5, stroke, stroke, 0, 0.1)
            for ln in lines:
                f.text(x + 21, y, ln, 9.5, kind="t", fill=INK)
                y += 12.5
            y += 7
        f.line([(x + 10, top + bodyh - 62), (x + cw - 10, top + bodyh - 62)], "#CCCCCC", 0.6)
        f.text(x + 10, top + bodyh - 46, "applied", 8.5, kind="b", fill=MUTED)
        yy = top + bodyh - 32
        for ln in textwrap.wrap(how, 30):
            f.text(x + 10, yy, ln, 9, kind="i")
            yy += 11.5

    # funnel
    y0 = 330
    f.text(20, y0, "funnel.tsv: the count after every step, per barcode (Hi-C example)", 11, kind="b", fill=INK)
    steps = [("read pairs", 1.0), ("mapped", 0.92), ("not duplicate", 0.71),
             ("pair type UU, UR, RU", 0.55), ("MAPQ", 0.49), ("cis distance", 0.43),
             ("chromosomes", 0.42)]
    for i, (name, frac) in enumerate(steps):
        yy = y0 + 12 + i * 17
        f.text(160, yy + 11, name, 9.5, "end", "t")
        f.rect(168, yy, 520 * frac, 13, ROLE["hic"][0], ROLE["hic"][1], 2, 0.8)
    f.text(688, y0 + 12 + 7 * 17 + 4, "schematic, not data", 8.5, "end", "i")
    return f


# ---------------------------------------------------------------------------
# Figure 6: the per-orientation cis distance filter
# ---------------------------------------------------------------------------

ORIENT = [
    ("+−", "inward", "#D55E00", None, "unligated or undigested DNA, dangling ends"),
    ("−+", "outward", "#CC79A7", None, "self-ligated circles"),
    ("++", "tandem", "#0072B2", None, "ligation products only: the reference"),
    ("−−", "tandem", "#0072B2", "5 3", "ligation products only: the reference"),
]


def orient_fracs(x):
    """Schematic fraction of cis pairs in each orientation at log10 distance x."""
    w_in = 1 + 8 / (1 + math.exp((x - 3.0) / 0.13))
    w_out = 1 + 1.4 * math.exp(-(((x - 3.25) / 0.22) ** 2))
    tot = w_in + w_out + 2
    return w_in / tot, w_out / tot, 1 / tot, 1 / tot


def fig_orientation():
    f = Fig("fig6_orientation", 490)

    f.panel(12, 22, "a", "The four orientations of a cis pair (after --flip, pos1 < pos2)")
    for i, (code, name, color, dash, meaning) in enumerate(ORIENT):
        x = 20 + i * 175
        y = 40
        f.rect(x, y, 165, 110, "#FFFFFF", "#BBBBBB", 6, 0.8)
        f.text(x + 12, y + 22, code, 15, kind="mb", fill=color)
        f.text(x + 44, y + 21, name, 10.5, kind="b", fill=INK)
        ly = y + 50
        f.line([(x + 12, ly), (x + 153, ly)], "#9A9A9A", 1)
        for k, s in enumerate(code):
            a, b = (x + 24, x + 64) if k == 0 else (x + 102, x + 142)
            pts = [(a, ly), (b, ly)] if s == "+" else [(b, ly), (a, ly)]
            f.arrow(pts, color, 3)
        f.text(x + 44, ly + 16, "pos1", 8.5, "middle", "i")
        f.text(x + 122, ly + 16, "pos2", 8.5, "middle", "i")
        yy = y + 86
        for ln in textwrap.wrap(meaning, 30):
            f.text(x + 12, yy, ln, 9, kind="t", fill=INK)
            yy += 11.5

    # b: schematic convergence plot
    f.panel(12, 186, "b", "Where the orientations converge sets each cutoff")
    px0, px1, py0, py1 = 70, 440, 206, 440
    xmin, xmax, ymax = 2.0, 6.0, 0.8

    def sx(v):
        return px0 + (v - xmin) / (xmax - xmin) * (px1 - px0)

    def sy(v):
        return py1 - v / ymax * (py1 - py0)

    f.line([(px0, py0), (px0, py1), (px1, py1)], INK, 1)
    for v, lbl in ((2, "100 bp"), (3, "1 kb"), (4, "10 kb"), (5, "100 kb"), (6, "1 Mb")):
        f.line([(sx(v), py1), (sx(v), py1 + 4)], INK, 1)
        f.text(sx(v), py1 + 16, lbl, 9, "middle", "t")
    for v in (0, 0.25, 0.5, 0.75):
        f.line([(px0 - 4, sy(v)), (px0, sy(v))], INK, 1)
        f.text(px0 - 7, sy(v) + 3, f"{v:g}", 9, "end", "t")
    f.text((px0 + px1) / 2, py1 + 32, "cis distance |pos2 − pos1|", 10, "middle", "t")
    f.add(f'<text x="24" y="{(py0 + py1) / 2:g}" font-family="{FONT}" font-size="10" '
          f'fill="{INK}" text-anchor="middle" transform="rotate(-90 24 {(py0 + py1) / 2:g})">'
          f'fraction of cis pairs</text>')
    f.line([(px0, sy(0.25)), (px1, sy(0.25))], FAINT, 0.8, "2 3")
    f.text(px1, sy(0.25) - 5, "0.25: random ligation", 8.5, "end", "i")

    xs = [xmin + i * (xmax - xmin) / 200 for i in range(201)]
    series = list(zip(*[orient_fracs(x) for x in xs]))
    for (code, name, color, dash, _), ys in zip(ORIENT, series):
        pts = [(sx(x), sy(y)) for x, y in zip(xs, ys)]
        f.line(pts, color, 1.8, dash)

    for v, code, color, lbl in ((math.log10(3000), "+−", "#D55E00", "3 kb"),
                                (math.log10(5000), "−+", "#CC79A7", "5 kb")):
        f.line([(sx(v), py0 + 6), (sx(v), py1)], color, 1.2, "5 3")
        left = code == "+−"
        f.text(sx(v) + (-4 if left else 4), py0 + 16, f"{code} cutoff {lbl}", 9,
               "end" if left else "start", "b", fill=color)
    lx, ly = 300, 290
    for i, (code, name, color, dash, _) in enumerate(ORIENT):
        yy = ly + i * 15
        f.line([(lx, yy), (lx + 22, yy)], color, 1.8, dash)
        f.text(lx + 28, yy + 3.5, f"{code} {name}", 9, kind="t", fill=INK)
    f.text(px1, py0 - 4, "schematic, not data", 8.5, "end", "i")

    # c: config
    f.panel(470, 186, "c", "One cutoff per orientation")
    cfg = [
        "# minimum cis distance, bp",
        "[cis_min_distance]",
        '"+-" = 3000   # inward',
        '"-+" = 5000   # outward',
        '"++" = 0',
        '"--" = 0',
        "",
        "# or one value for all four:",
        "# cis_min_distance = 1000",
    ]
    f.rect(478, 204, 224, 14 * len(cfg) + 14, "#F4F4F4", "#CCCCCC", 4, 0.8)
    for j, ln in enumerate(cfg):
        f.text(488, 222 + j * 14, ln, 9, kind="m", fill=MUTED if ln.startswith("#") else INK)
    f.para(478, 368, "Read the cutoffs from contact_distance.tsv, where each orientation "
           "reaches its 0.25 share. The same filter works for restriction and nuclease "
           "digests; only the distances differ.", 42, 9.5)
    f.text(478, 450, "syntax and values are illustrative", 8.5, kind="i")
    return f


# ---------------------------------------------------------------------------
# Figure 7: QC tables
# ---------------------------------------------------------------------------

def fig_qc():
    f = Fig("fig7_qc_tables", 400)
    f.text(20, 24, "Sources", 11, kind="b", fill=INK)
    srcs = [("markdup statistics", "samtools markdup -f", "shared"),
            ("overlap statistics", "alnbase overlap --stats", "met"),
            ("Pairs parquet", "all pairs, flagged", "store"),
            ("Hits parquet", "one row per call", "store")]
    mid = 210
    for i, (a, b, role) in enumerate(srcs):
        y = 40 + i * 64
        f.box(20, y, 134, 44, [a, b], role, size=10.5)
        f.line([(154, y + 22), (166, y + 22), (166, mid)])
    f.arrow([(166, mid), (178, mid)])
    f.box(178, mid - 32, 96, 64, ["DuckDB", "counts per shard,", "then summed"], "qc")
    f.arrow([(274, mid), (296, mid)])
    f.line([(296, 14), (296, 386)], ROLE["qc"][1], 1.4)

    def card(x, y, w, name, grain, keys, vals):
        """A table card sized to its content; returns the y below it."""
        chars = int((w - 16) // 5.4)
        klines = textwrap.wrap(", ".join(keys), chars)
        vlines = textwrap.wrap(", ".join(vals), chars)
        h = 22 + 18 + 12 * (len(klines) + len(vlines)) + 10
        f.rect(x, y, w, h, "#FFFFFF", ROLE["qc"][1], 5)
        f.rect(x, y, w, 22, ROLE["qc"][0], ROLE["qc"][1], 5)
        f.text(x + 8, y + 15, name, 10, kind="mb", fill=INK)
        f.text(x + 8, y + 35, grain, 8.5, kind="i")
        yy = y + 49
        for ln in klines:
            f.text(x + 8, yy, ln, 9, kind="mb", fill=INK)
            yy += 12
        for ln in vlines:
            f.text(x + 8, yy, ln, 9, kind="m", fill=MUTED)
            yy += 12
        return y + h + 10

    cw, x1, x2 = 196, 306, 512
    y = card(x1, 14, cw, "barcodes.tsv", "one row per barcode",
             ["group", "barcode"],
             ["read_pairs", "duplicates", "est_library_size", "valid_pairs", "cis", "trans",
              "cis_1kb", "cis_10kb", "cis_20kb", "chrM_frac", "CG_calls", "CG_level",
              "CH_calls", "CH_level", "CG_sites", "conv_failed", "overlap_frac", "frag_ct"])
    y = card(x1, y, cw, "chrom_counts.tsv", "long: one row per barcode and chromosome",
             ["group", "barcode", "chrom"], ["contacts", "CG_calls"])
    card(x1, y, cw, "fragment_length.tsv", "per group; from the overlap XL tag",
         ["group", "length"], ["n"])
    y = card(x2, 14, cw, "funnel.tsv", "long: one row per filter step",
             ["group", "barcode", "step"], ["unit", "n (rows in step order)"])
    y = card(x2, y, cw, "contact_distance.tsv", "long: P(s) and orientation",
             ["group", "barcode", "orientation", "log2_dist_bin"], ["n"])
    y = card(x2, y, cw, "mbias.tsv", "per group",
             ["group", "read", "offset_5p", "context"], ["m", "u"])
    y = f.para(x2, y + 8, "Bulk: barcode = the group name, so every table keeps the same "
               "schema with one barcode.", 38, 9.5)
    y = f.para(x2, y + 6, "Anything else is a SQL query over the documented pairs and hits "
               "parquet schemas.", 38, 9.5)
    f.text(x2, y + 8, "column names are proposals", 8.5, kind="i")
    return f


FIGURES = [fig_overview, fig_inputs, fig_parallel, fig_storage, fig_filters,
           fig_orientation, fig_qc]


def main():
    want_pdf = "--pdf" in sys.argv
    inkscape = shutil.which("inkscape")
    for make in FIGURES:
        path = make().save()
        print(path.relative_to(OUT.parent.parent))
        if want_pdf:
            if not inkscape:
                sys.exit("--pdf needs inkscape on PATH")
            subprocess.run([inkscape, str(path), "--export-type=pdf",
                            f"--export-filename={path.with_suffix('.pdf')}"],
                           check=True, capture_output=True)


if __name__ == "__main__":
    main()
