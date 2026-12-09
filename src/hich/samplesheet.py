"""hich samplesheet: write a sample sheet from folders of FASTQ, BAM and CRAM files.

    hich samplesheet PATHS... --pattern PATTERN [--library TEMPLATE] [-o samples.tsv]
                     [--reference ref.fa] [--skip-unmatched] [--force]

Finds every FASTQ (.fastq, .fq, optionally .gz), BAM and CRAM under the paths given, and
writes one sample-sheet row per input. Which library each file belongs to is yours to say:
hich marks duplicates within a library, so it does not guess. Say it with a pattern in the
syntax of Python's `parse` library (str.format in reverse), matched against each file name:

    --pattern '{library}_S{}_L{lane}_R{read}_001.fastq.gz'

- {library} is the library. Or --library builds it from other fields ('{plate}_{well}'), or
  names one library for every file ('lib1').
- {read} is 1 or 2 (R1 or R2): FASTQ whose other fields all agree are read 1 and read 2 of
  one row. Without it, each FASTQ is single-end, or interleaved if its first two records
  are mates.
- {} matches anything and is not kept. Any other {field} becomes a sheet column, which the
  hook sees in read.row. {lane:d} matches digits only.
- Fields match as little as they can, up to the text that follows them, and the pattern
  must match the whole name. With `/` in it, it matches as many of the path's last parts:
  '{plate}/{well}_R{read}.fq.gz' matches the file name and its folder's name, wherever the
  file is and whichever folder was given. So fields can come from folder names, as in
  'hich samplesheet runs/*/ --pattern '{run}-{}/{name}.fastq.gz' --library '{run}_{name}'.
- Index reads (I1, I2) are skipped. A FASTQ the pattern does not match stops it, unless
  --skip-unmatched.

Without --pattern, --library alone names one library for every file, and FASTQ whose names
differ only in a read token (R1/R2 or 1/2, set off by `_`, `.` or `-`) are paired.

BAM and CRAM must be aligned (hich does not realign them). Their library is taken from the
pattern or --library, or else from the header's read groups when they name one (LB). Their
endedness is shown. With --reference, their contigs are checked against the FASTA's: names,
lengths and checksums (@SQ M5), and CRAMs are decoded with it.

Paths are written relative to the sample sheet when they are under its folder, and absolute
otherwise.
"""

import argparse
import gzip
import hashlib
import os
import re
import string
import sys
from collections import Counter, defaultdict
from pathlib import Path

FASTQ = re.compile(r"\.(fastq|fq)(\.gz)?$", re.IGNORECASE)
ALIGNED = re.compile(r"\.(bam|cram)$", re.IGNORECASE)
READ_TOKEN = re.compile(r"(?<![^._-])R?([12])(?![^._-])", re.IGNORECASE)
INDEX_TOKEN = re.compile(r"(?<![^._-])I[12](?![^._-])", re.IGNORECASE)
COLUMNS = ["library", "fastq1", "fastq2", "interleaved", "bam", "cram"]
RECORDS_INSPECTED = 1000


class SheetError(Exception):
    pass


def add_parser(subparsers):
    p = subparsers.add_parser(
        "samplesheet", help="write a sample sheet from folders of FASTQ, BAM and CRAM files",
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("paths", nargs="+", type=Path, help="files, or folders searched recursively")
    p.add_argument("-o", "--output", type=Path, default=Path("samples.tsv"),
                   help="the sample sheet to write (default: samples.tsv)")
    p.add_argument("--pattern", help="how file names give the library, mates and other columns, "
                                     "in `parse` syntax, e.g. '{library}_S{}_L{lane}_R{read}_001.fastq.gz'")
    p.add_argument("--library", metavar="TEMPLATE",
                   help="the library, from the pattern's fields ('{plate}_{well}'), or one name for every file")
    p.add_argument("--reference", type=Path,
                   help="the run's reference FASTA: check BAM/CRAM contigs, and CRAMs decode, against it")
    p.add_argument("--skip-unmatched", action="store_true",
                   help="leave out FASTQ the pattern does not match, instead of stopping")
    p.add_argument("--force", action="store_true", help="overwrite the output if it exists")
    p.set_defaults(func=run)


def run(args):
    try:
        if args.output.exists() and not args.force:
            raise SheetError(f"{args.output} exists; pass --force to overwrite it")
        rows, notes = sample_sheet(args.paths, args.reference, args.pattern, args.library,
                                   args.skip_unmatched)
        write(rows, args.output)
    except SheetError as e:
        sys.exit(f"hich samplesheet: {e}")
    print(summary(rows, args.output, notes), file=sys.stderr)


# ---- finding files --------------------------------------------------------------------------

def find_files(paths):
    """[(root, path)] for FASTQ and for BAM/CRAM: root is the folder given, or the file's own
    folder for a file given."""
    found = []
    for path in paths:
        if path.is_dir():
            found += [(path, p) for p in sorted(path.rglob("*")) if p.is_file() and not any(
                part.startswith(".") or part == "work" for part in p.relative_to(path).parts)]
        elif path.is_file():
            found.append((path.parent, path))
        else:
            raise SheetError(f"{path} does not exist")
    found = sorted(set(found), key=lambda rp: str(rp[1]))
    fastq = [rp for rp in found if FASTQ.search(rp[1].name)]
    aligned = [rp for rp in found if ALIGNED.search(rp[1].name)]
    if not fastq and not aligned:
        raise SheetError(f"no FASTQ, BAM or CRAM files under {', '.join(map(str, paths))}")
    return fastq, aligned


def stem(path):
    """Extract stem from path

    >>> stem(Path("file_r1.fq.gz"))
    'file_r1'
    """
    return FASTQ.sub("", path.name)


def read_token(path):
    """(name with the read token replaced by {}, read number), or (stem, None) if it has none."""
    s = stem(path)
    matches = list(READ_TOKEN.finditer(s))
    if not matches:
        return s, None
    m = matches[-1]
    return s[:m.start()] + "{}" + s[m.end():], int(m.group(1))


# ---- the pattern ----------------------------------------------------------------------------

class Pattern:
    """A `parse` pattern over file names, or over a path's last parts if it has a `/`."""

    def __init__(self, text):
        import parse
        self.text = text
        try:
            self.compiled = parse.compile(text, case_sensitive=True)
        except (ValueError, KeyError) as e:
            raise SheetError(f"--pattern {text!r} is not a valid pattern: {e}")
        self.fields = list(dict.fromkeys(self.compiled.named_fields))
        self.parts = text.count("/") + 1     # how many of a path's last parts it matches
        clash = [f for f in self.fields if f in COLUMNS[1:]]
        if clash:
            raise SheetError(f"--pattern field {{{clash[0]}}} is a reserved hich column; rename it")

    def match(self, root: Path, path: Path) -> tuple[dict[str, str], tuple[str, ...]] | None:
        """(fields as strings, fixed parts) or None."""
        parts = path.absolute().parts
        if len(parts) < self.parts:
            return None
        target = "/".join(parts[-self.parts:])
        r = self.compiled.parse(target)
        if r is None:
            return None
        return {k: str(v) for k, v in r.named.items()}, tuple(str(v) for v in r.fixed)


def read_number(value, path):
    v = value[1:] if value[:1] in "rR" else value
    if v not in ("1", "2"):
        raise SheetError(f"{{read}} matched {value!r} in {path.name}; it must be 1, 2, R1 or R2")
    return int(v)


def library_template(template, pattern):
    """A function from a file's fields to its library, or None when no library is given."""
    if template is None:
        if pattern is None or "library" not in pattern.fields:
            return None
        return lambda fields: fields["library"]
    names = [f for _, f, _, _ in string.Formatter().parse(template) if f is not None]
    if names and pattern is None:
        raise SheetError(f"--library {template!r} names fields, which come from --pattern; give one")
    missing = [n for n in names if n not in pattern.fields] if names else []
    if missing:
        raise SheetError(f"--library {template!r} names {{{missing[0]}}}, which --pattern does not have "
                         f"(it has: {', '.join('{' + f + '}' for f in pattern.fields) or 'no named fields'})")
    return lambda fields: template.format(**fields)


def no_library(files, pattern):
    """The error for files with no library, with why it is needed and how to give it."""
    example = files[0][1]
    lines = [
        f"no library given for {len(files)} row(s), e.g. {example.name}"
        + (" (--pattern has no {library} field)" if pattern is not None else "") + ".",
        "",
        "The library column says which files come from one sequencing library. hich marks",
        "duplicates within each library, so the files of one library (lanes, re-runs) must share",
        "its name, and files of different libraries must not: one name for two libraries marks",
        "real reads as duplicates, two names for one library leaves duplicates unmarked. hich",
        "does not guess it from file names.",
        "",
        "Say how the names give it with --pattern, in the syntax of Python's `parse` library:",
        "{library}, {read} for 1/2 or R1/R2, {} for anything, other {fields} become columns.",
    ]
    if FASTQ.search(example.name):
        suggested = suggest_pattern(example)
        if suggested:
            text, library = suggested
            lines.append(f"  --pattern '{text}'    # {example.name}: library {library}")
        lines += [
            "  --pattern '{library}_S{}_L{lane}_R{read}_001.fastq.gz'    # Illumina (bcl2fastq, BCL Convert)",
            "  --pattern '{plate}/{well}_R{read}.fq.gz' --library '{plate}_{well}'",
        ]
    else:
        lines.append(f"  --pattern '{{library}}{ALIGNED.search(example.name).group(0)}'    "
                     f"# {example.name}: library {ALIGNED.sub('', example.name)}")
    lines += ["or give every file one library:", "  --library lib1"]
    return SheetError("\n".join(lines))


def suggest_pattern(path):
    """A pattern for a FASTQ name: everything before its read token is the library."""
    s = stem(path)
    matches = list(READ_TOKEN.finditer(s))
    if not matches:
        return f"{{library}}{path.name[len(s):]}", s
    m = matches[-1]
    if m.start() == 0:
        return None
    prefix = "R" if m.group(0)[0] in "rR" else ""
    return (f"{{library}}{s[m.start() - 1]}{prefix}{{read}}{s[m.end():]}{path.name[len(s):]}",
            s[:m.start() - 1])


# ---- FASTQ ----------------------------------------------------------------------------------

def pair_fastq(files, pattern, skip_unmatched):
    """Rows for FASTQ files: [{'fastq1', 'fastq2'?, 'interleaved'?, 'fields', 'root'}], and
    notes."""
    notes = []
    index_reads = [rp for rp in files if INDEX_TOKEN.search(stem(rp[1]))]
    if index_reads:
        notes.append(f"skipped {len(index_reads)} index-read file(s) (I1/I2), e.g. {index_reads[0][1].name}")
    by_key = defaultdict(dict)
    fields_of = {}
    unmatched = []
    for root, f in files:
        if (root, f) in index_reads:
            continue
        if pattern is None:
            name, read = read_token(f)
            key, fields = (f.parent, name), {}
        else:
            m = pattern.match(root, f)
            if m is None:
                unmatched.append(f)
                continue
            fields, fixed = m
            read = read_number(fields.pop("read"), f) if "read" in fields else None
            where = f.absolute().parents[pattern.parts - 1]   # the folder above the matched parts
            key = (where, tuple(sorted(fields.items())), fixed)
        slot = by_key[key]
        if read in slot:
            if pattern is None:
                raise SheetError(f"{slot[read]} and {f} both look like read {read} of the same file")
            raise SheetError(f"{slot[read].name} and {f.name} get the same fields from --pattern"
                             + (f" (read {read})" if read else "")
                             + ": add a field for what differs between them")
        slot[read] = f
        fields_of[key] = (fields, root)
    if unmatched:
        if not skip_unmatched:
            raise SheetError(
                f"--pattern {pattern.text!r} does not match {len(unmatched)} FASTQ, e.g. "
                + ", ".join(f.name for f in unmatched[:3])
                + ". Change the pattern, or pass --skip-unmatched to leave them out")
        notes.append(f"skipped {len(unmatched)} FASTQ the pattern does not match, e.g. {unmatched[0].name}")
    rows = []
    for key, slot in sorted(by_key.items(), key=lambda kv: str(kv[0])):
        fields, root = fields_of[key]
        if 1 in slot and 2 in slot:
            rows.append({"fastq1": slot[1], "fastq2": slot[2], "fields": fields, "root": root})
        elif 2 in slot:
            raise SheetError(f"{slot[2]} is read 2, but no read 1 has the same "
                             + ("fields" if pattern else "name beside it"))
        else:
            f = slot.get(1) or slot[None]
            row = {"fastq1": f, "fields": fields, "root": root}
            if interleaved(f):
                row["interleaved"] = "true"
            rows.append(row)
    return rows, notes


def interleaved(path):
    """Whether the first two records of a FASTQ are mates: the same name, apart from /1 and /2."""
    opener = gzip.open if path.name.lower().endswith(".gz") else open
    with opener(path, "rt") as f:
        names = []
        for i, line in enumerate(f):
            if i % 4 == 0:
                names.append(line[1:].split()[0] if line.strip() else "")
            if len(names) == 2:
                break
    if len(names) < 2:
        return False
    a, b = (re.sub(r"/[12]$", "", n) for n in names)
    return a == b and a != ""


# ---- BAM and CRAM -------------------------------------------------------------------------

def inspect_aligned(path, reference, fasta_contigs):
    """What a BAM or CRAM holds: {'endedness', 'libraries', 'barcodes'}. Stops if it is
    unaligned, or was aligned to another reference than --reference."""
    import pysam
    pysam.set_verbosity(0)      # htslib's own messages (no index, no reference); errors are raised
    # Without --reference, htslib would fetch a CRAM's reference from the EBI: point it nowhere.
    os.environ["REF_PATH"] = "/nonexistent/hich-samplesheet/%s"
    os.environ.pop("REF_CACHE", None)
    is_cram = path.suffix.lower() == ".cram"
    info = {}
    with pysam.AlignmentFile(str(path), check_sq=False) as f:
        header = f.header.to_dict()
    sq = {s["SN"]: s for s in header.get("SQ", [])}
    if not sq:
        raise SheetError(unaligned(path))
    info["libraries"] = sorted({rg["LB"] for rg in header.get("RG", []) if rg.get("LB")})

    if fasta_contigs is not None:
        problems = []
        for name, s in sq.items():
            if name not in fasta_contigs:
                problems.append(f"contig {name} is not in {reference.name}")
            elif fasta_contigs[name]["length"] != s["LN"]:
                problems.append(f"contig {name} is {s['LN']} bp there and "
                                f"{fasta_contigs[name]['length']} bp in {reference.name}")
        if problems:
            raise SheetError(f"{path} was aligned to another reference than {reference}: "
                             + "; ".join(problems[:3]) + ("; ..." if len(problems) > 3 else ""))
        # The same names and lengths, other sequences: only the checksums tell.
        mismatched = [n for n, s in sq.items()
                      if s.get("M5") and fasta_contigs[n]["md5"]() != s["M5"].lower()]
        if mismatched:
            raise SheetError(f"{path}'s contig checksums (M5) do not match {reference.name}'s "
                             f"(e.g. {mismatched[0]}): it was aligned to another FASTA. For a CRAM, "
                             f"`hich cram-reference` rebuilds that FASTA from the checksums")

    try:
        records = head_records(path, reference if is_cram else None)
    except (OSError, ValueError) as e:
        if reference is not None or not is_cram:
            raise SheetError(f"{path} cannot be read" + (f" with {reference}" if is_cram else "")
                             + f": {e}")
        records = None      # a CRAM that needs its reference to decode
    if records is not None:
        if records and not any(not r.is_unmapped for r in records):
            raise SheetError(unaligned(path))
        info["endedness"] = "paired" if any(r.is_paired for r in records) else "single"
        info["barcodes"] = any(r.has_tag("CB") for r in records)
    else:
        info["endedness"] = info["barcodes"] = None
    return info


def head_records(path, reference):
    import pysam
    kwargs = {"reference_filename": str(reference)} if reference else {}
    records = []
    with pysam.AlignmentFile(str(path), check_sq=False, **kwargs) as f:
        for r in f.fetch(until_eof=True):
            _ = r.query_sequence            # decoding the sequence is what needs the reference
            records.append(r)
            if len(records) == RECORDS_INSPECTED:
                break
    return records


def unaligned(path):
    return (f"{path} is not aligned (no contigs in its header, or no mapped reads among its first "
            f"{RECORDS_INSPECTED}). hich realigns only FASTQ: convert it with "
            f"`samtools fastq -1 R1.fastq.gz -2 R2.fastq.gz -0 /dev/null -s /dev/null -n {path.name}` "
            f"(add `-T CB` to keep a barcode tag in the read names' comments) and list the FASTQ instead")


def fasta_lines(fasta):
    """A FASTA, plain or gzipped, streamed: (name, None) at each contig's header, then
    (name, line) for each of its sequence lines, stripped."""
    name = None
    with (gzip.open if fasta.name.endswith(".gz") else open)(fasta, "rt") as f:
        for line in f:
            if line.startswith(">"):
                name = line[1:].split()[0]
                yield name, None
            else:
                yield name, line.strip()


def fasta_contigs(fasta):
    """{name: {'length', 'md5' (a function, computed when first asked)}} for a FASTA, from
    its .fai when there is one."""
    fai = Path(f"{fasta}.fai")
    contigs = {}
    if fai.exists():
        for line in fai.read_text().splitlines():
            name, length, *_ = line.split("\t")
            contigs[name] = {"length": int(length)}
    else:
        for name, line in fasta_lines(fasta):
            if line is None:
                contigs[name] = {"length": 0}
            else:
                contigs[name]["length"] += len(line)
    md5s = {}

    def md5_of(name):
        # The SAM M5: the MD5 of the contig's sequence, upper case, without line breaks.
        if not md5s:
            digests = {}
            for current, line in fasta_lines(fasta):
                if line is None:
                    digests[current] = hashlib.md5()
                else:
                    digests[current].update(line.upper().encode())
            md5s.update((n, d.hexdigest()) for n, d in digests.items())
        return md5s.get(name)

    for name in contigs:
        contigs[name]["md5"] = (lambda n=name: md5_of(n))
    return contigs


# ---- the sheet ----------------------------------------------------------------------------

def sample_sheet(paths, reference=None, pattern=None, library=None, skip_unmatched=False):
    """The sample sheet's rows (dicts of column -> Path or str) and notes for the summary."""
    pattern = Pattern(pattern) if pattern else None
    library_of = library_template(library, pattern)
    constant = library is not None and not any(
        f is not None for _, f, _, _ in string.Formatter().parse(library))
    fastq, aligned = find_files(paths)
    rows, notes = pair_fastq(fastq, pattern, skip_unmatched)
    missing = []
    for row in rows:
        if library_of is None:
            missing.append((row["root"], row["fastq1"]))
        else:
            row["library"] = library_of(row["fields"])

    contigs = fasta_contigs(reference) if reference else None
    aligned_endedness = Counter()
    barcodes = Counter()
    undecoded = 0
    for root, path in aligned:
        info = inspect_aligned(path, reference, contigs)
        column = "cram" if path.suffix.lower() == ".cram" else "bam"
        row = {column: path, "fields": {}}
        m = pattern.match(root, path) if pattern else None
        if m is not None:
            row["fields"] = {k: v for k, v in m[0].items() if k != "read"}
        if m is not None and library_of is not None:
            row["library"] = library_of(m[0])
        elif constant:
            row["library"] = library
        elif len(info["libraries"]) == 1:
            row["library"] = info["libraries"][0]
        else:
            missing.append((root, path))
        if len(info["libraries"]) > 1:
            notes.append(f"{path.name}'s read groups name {len(info['libraries'])} libraries "
                         f"({', '.join(info['libraries'][:4])}{', ...' if len(info['libraries']) > 4 else ''}); "
                         f"hich treats a file as one library and marks duplicates across all of it")
        rows.append(row)
        aligned_endedness[info["endedness"]] += 1
        barcodes[info["barcodes"]] += 1
        undecoded += info["endedness"] is None
    if missing:
        raise no_library(missing, pattern)

    # One endedness per run.
    fastq_rows = [r for r in rows if "fastq1" in r]
    paired = [r for r in fastq_rows if "fastq2" in r or "interleaved" in r]
    single = [r for r in fastq_rows if r not in paired]
    if paired and single:
        raise SheetError(
            f"found paired-end FASTQ ({len(paired)}, e.g. {paired[0]['fastq1'].name}) and single-end FASTQ "
            f"({len(single)}, e.g. {single[0]['fastq1'].name}); a run is all paired-end or all single-end. If the single-end "
            f"files are read 1 of a pair, their read 2 did not get the same fields from the pattern")
    fastq_endedness = "paired" if paired else "single" if single else None
    endedness_values = {l for l in aligned_endedness if l} | ({fastq_endedness} if fastq_endedness else set())
    if len(endedness_values) > 1:
        raise SheetError("the inputs mix paired-end and single-end reads; a run is all paired-end or all single-end")

    if aligned:
        if not fastq_rows:
            endedness = next(iter(endedness_values), None)
            notes.append(f"a sheet of BAM/CRAM only: set `endedness: {endedness or 'paired or single'}` in the params file")
        if contigs is None:
            notes.append("BAM/CRAM contigs not checked against the reference: pass --reference to check them")
        if undecoded:
            notes.append(f"{undecoded} CRAM(s) need their reference to decode, so their endedness is not shown: "
                         f"pass --reference")
        if barcodes[True]:
            notes.append(f"{barcodes[True]} aligned file(s) carry CB tags: `hook: tag` uses them as cell barcodes")
    for row in rows:
        row.pop("root", None)
    return rows, notes


def write(rows, output):
    extra = list(dict.fromkeys(k for r in rows for k in r.get("fields", {})
                               if k not in ("library", "read")))
    columns = [c for c in COLUMNS if any(c in r for r in rows)] + extra
    base = output.resolve().parent

    def cell(row, column):
        value = row.get(column) if column in COLUMNS else row.get("fields", {}).get(column)
        if isinstance(value, Path):
            p = value.resolve()
            return str(p.relative_to(base)) if p.is_relative_to(base) else str(p)
        return "" if value is None else str(value)

    rows.sort(key=lambda r: (r["library"], str(r.get("fastq1") or r.get("bam") or r.get("cram"))))
    with open(output, "w") as f:
        f.write("\t".join(columns) + "\n")
        for row in rows:
            f.write("\t".join(cell(row, c) for c in columns) + "\n")


def summary(rows, output, notes):
    per_library = Counter(r["library"] for r in rows)
    kinds = Counter("paired FASTQ" if "fastq2" in r else "interleaved FASTQ" if "interleaved" in r
                    else "single-end FASTQ" if "fastq1" in r else "BAM" if "bam" in r else "CRAM"
                    for r in rows)
    lines = [f"hich samplesheet: wrote {output}: {len(rows)} row(s), "
             + ", ".join(f"{n} {k}" for k, n in sorted(kinds.items())),
             f"  {len(per_library)} librar{'y' if len(per_library) == 1 else 'ies'} (duplicates are "
             f"marked within each; check that each is one library):"]
    shown = sorted(per_library.items())
    lines += [f"    {name}  {n} file(s)" for name, n in shown[:20]]
    if len(shown) > 20:
        lines.append(f"    ... and {len(shown) - 20} more")
    lines += [f"  note: {n}" for n in notes]
    return "\n".join(lines)
