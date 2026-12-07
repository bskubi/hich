"""hich cram-reference: build the reference FASTA a sample sheet's CRAMs were written with,
from the contig checksums in their headers.

    hich cram-reference samples.tsv -o genome.fa [--source TEMPLATE ...] [--cache DIR]

Run it once before the pipeline, when the CRAMs' reference FASTA is not at hand, and give the
FASTA it writes as the run's reference (`reference_fasta: genome.fa`).

1. Reads the header of every CRAM in the sheet's `cram` column. Each contig (`@SQ`) must
   carry its checksum (`M5`), and a contig must have the same length and checksum in every
   file: CRAMs written against different references stop it. BAMs in the `bam` column are
   checked the same way where they carry checksums, and for contig lengths where not.
2. Fetches each contig's sequence by its checksum: from the EBI's CRAM reference registry
   by default, or from the sources given (`--source`), tried in order. Each sequence is
   checked against its checksum, so a sequence that arrives is the one the CRAMs were
   written with.
3. Writes the FASTA, contigs in header order, and its index (`.fai`).

A contig found in no source (custom contigs, spike-ins and patched sequences are often not
in the EBI registry) stops it, with the contigs it could not find; nothing is written.
Fetched sequences are kept in the cache folder until the FASTA is written, so a run that
stopped part way resumes; with --cache they are kept for good, in htslib's REF_CACHE layout.

The FASTA is upper case: the checksums are of the upper-case sequence, so a soft-masked
reference's lower case is not recoverable from them.
"""

import argparse
import csv
import hashlib
import shutil
import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from . import __version__

EBI = "https://www.ebi.ac.uk/ena/cram/md5/%s"
LINE = 60
CHUNK = 1 << 20
# Bytes the checksum skips: htslib's M5 is of the sequence without whitespace or other
# non-printing characters, upper-cased.
NON_PRINTING = bytes(range(33)) + bytes(range(127, 256))


class CramReferenceError(Exception):
    pass


def add_parser(subparsers):
    p = subparsers.add_parser(
        "cram-reference", help="build the reference FASTA a sample sheet's CRAMs were written with",
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("sheet", type=Path, help="the sample sheet (tab-separated, with a cram column)")
    p.add_argument("-o", "--output", type=Path, required=True, help="the FASTA to write")
    p.add_argument("--source", action="append", metavar="TEMPLATE",
                   help="where to fetch a sequence by checksum, as in htslib's REF_PATH: a URL or "
                        "path in which %%s is the checksum, and %%2s takes its next two characters "
                        f"(e.g. /data/refs/%%2s/%%2s/%%s). Repeatable, tried in order. Default: {EBI.replace('%', '%%')}")
    p.add_argument("--cache", type=Path,
                   help="keep fetched sequences here (htslib REF_CACHE layout) and reuse them. "
                        "Default: <output>.download/, removed once the FASTA is written")
    p.add_argument("--jobs", type=int, default=4, help="sequences fetched at once (default: 4)")
    p.add_argument("--force", action="store_true", help="overwrite the output if it exists")
    p.set_defaults(func=run)


def run(args):
    if args.output.exists() and not args.force:
        sys.exit(f"hich cram-reference: {args.output} exists; pass --force to overwrite it")
    try:
        contigs, crams = build(args.sheet, args.output, args.source, args.cache, args.jobs)
    except CramReferenceError as e:
        sys.exit(f"hich cram-reference: {e}")
    total = sum(c["length"] for c in contigs.values())
    print(f"hich cram-reference: wrote {args.output} ({len(contigs)} contigs, {total:,} bp) and its "
          f"index, from the checksums in {crams} CRAM(s).\n"
          f"Give it to the run as reference_fasta: {args.output}", file=sys.stderr)


def build(sheet, output, sources=None, cache=None, jobs=4):
    """Check the sheet's files, fetch their contigs and write the FASTA; returns the contigs
    and the number of CRAMs. Raises CramReferenceError."""
    files = sheet_files(sheet)
    contigs = header_contigs(files)
    keep = cache is not None
    cache = cache or output.with_name(output.name + ".download")
    fetched = fetch_all(contigs, sources or [EBI], cache, jobs)
    write_fasta(contigs, fetched, output)
    if not keep:
        shutil.rmtree(cache, ignore_errors=True)
    return contigs, sum(1 for _, kind, _ in files if kind == "cram")


# ---- the sheet's files and their contigs ---------------------------------------------------

def sheet_files(sheet):
    """[(row number, 'cram' or 'bam', path)] for the sheet's aligned files."""
    if not sheet.exists():
        raise CramReferenceError(f"{sheet} does not exist")
    with open(sheet, newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    files = []
    for n, row in enumerate(rows, 1):
        for kind in ("cram", "bam"):
            value = (row.get(kind) or "").strip()
            if value:
                path = Path(value) if value.startswith("/") else sheet.parent / value
                if not path.exists():
                    raise CramReferenceError(f"sample-sheet row {n}: {value} does not exist")
                files.append((n, kind, path))
    if not any(kind == "cram" for _, kind, _ in files):
        raise CramReferenceError(f"{sheet} has no CRAM rows (column cram)")
    return files


def header_contigs(files):
    """{name: {'length', 'md5', 'first'}} in header order (the first file's, then contigs
    other files add). Stops on a CRAM contig without a checksum, or a contig whose length or
    checksum differs between files."""
    import pysam
    pysam.set_verbosity(0)      # reading headers needs no index or reference
    contigs, problems = {}, []
    for n, kind, path in files:
        with pysam.AlignmentFile(str(path), check_sq=False) as f:
            sq = f.header.to_dict().get("SQ", [])
        if not sq:
            problems.append(f"{path.name} (row {n}) has no contigs in its header: it is not aligned")
        missing = [s["SN"] for s in sq if kind == "cram" and not s.get("M5")]
        if missing:
            problems.append(f"{path.name} (row {n}) gives no checksum (M5) for {len(missing)} "
                            f"contig(s), e.g. {missing[0]}")
        for s in sq:
            name, length, md5 = s["SN"], s["LN"], (s.get("M5") or "").lower() or None
            known = contigs.get(name)
            if known is None:
                contigs[name] = {"length": length, "md5": md5, "first": path.name}
            elif known["length"] != length:
                problems.append(f"contig {name} is {known['length']} bp in {known['first']} but "
                                f"{length} bp in {path.name}")
            elif md5 and known["md5"] and md5 != known["md5"]:
                problems.append(f"contig {name} has checksum {known['md5']} in {known['first']} but "
                                f"{md5} in {path.name}")
            elif md5 and not known["md5"]:
                known["md5"] = md5
    no_md5 = [name for name, c in contigs.items() if not c["md5"]]
    if no_md5 and not problems:
        problems.append(f"no file gives a checksum (M5) for {len(no_md5)} contig(s) of the BAMs, "
                        f"e.g. {no_md5[0]}")
    if problems:
        raise CramReferenceError("the sheet's files were not all written against one reference with "
                              "checksums:\n  " + "\n  ".join(problems[:10])
                              + (f"\n  ... and {len(problems) - 10} more" if len(problems) > 10 else ""))
    return contigs


# ---- fetching sequences by checksum ---------------------------------------------------------

def expand(template, md5):
    """A REF_PATH-style template for one checksum: %Ns takes the checksum's next N characters,
    %s the rest. A template without %s is a folder, holding files named by checksum."""
    if "%" not in template:
        return template.rstrip("/") + "/" + md5
    out, i, rest = [], 0, md5
    while i < len(template):
        c = template[i]
        if c == "%" and i + 1 < len(template):
            j = i + 1
            while j < len(template) and template[j].isdigit():
                j += 1
            if j < len(template) and template[j] == "s":
                width = int(template[i + 1:j]) if j > i + 1 else len(rest)
                out.append(rest[:width])
                rest = rest[width:]
                i = j + 1
                continue
        out.append(c)
        i += 1
    return "".join(out)


def cache_path(cache, md5):
    return cache / md5[:2] / md5[2:4] / md5[4:]


def fetch_all(contigs, sources, cache, jobs):
    """{md5: path of its sequence in the cache}. Stops, naming them, if any is found nowhere."""
    md5s = sorted({c["md5"] for c in contigs.values()})
    with ThreadPoolExecutor(max_workers=max(1, jobs)) as pool:
        results = dict(zip(md5s, pool.map(lambda m: fetch(m, sources, cache), md5s)))
    failed = {m: r for m, r in results.items() if isinstance(r, list)}
    if failed:
        names = {c["md5"]: name for name, c in contigs.items()}
        lines = [f"{names[m]} ({m}): " + "; ".join(reasons) for m, reasons in sorted(
            failed.items(), key=lambda kv: names[kv[0]])]
        raise CramReferenceError(
            f"{len(failed)} of {len(md5s)} contig sequences were found in no source; nothing was "
            f"written. Give a source that has them (--source), or the FASTA itself:\n  "
            + "\n  ".join(lines[:10]) + (f"\n  ... and {len(lines) - 10} more" if len(lines) > 10 else ""))
    return results


def fetch(md5, sources, cache):
    """The cached sequence's path, or the list of reasons each source failed."""
    target = cache_path(cache, md5)
    if target.exists() and checksum(target) == md5:
        return target
    target.parent.mkdir(parents=True, exist_ok=True)
    partial = target.with_name(target.name + ".partial")
    reasons = []
    for template in sources:
        where = expand(template, md5)
        try:
            got = copy_normalized(where, partial)
        except FileNotFoundError:
            reasons.append(f"not in {template}")
            continue
        except OSError as e:
            reasons.append(f"{template}: {e}")
            continue
        if got != md5:
            reasons.append(f"{template} gave a sequence with another checksum ({got})")
            partial.unlink(missing_ok=True)
            continue
        partial.replace(target)
        return target
    return reasons


def copy_normalized(where, dest):
    """Copy a sequence from a URL or path to dest, without non-printing characters and upper
    case; returns its checksum. FileNotFoundError when the source does not have it."""
    digest = hashlib.md5()
    with opened(where) as src, open(dest, "wb") as out:
        while chunk := src.read(CHUNK):
            chunk = chunk.translate(None, NON_PRINTING).upper()
            digest.update(chunk)
            out.write(chunk)
    return digest.hexdigest()


def opened(where, attempts=3):
    if "://" not in where:
        return open(where, "rb")
    if where.startswith("file://"):
        return open(where[len("file://"):], "rb")
    request = urllib.request.Request(where, headers={"User-Agent": f"hich/{__version__}"})
    for attempt in range(attempts):
        try:
            return urllib.request.urlopen(request, timeout=60)
        except urllib.error.HTTPError as e:
            if e.code == 404:
                raise FileNotFoundError(where)
            if e.code < 500 or attempt == attempts - 1:
                raise OSError(f"HTTP {e.code}")
        except urllib.error.URLError as e:
            if attempt == attempts - 1:
                raise OSError(str(e.reason))
        time.sleep(2 ** attempt)


def checksum(path):
    digest = hashlib.md5()
    with open(path, "rb") as f:
        while chunk := f.read(CHUNK):
            digest.update(chunk)
    return digest.hexdigest()


# ---- writing the FASTA ----------------------------------------------------------------------

def write_fasta(contigs, fetched, output):
    """Write the FASTA (via a temporary name, so a stopped run leaves none) and its .fai."""
    import pysam
    output.parent.mkdir(parents=True, exist_ok=True)
    partial = output.with_name(output.name + ".partial")
    with open(partial, "wb") as out:
        for name, c in contigs.items():
            out.write(f">{name}\n".encode())
            written, carry = 0, b""
            with open(fetched[c["md5"]], "rb") as src:
                while chunk := src.read(CHUNK):
                    data = carry + chunk
                    full = len(data) - len(data) % LINE
                    for i in range(0, full, LINE):
                        out.write(data[i:i + LINE] + b"\n")
                    carry = data[full:]
                    written += len(chunk)
            if carry:
                out.write(carry + b"\n")
            if written != c["length"]:
                partial.unlink(missing_ok=True)
                raise CramReferenceError(f"contig {name}: the sequence fetched is {written} bp, the "
                                      f"headers say {c['length']} bp")
    partial.replace(output)
    Path(f"{output}.fai").unlink(missing_ok=True)
    pysam.faidx(str(output))
