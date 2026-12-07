"""hich tag: label one input file's records when the run has no hook.

Without a hook (bulk data) a record needs only what every hich run needs: the
barcode tag, here the library name, and the input file's read-name suffix, so
names are unique across a run's input files. `hich tag` writes both, checks
that the input is grouped by read name as `hich edit` does, writes the same
counts, and writes uncompressed BAM. It is one plain loop over the records,
about half the time of `hich edit`, which goes through the hook machinery.
"""

import json

import pysam

from .grouping import Grouping
from .output import BARCODE_TAG, with_program, write_stats


def run(args):
    with open(args.row) as f:
        library = json.load(f)["library"]
    suffix = args.read_suffix or ""

    grouping = Grouping("hich tag", args.path)
    records = templates = 0
    with pysam.AlignmentFile(args.input, "rb", check_sq=False) as bam_in:
        header = with_program(bam_in.header.to_dict(), "hich tag")
        with pysam.AlignmentFile(args.output, "wbu",
                                 header=pysam.AlignmentHeader.from_dict(header)) as bam_out:
            for record in bam_in.fetch(until_eof=True):
                name = record.query_name
                if grouping.starts_read(name):
                    templates += 1
                record.query_name = name + suffix
                record.set_tag(BARCODE_TAG, library, value_type="Z")
                bam_out.write(record)
                records += 1

    if args.stats:
        write_stats(args.stats, args.path, {"records_in": records, "records_out": records,
                                            "templates_out": templates})


def add_parser(subparsers):
    p = subparsers.add_parser(
        "tag", help="without a hook: barcode = library, read-name suffix, grouping check")
    p.add_argument("input", nargs="?", default="-", help="BAM grouped by read name (default: stdin)")
    p.add_argument("output", nargs="?", default="-", help="uncompressed BAM (default: stdout)")
    p.add_argument("--row", required=True, help="JSON file holding this input file's sample-sheet row")
    p.add_argument("--path", required=True, help="the input file's original path, for messages and counts")
    p.add_argument("--stats", help="tidy TSV of the counts")
    p.add_argument("--read-suffix", help="text appended to every read name")
    p.set_defaults(func=run)
