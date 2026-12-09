"""hich edit: run the user hook over one input file's records.

Reads a BAM grouped by read name (and stops if it is not: see hich/grouping.py), passes
the records through the user's hook, checks that every record leaving the hook carries the
barcode tag and that it is the same across a read name, appends the input file's suffix to
every read name (so names are unique across a run's input files), and writes uncompressed
BAM. Without a hook, hich tag does the rest of this job (hich/tag.py).
"""

import importlib.util
import json
import sys

import pysam

from .grouping import WINDOW, Grouping
from .hook import Context, barcodes, templates
from .output import BARCODE_TAG, with_program, write_stats


def load_hook(path):
    spec = importlib.util.spec_from_file_location("hich_user_hook", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    if not hasattr(module, "barcode") and not hasattr(module, "edit"):
        sys.exit(f"hich edit: {path} must define barcode(read), or edit(records, ctx)")
    return module


def grouped(records, ctx, window=WINDOW):
    """Pass records through, stopping if a read name comes back after its group ended."""
    grouping = Grouping("hich edit", ctx.path, window)
    for record in records:
        grouping.starts_read(record.query_name)
        yield record


def counted(records, ctx, key):
    for record in records:
        ctx.count(key)
        yield record


def checked(records, ctx, tag):
    """Pass records through, stopping on a missing barcode, or on one that
    differs between records of the same read name."""
    for group in templates(records):
        barcodes = {r.get_tag(tag) if r.has_tag(tag) else None for r in group}
        if None in barcodes:
            sys.exit(f"hich edit: read {group[0].query_name} in {ctx.path} "
                     f"has no {tag} tag after the hook")
        if len(barcodes) > 1:
            sys.exit(f"hich edit: read {group[0].query_name} in {ctx.path} "
                     f"has different {tag} values: {sorted(barcodes)}")
        ctx.count("templates_out")
        yield from group


def suffixed(records, suffix):
    """Append `suffix` to every read name, after the hook has seen the original names.
    hich groups records by read name across the whole run, so names must not repeat
    between input files; the suffix names the file's sample-sheet row."""
    for record in records:
        record.query_name = record.query_name + suffix
        yield record


def run(args):
    with open(args.row) as f:
        ctx = Context(path=args.path, row=json.load(f))
    hook = load_hook(args.hook)

    with pysam.AlignmentFile(args.input, "rb", check_sq=False) as bam_in:
        header = bam_in.header.to_dict()
        if hasattr(hook, "header"):
            header = hook.header(header, ctx)
        header = with_program(header, "hich edit")

        records = counted(grouped(bam_in.fetch(until_eof=True), ctx), ctx, "records_in")
        records = (hook.edit(records, ctx) if hasattr(hook, "edit")
                   else barcodes(hook.barcode, records, ctx, BARCODE_TAG,
                                 getattr(hook, "PREFIX_LIBRARY", True)))
        records = checked(records, ctx, BARCODE_TAG)
        if args.read_suffix:
            records = suffixed(records, args.read_suffix)
        records = counted(records, ctx, "records_out")

        with pysam.AlignmentFile(args.output, "wbu",
                                 header=pysam.AlignmentHeader.from_dict(header)) as bam_out:
            try:
                for record in records:
                    bam_out.write(record)
            except SystemExit:
                raise
            except Exception as error:
                sys.exit(f"hich edit: the hook failed on {ctx.path} after "
                         f"{ctx.counts['records_in']} input records: {error!r}")

    if args.stats:
        write_stats(args.stats, args.path, ctx.counts)


def add_parser(subparsers):
    p = subparsers.add_parser("edit", help="run the user hook over one input file's records "
                                           "(without a hook, use hich tag)")
    p.add_argument("input", nargs="?", default="-", help="BAM grouped by read name (default: stdin)")
    p.add_argument("output", nargs="?", default="-", help="uncompressed BAM (default: stdout)")
    p.add_argument("--row", required=True, help="JSON file holding this input file's sample-sheet row")
    p.add_argument("--path", required=True, help="the input file's original path, for the hook")
    p.add_argument("--hook", required=True, help="Python file defining barcode(read), or edit(records, ctx)")
    p.add_argument("--stats", help="tidy TSV of the hook's counts")
    p.add_argument("--read-suffix", help="text appended to every read name, after the hook")
    p.set_defaults(func=run)
