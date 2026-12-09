"""What a user hook receives.

A hook is a Python file. Most define one function, which says what a read's barcode is:

    def barcode(read):
        return read.name.split(":")[0]

`read` is one read, with all its records (a pair's two mates, and any split pieces):

    read.name       the read name, as sequenced
    read.tag("ba")  a tag's value, from the first of the read's records that has it; None if none does
    read.file       the input file's name, e.g. MS8A_MP.Z0001.fastq.gz
    read.row        the input file's sample-sheet row, e.g. read.row["library"]
    read.records    the read's pysam records, to look at anything else

Return the barcode as text, or None to drop the read. hich writes `<library>:<barcode>`
to the CB tag of every record of the read, so barcodes reused across libraries stay apart.
A hook whose barcodes already name their library sets PREFIX_LIBRARY = False, and hich
writes them unchanged.

A hook that must change records, or the header, defines edit(records, ctx) instead
(docs/architecture.md, The record hook).
"""

from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path


@dataclass
class Context:
    path: str           # the input file this stream came from
    row: dict           # that file's sample-sheet row
    counts: Counter = field(default_factory=Counter)

    @property
    def filename(self) -> str:
        return Path(self.path).name

    def count(self, key: str, n: int = 1) -> None:
        """Add n to one of the hook's statistics, written to the stats file."""
        self.counts[key] += n


def templates(records):
    """Yield the records of one read name at a time, as a list.

    The stream must be grouped by read name: the aligner writes it so (or `samtools
    collate` groups pre-aligned input), and `hich edit` stops if a name comes back."""
    group = []
    for record in records:
        if group and record.query_name != group[0].query_name:
            yield group
            group = []
        group.append(record)
    if group:
        yield group


@dataclass
class Read:
    """One read and its records, as a barcode() hook sees it."""
    records: list
    ctx: Context

    @property
    def name(self) -> str:
        return self.records[0].query_name

    def tag(self, name: str):
        return next((r.get_tag(name) for r in self.records if r.has_tag(name)), None)

    @property
    def file(self) -> str:
        return self.ctx.filename

    @property
    def row(self) -> dict:
        return self.ctx.row


def barcodes(barcode, records, ctx, tag="CB", prefix_library=True):
    """Run a barcode(read) hook: set `<library>:<barcode>` (or the barcode alone, without
    prefix_library) on every record of each read, or drop the read when it returns None."""
    prefix = f"{ctx.row['library']}:" if prefix_library else ""
    for template in templates(records):
        value = barcode(Read(template, ctx))
        if value is None:
            ctx.count("reads_dropped")
            continue
        for record in template:
            record.set_tag(tag, f"{prefix}{value}", value_type="Z")
        yield from template
