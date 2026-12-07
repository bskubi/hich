"""What a user hook receives: the input file's context, and a helper that
groups a name-grouped record stream into one list per read name."""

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
