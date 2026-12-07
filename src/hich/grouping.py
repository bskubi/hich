"""The check that a record stream is grouped by read name, shared by hich edit and hich tag.

Aligner output reaches them without `samtools collate`: the aligner writes every record of a
read pair together, in input order. This checks that instead of trusting it. Remembering
every name would grow with the run, so only the last `window` finished names are kept: a
broken grouping shows up as a read whose records are split across nearby output, which this
catches. It costs one string comparison per record and a set lookup per read name.
"""

import sys

WINDOW = 100_000


class Grouping:
    def __init__(self, command, path, window=WINDOW):
        self.command, self.path, self.window = command, path, window
        self.recent = set()
        self.order = []         # ring buffer of the names in `recent`, oldest at `head`
        self.head = 0
        self.current = None

    def starts_read(self, name):
        """Whether `name` starts a new read: true for the first record of each read name.
        Stops the run if the name already had records before another read's."""
        if name == self.current:
            return False
        if name in self.recent:
            sys.exit(f"{self.command}: read {name} in {self.path} appears again after other "
                     "reads: the input is not grouped by read name")
        if self.current is not None:
            if len(self.order) < self.window:
                self.order.append(self.current)
            else:
                self.recent.discard(self.order[self.head])
                self.order[self.head] = self.current
                self.head = (self.head + 1) % self.window
            self.recent.add(self.current)
        self.current = name
        return True
