"""What hich edit and hich tag both write: their @PG header line and the counts file."""

import csv
import sys

from . import __version__

# The barcode tag every hich run uses: the hook (or hich tag) sets it, samtools markdup and
# alnbase read it.
BARCODE_TAG = "CB"


def with_program(header, name):
    """The header (a dict, as pysam's to_dict() gives) with a @PG line for this command."""
    programs = header.setdefault("PG", [])
    programs.append({"ID": f"{name.replace(' ', '-')}.{len(programs)}", "PN": name,
                     "VN": __version__, "CL": " ".join(sys.argv)})
    return header


def write_stats(path, input_path, counts):
    """Counts as a tidy TSV: input_file, key, value, in key order."""
    with open(path, "w", newline="") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(["input_file", "key", "value"])
        for key, value in sorted(counts.items()):
            out.writerow([input_path, key, value])
