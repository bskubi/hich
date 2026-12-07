"""hich run: run the pipeline installed with this hich.

    hich run -params-file params.yaml [-profile small] [-resume] [other nextflow run options]

The same as `nextflow run PIPELINE ...`, where PIPELINE is the copy of the pipeline installed
with this hich (`share/hich` in the conda environment), so the pipeline and the hich command
are the same version. In a checkout (`pip install -e .`), PIPELINE is the checkout.
"""

import argparse
import os
import sys
from pathlib import Path


def pipeline_dir():
    checkout = Path(__file__).resolve().parents[2]
    if (checkout / "main.nf").exists():
        return checkout
    return Path(sys.prefix) / "share" / "hich"


def add_parser(subparsers):
    p = subparsers.add_parser(
        "run", help="run the pipeline installed with hich (nextflow run options follow)",
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
        allow_abbrev=False)
    p.set_defaults(func=run, passthrough=True)


def run(args):
    os.execvp("nextflow", ["nextflow", "run", str(pipeline_dir()), *args.rest])
