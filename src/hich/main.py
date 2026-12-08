"""The hich command line: one subcommand per tool."""

import argparse

from . import __version__, cramref, edit, params, run, samplesheet, tag


def main(argv=None):
    parser = argparse.ArgumentParser(prog="hich")
    parser.add_argument("--version", action="version", version=__version__)
    subparsers = parser.add_subparsers(required=True)
    edit.add_parser(subparsers)
    tag.add_parser(subparsers)
    samplesheet.add_parser(subparsers)
    params.add_parser(subparsers)
    cramref.add_parser(subparsers)
    run.add_parser(subparsers)
    # Only `hich run` takes options it does not know: they are nextflow's.
    args, rest = parser.parse_known_args(argv)
    if rest and not getattr(args, "passthrough", False):
        parser.error(f"unrecognized arguments: {' '.join(rest)}")
    args.rest = rest
    args.func(args)


if __name__ == "__main__":
    main()
