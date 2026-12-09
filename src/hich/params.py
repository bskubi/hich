"""hich params: write a params file, checked against hich's settings.

    hich params [EXAMPLE] --input samples.tsv --reference genome.fa [--set KEY=VALUE ...]
                [-o params.yaml] [--force]

EXAMPLE is one of the example params files (examples/params/, listed below), without
`.yaml`; its comments are kept. Without one, the file holds only what you set.

--input and --reference set `input` and `reference_fasta`. --set sets any other setting, its
value read as YAML. Files are written as absolute paths, so the run can start from any folder:

    --set hook=file pseudobulk=false cells_min_reads=1 contacts_enzymes='[DpnII]'

Each setting is checked against nextflow_schema.json: an unknown name, a value of the wrong
type, or one outside its allowed values stops it, as does a required setting left unset. A
setting that is already in the file, or commented out there, is replaced on its own line.
"""

import argparse
import difflib
import json
import re
import sys
from pathlib import Path

import yaml

from .run import pipeline_dir


class ParamsError(Exception):
    pass


def examples():
    return sorted(p.stem for p in (pipeline_dir() / "examples" / "params").glob("*.yaml"))


def add_parser(subparsers):
    p = subparsers.add_parser(
        "params", help="write a params file, checked against hich's settings",
        description=__doc__, epilog="examples: " + ", ".join(examples()),
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("example", nargs="?", help="an example params file to start from")
    p.add_argument("--input", type=Path, help="the sample sheet (input)")
    p.add_argument("--reference", type=Path, help="the reference FASTA (reference_fasta)")
    p.add_argument("--set", nargs="+", action="extend", default=[], metavar="KEY=VALUE", dest="settings",
                   help="any other setting, its value read as YAML")
    p.add_argument("-o", "--output", type=Path, default=Path("params.yaml"))
    p.add_argument("--force", action="store_true", help="overwrite the output if it exists")
    p.set_defaults(func=run)


def run(args):
    try:
        if args.output.exists() and not args.force:
            raise ParamsError(f"{args.output} exists; pass --force to overwrite it")
        settings = {}
        for name, path in (("input", args.input), ("reference_fasta", args.reference)):
            if path is not None:
                settings[name] = str(path)
        for item in args.settings:
            key, sep, value = item.partition("=")
            if not sep or not key:
                raise ParamsError(f"--set {item!r}: write it as KEY=VALUE")
            settings[key] = yaml.safe_load(value) if value else None
        text = params_text(args.example, settings)
    except ParamsError as e:
        sys.exit(f"hich params: {e}")
    args.output.write_text(text)
    print(f"hich params: wrote {args.output}. Check it, then run:\n"
          f"  hich run -params-file {args.output} -resume", file=sys.stderr)


def schema_properties():
    schema = json.loads((pipeline_dir() / "nextflow_schema.json").read_text())
    props, required = {}, set()
    for group in schema["$defs"].values():
        props.update(group["properties"])
        required.update(group.get("required", []))
    return props, required


TYPES = {"string": str, "integer": int, "boolean": bool, "array": list}
KINDS = {"string": "text", "integer": "a whole number", "number": "a number", "boolean": "true or false",
         "array": "a list"}


def check(key, value, props):
    """Stop unless the schema allows `value` for `key`."""
    if key not in props:
        close = difflib.get_close_matches(key, props, n=1)
        raise ParamsError(f"{key} is not a hich setting" + (f"; did you mean {close[0]}?" if close else ""))
    if value is None:
        return
    p = props[key]
    kind = p["type"]
    ok = (isinstance(value, (int, float)) and not isinstance(value, bool)) if kind == "number" \
        else isinstance(value, TYPES[kind]) and not (kind == "integer" and isinstance(value, bool))
    if not ok:
        raise ParamsError(f"{key} must be {KINDS[kind]}, not {value!r}")
    items = value if kind == "array" else [value]
    allowed = p.get("enum") or p.get("items", {}).get("enum")
    bad = [v for v in items if allowed and v not in allowed]
    if bad:
        raise ParamsError(f"{key}: {bad[0]!r} is not allowed; choose from {', '.join(map(str, allowed))}")
    if kind == "array" and "items" in p:
        check_items = TYPES.get(p["items"]["type"])
        if check_items and not all(isinstance(v, check_items) for v in items):
            raise ParamsError(f"{key} must be a list of {p['items']['type']} values, not {value!r}")
    if key == "reference_fasta" and str(value).endswith(".gz"):
        raise ParamsError(f"reference_fasta: {value} is compressed; decompress it first (gunzip {value})")
    if p.get("format") == "file-path" and p.get("exists") and not Path(value).is_file():
        option = {"input": "--input", "reference_fasta": "--reference"}.get(key, f"--set {key}=...")
        raise ParamsError(f"{key}: {value} does not exist; set it with {option}")
    limits = p["items"] if kind == "array" else p
    low, high = limits.get("minimum"), limits.get("maximum")
    for v in items:
        if isinstance(v, (int, float)) and ((low is not None and v < low) or (high is not None and v > high)):
            raise ParamsError(f"{key}: {v} must be " + (f"from {low} to {high}" if low is not None and high is not None
                                                          else f"at least {low}" if low is not None else f"at most {high}"))


def params_text(example, settings):
    """The params file: the example's text (or none) with each setting written on its own line."""
    props, required = schema_properties()
    if example:
        # The example's own files (input, reference_fasta) are checked and resolved like yours.
        path = pipeline_dir() / "examples" / "params" / f"{example}.yaml"
        if path.is_file():
            for key, value in (yaml.safe_load(path.read_text()) or {}).items():
                if key not in settings and props.get(key, {}).get("format") == "file-path":
                    settings[key] = value
    for key, value in settings.items():
        check(key, value, props)
        # A file is written as an absolute path, so the run can start from any folder.
        if value is not None and props[key].get("format") == "file-path":
            settings[key] = str(Path(value).resolve())
    if example:
        path = pipeline_dir() / "examples" / "params" / f"{example}.yaml"
        if not path.is_file():
            raise ParamsError(f"no example {example!r}; choose from {', '.join(examples())}")
        lines = path.read_text().splitlines()
    else:
        lines = ["# hich params file, written by hich params. docs/config.md describes every setting."]
    added = []
    for key, value in settings.items():
        line = f"{key}: {dump(value)}" if value is not None else None
        # The setting's own line, or a commented-out one ("# key: ..."), is replaced in place,
        # keeping its comment.
        at = next((i for i, l in enumerate(lines) if re.match(rf"\s*#?\s*{key}\s*:", l)), None)
        if at is None:
            if line:
                added.append(line)
        else:
            old = lines[at].lstrip().lstrip("#").lstrip()
            comment = re.search(r"\s+(#.*)$", old)
            new = line if line else "# " + old.split("#")[0].rstrip()
            lines[at] = f"{new:<34} {comment.group(1)}" if comment else new
    if added:
        lines += ["", "# Set with hich params."] + added
    text = "\n".join(lines) + "\n"
    try:
        final = yaml.safe_load(text) or {}
    except yaml.YAMLError as e:
        raise ParamsError(f"the result is not valid YAML: {e}")
    for key, value in final.items():
        check(key, value, props)
    missing = sorted(k for k in required if final.get(k) is None)
    if "methylation" in str(final.get("assay", "")) and not final.get("conversion_chemistry"):
        missing.append("conversion_chemistry")
    if final.get("mode") == "single_cell" and not final.get("hook"):
        missing.append("hook")
    if missing:
        hint = {"input": "--input", "reference_fasta": "--reference"}
        raise ParamsError("not set: " + ", ".join(f"{k} ({hint[k]})" if k in hint else f"{k} (--set {k}=...)" for k in missing))
    return text


def dump(value):
    """A value as one line of YAML."""
    return yaml.safe_dump(value, default_flow_style=True, width=1000).strip().removesuffix("\n...").removesuffix("...").strip()
