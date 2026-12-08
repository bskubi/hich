#!/usr/bin/env python3
"""Records in each final file how it was made: the hich version and the settings it used.

    record_settings.py SETTINGS_JSON FILE...

SETTINGS_JSON is a file holding the record (lib/RunSettings.groovy, provenance). Where it goes:

- .mcool and .scool: cooler's `metadata` attribute (a JSON object) of every cooler in the
  file, each resolution or cell, under the key `hich`; `cooler info` shows it. The .scool's
  root attributes get it too.
- .h5 (Amethyst): the root attribute `hich`.
- .bedGraph: a first line `#hich <JSON>`, which bedGraphToBigWig, bedtools and IGV skip.
"""

import json
import os
import sys


def add_to_metadata(attrs, record):
    current = json.loads(attrs.get("metadata", "{}") or "{}")
    current["hich"] = record
    attrs["metadata"] = json.dumps(current)


def record_in(path, record):
    if path.endswith((".mcool", ".scool")):
        import h5py
        with h5py.File(path, "r+") as f:
            groups = f["resolutions"].values() if "resolutions" in f else [f, *f["cells"].values()]
            for g in groups:
                add_to_metadata(g.attrs, record)
    elif path.endswith(".h5"):
        import h5py
        with h5py.File(path, "r+") as f:
            f.attrs["hich"] = json.dumps(record)
    elif path.endswith(".bedGraph"):
        partial = path + ".partial"
        with open(path) as src, open(partial, "w") as dst:
            dst.write("#hich " + json.dumps(record) + "\n")
            for line in src:
                dst.write(line)
        os.replace(partial, path)
    else:
        sys.exit(f"record_settings.py: no place to record settings in {path}")


def main():
    with open(sys.argv[1]) as f:
        record = json.load(f)
    for path in sys.argv[2:]:
        record_in(path, record)


if __name__ == "__main__":
    main()
