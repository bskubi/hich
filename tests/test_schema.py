"""nextflow_schema.json describes main.nf's params block: the same parameters, types, defaults
and required ones. The params block is the source; the schema adds allowed values and ranges.
The test datasets' params use only parameters and values the schema allows."""

import json
import re
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
TYPES = {"Path": ("string",), "String": ("string",), "Integer": ("integer",), "Float": ("number",),
         "Boolean": ("boolean",), "List<String>": ("array", "string"), "List<Integer>": ("array", "integer")}


def params_block():
    """name -> (type, optional, default) from main.nf's params block."""
    block = re.search(r"^params \{\n(.*?)^\}", (ROOT / "main.nf").read_text(), re.S | re.M).group(1)
    out = {}
    for name, typ, opt, default in re.findall(r"^    (\w+): ([\w<>]+)(\?)?(?: = (.+))?$", block, re.M):
        out[name] = (typ, bool(opt), json.loads(default.replace("'", '"')) if default else None)
    return out


def schema_properties():
    schema = json.loads((ROOT / "nextflow_schema.json").read_text())
    props, required = {}, set()
    for group in schema["$defs"].values():
        props.update(group["properties"])
        required.update(group.get("required", []))
    assert [r["$ref"].split("/")[-1] for r in schema["allOf"]] == list(schema["$defs"])
    return props, required


def test_the_schema_matches_the_params_block():
    params, (props, required) = params_block(), schema_properties()
    assert set(props) == set(params)
    for name, (typ, optional, default) in params.items():
        p = props[name]
        assert (p["type"], *([p["items"]["type"]] if "items" in p else [])) == TYPES[typ], name
        assert (p.get("format") == "file-path") == (typ == "Path"), name
        # A Boolean without a default is false.
        assert p.get("default") == (False if typ == "Boolean" and default is None else default), name
    assert required == {n for n, (typ, opt, d) in params.items() if not opt and d is None and typ != "Boolean"}


def test_the_test_datasets_use_allowed_values():
    props, _ = schema_properties()
    datasets = yaml.safe_load((ROOT / "tests" / "datasets.yaml").read_text())["datasets"]
    for name, spec in datasets.items():
        for key, value in spec.get("params", {}).items():
            assert key in props, f"{name}: {key}"
            p = props[key]
            values = value if isinstance(value, list) else [value]
            allowed = p.get("enum") or p.get("items", {}).get("enum")
            if allowed and not name.startswith("neg_"):
                assert set(values) <= set(allowed), f"{name}: {key} = {value}"
