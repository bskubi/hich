"""hich edit (with a hook) and hich tag (without one): what they write, and that both stop when
their input is not grouped by read name (aligner output is not collated)."""

import json
import subprocess
import sys

import pysam
import pytest

HOOK = '''
def edit(records, ctx):
    for r in records:
        r.set_tag("CB", "lib1:cellA")
        yield r
'''


def write_bam(path, names):
    header = {"HD": {"VN": "1.6", "SO": "unsorted"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for name in names:
            r = pysam.AlignedSegment()
            r.query_name, r.flag, r.query_sequence = name, 4, "ACGT"
            r.query_qualities = pysam.qualitystring_to_array("IIII")
            out.write(r)


def label(tmp_path, names, command):
    bam = tmp_path / "in.bam"
    write_bam(bam, names)
    (tmp_path / "row.json").write_text(json.dumps({"library": "lib1"}))
    (tmp_path / "hook.py").write_text(HOOK)
    extra = ["--hook", str(tmp_path / "hook.py")] if command == "edit" else []
    return subprocess.run([sys.executable, "-m", "hich", command, *extra,
                           "--row", str(tmp_path / "row.json"), "--path", "in.bam",
                           "--read-suffix", ":f3", "--stats", str(tmp_path / "stats.tsv"),
                           str(bam), str(tmp_path / "out.bam")],
                          capture_output=True, text=True)


@pytest.mark.parametrize("command", ["edit", "tag"])
def test_grouped_input_passes(tmp_path, command):
    assert label(tmp_path, ["a", "a", "b", "c", "c"], command).returncode == 0


@pytest.mark.parametrize("command", ["edit", "tag"])
def test_a_name_that_comes_back_stops_the_run(tmp_path, command):
    out = label(tmp_path, ["a", "b", "a"], command)
    assert out.returncode != 0
    assert "read a in in.bam appears again after other reads" in out.stderr


def test_tag_writes_the_library_and_the_suffix(tmp_path):
    assert label(tmp_path, ["a", "a", "b"], "tag").returncode == 0
    with pysam.AlignmentFile(str(tmp_path / "out.bam"), check_sq=False) as f:
        records = [(r.query_name, r.get_tag("CB")) for r in f]
        programs = [pg["PN"] for pg in f.header.to_dict()["PG"]]
    assert records == [("a:f3", "lib1"), ("a:f3", "lib1"), ("b:f3", "lib1")]
    assert "hich tag" in programs
    counts = dict(l.split("\t")[1:] for l in (tmp_path / "stats.tsv").read_text().split("\n")[1:] if l)
    assert counts == {"records_in": "3", "records_out": "3", "templates_out": "2"}


def test_edit_needs_a_hook(tmp_path):
    out = subprocess.run([sys.executable, "-m", "hich", "edit", "--row", "r.json", "--path", "x"],
                         capture_output=True, text=True)
    assert out.returncode != 0 and "--hook" in out.stderr


def test_the_window_forgets_old_names():
    """Only the last `window` finished names are remembered."""
    from hich.edit import grouped
    from hich.hook import Context

    class R:
        def __init__(self, name):
            self.query_name = name

    ctx = Context(path="x", row={})
    names = ["a", "b", "c", "a"]
    assert [r.query_name for r in grouped(map(R, names), ctx, window=1)] == names
    with pytest.raises(SystemExit):
        list(grouped(map(R, names), ctx, window=3))


def run_hook(tmp_path, hook, records, row=None):
    """Run `hich edit` with a hook file's text over records [(name, {tag: value})]; return
    [(name, CB)] written, and the stderr."""
    header = {"HD": {"VN": "1.6", "SO": "unsorted"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
    bam = tmp_path / "MS8A_MP.Z0001.bam"
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        for name, tags in records:
            r = pysam.AlignedSegment()
            r.query_name, r.flag, r.query_sequence = name, 4, "ACGT"
            r.query_qualities = pysam.qualitystring_to_array("IIII")
            r.set_tags(list(tags.items()))
            out.write(r)
    (tmp_path / "row.json").write_text(json.dumps(row or {"library": "lib1"}))
    hook_path = tmp_path / "hook.py"
    hook_path.write_text(hook)
    out = subprocess.run([sys.executable, "-m", "hich", "edit", "--hook", str(hook_path),
                          "--row", str(tmp_path / "row.json"), "--path", str(bam),
                          "--stats", str(tmp_path / "stats.tsv"), str(bam), str(tmp_path / "out.bam")],
                         capture_output=True, text=True)
    if out.returncode:
        return None, out.stderr
    with pysam.AlignmentFile(str(tmp_path / "out.bam"), check_sq=False) as f:
        return [(r.query_name, r.get_tag("CB")) for r in f], out.stderr


def test_a_barcode_hook_sets_every_record_of_a_read(tmp_path):
    hook = 'def barcode(read):\n    return f"{read.tag(\'ba\')}_{read.tag(\'bb\')}"\n'
    records = [("r1", {"ba": "AAC", "bb": "GGT"}), ("r1", {"ba": "AAC"}), ("r2", {"ba": "TTT", "bb": "CCC"})]
    got, _ = run_hook(tmp_path, hook, records)
    assert got == [("r1", "lib1:AAC_GGT"), ("r1", "lib1:AAC_GGT"), ("r2", "lib1:TTT_CCC")]


def test_a_barcode_hook_drops_a_read_on_none(tmp_path):
    hook = 'def barcode(read):\n    return read.tag("CB")\n'
    got, _ = run_hook(tmp_path, hook, [("r1", {"CB": "x"}), ("r2", {})])
    assert got == [("r1", "lib1:x")]
    assert "reads_dropped\t1" in (tmp_path / "stats.tsv").read_text()


@pytest.mark.parametrize("builtin,name,tags,want", [
    ("barcode_from_read_name.py", "Z0001-ACGTTGCTCC-ATCTGCCA:1", {}, "lib1:Z0001-ACGTTGCTCC-ATCTGCCA"),
    ("barcode_from_file.py", "r1", {}, "lib1:MS8A_MP"),
    ("barcode_from_tag.py", "r1", {"CB": "AAAC"}, "AAAC"),            # written unchanged
])
def test_built_in_hooks(tmp_path, builtin, name, tags, want):
    from pathlib import Path
    hook = (Path(__file__).resolve().parents[1] / "hooks" / builtin).read_text()
    got, err = run_hook(tmp_path, hook, [(name, tags)])
    assert got == [(name, want)], err


def test_a_hook_needs_barcode_or_edit(tmp_path):
    got, err = run_hook(tmp_path, "x = 1\n", [("r1", {})])
    assert got is None and "must define barcode(read), or edit(records, ctx)" in err
