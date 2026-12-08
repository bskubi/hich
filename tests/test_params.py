"""Tests of `hich params` (src/hich/params.py).

    python -m pytest tests/test_params.py
"""

import pytest
import yaml

from hich.params import ParamsError, params_text


@pytest.fixture
def files(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    for name in ("samples.tsv", "genome.fa", "blacklist.bed"):
        (tmp_path / name).touch()
    return tmp_path


def text(example=None, **settings):
    base = {"input": "samples.tsv", "reference_fasta": "genome.fa"}
    return params_text(example, {**base, **settings})


def test_example_with_settings(files):
    t = text("snm3c-seq", hook="file", pseudobulk=False, cells_min_reads=1)
    p = yaml.safe_load(t)
    assert p["input"] == str(files / "samples.tsv") and p["reference_fasta"] == str(files / "genome.fa")
    assert (p["hook"], p["pseudobulk"], p["cells_min_reads"], p["assay"]) == ("file", False, 1, "hic_methylation")
    assert "# Each input file is one cell" in t                      # the example's comments are kept


def test_commented_setting_replaced_in_place_and_unset(files):
    t = text("bulk-hic", mask="blacklist.bed", contacts_enzymes=None)
    lines = t.splitlines()
    assert any(l.startswith(f"mask: {files / 'blacklist.bed'}") and "# regions removed" in l for l in lines)
    assert "# contacts_enzymes: [DpnII]" in lines and "contacts_enzymes" not in yaml.safe_load(t)


def test_without_an_example(files):
    p = yaml.safe_load(text(assay="hic", mode="bulk"))
    assert p == {"input": str(files / "samples.tsv"), "reference_fasta": str(files / "genome.fa"),
                 "assay": "hic", "mode": "bulk"}


@pytest.mark.parametrize("settings,message", [
    ({"hok": "file"}, "did you mean hook"),
    ({"assay": "hic+methylation"}, "choose from hic, methylation, hic_methylation"),
    ({"cells_min_reads": "lots"}, "must be a whole number"),
    ({"contacts_enzymes": "DpnII"}, "must be a list"),
    ({"mcool_resolutions": [0]}, "must be at least 1"),
    ({"mask": "missing.bed"}, "missing.bed does not exist"),
])
def test_checked_against_the_schema(files, settings, message):
    with pytest.raises(ParamsError, match=message):
        text("bulk-hic", **settings)


def test_required_settings(files):
    with pytest.raises(ParamsError, match=r"not set: assay .*mode"):
        text()
    with pytest.raises(ParamsError, match="conversion_chemistry"):
        text(assay="methylation", mode="bulk")
    with pytest.raises(ParamsError, match="hook"):
        text(assay="hic", mode="single_cell")
    with pytest.raises(ParamsError, match="set it with --reference"):
        params_text("bulk-hic", {"input": "samples.tsv"})


def test_every_example_is_valid_once_its_files_are_given(files):
    from hich.params import examples
    assert examples()
    for example in examples():
        text(example)
