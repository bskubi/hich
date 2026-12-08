"""The version in nextflow.config's manifest, which final files record, is hich's own."""

import re
from pathlib import Path

import hich


def test_the_pipeline_and_the_package_have_one_version():
    config = (Path(__file__).resolve().parents[1] / "nextflow.config").read_text()
    assert re.search(r"version = '([^']+)'", config).group(1) == hich.__version__
