#!/bin/bash
set -euo pipefail

${PYTHON} -m pip install . --no-deps --no-build-isolation -vv

# The pipeline, which `hich run` runs; tests/sim is the quick start's read simulator.
dest="${PREFIX}/share/hich"
mkdir -p "${dest}/tests"
cp -r main.nf nextflow.config nextflow_schema.json modules workflows lib bin sql assets hooks examples LICENSE README.md "${dest}/"
cp -r tests/sim "${dest}/tests/"
