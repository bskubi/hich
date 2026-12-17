# Developing hich

## Environment

One micromamba environment holds everything a run calls. hictk, minibwa, alnbase and
alnbase-agg come from the `bskubi` channel, and bwa-mem3 (0.19) from bioconda. minibwa there
is r429, v0.7 and the fixes after it (`minibwa version` prints `0.7-r429-dirty`; recipe in
`packaging/conda/minibwa/`). hictk is
2.2.0 with hich's `.hic` I/O patch and without telemetry (`hictk --version` prints
`hictk-v2.2.0-hich`; recipe in `packaging/conda/hictk/`). Stock hictk works, but its
`convert` is about 17x slower. The alnbase recipes are in the alnbase repository
(`packaging/conda/`).

```
micromamba create -n hich-dev -c bskubi -c conda-forge -c bioconda python=3.12 \
    pysam python-duckdb h5py numpy pyarrow click pyfaidx seqtk nextflow cooler biopython pytest \
    "samtools>=1.21" "bskubi::hictk=2.2.0=*hich*" bskubi::alnbase \
    bskubi::alnbase-agg "bioconda::bwa-mem3=0.19.*" "bskubi::minibwa=0.7=*r429*" tqdm parse
micromamba run -n hich-dev pip install -e .                   # hich
```

To work on alnbase alongside hich, replace the packaged copies with your checkout:
`pip install -e <alnbase>/python` for alnbase-agg, and a symlink to
`<alnbase build>/release/alnbase` in the environment's `bin/` for alnbase.

Runs use the tools on the `PATH`, so launch Nextflow from inside the environment:

```
micromamba run -n hich-dev nextflow run . -params-file run.yaml
```

## Layout

| Path | What |
|---|---|
| `main.nf` | the pipeline: the typed `params` block (every setting), the entry workflow (the four stages' wiring) and the `output` block (what is published where) |
| `nextflow_schema.json` | the settings as a JSON schema, for launch forms (Seqera Platform) and tools that read one: the params block's names, types and defaults, plus allowed values and ranges. A new or changed setting goes in both; `tests/test_schema.py` checks that they agree |
| `workflows/inputs.nf` | setting and sample-sheet checks the params block cannot express, the declared conversion, the startup summary |
| `workflows/reference.nf` | where each reference file comes from: beside the FASTA, the reference cache, or built |
| `modules/local/types.nf` | record types shared by the workflow and modules (`Sample`, `Partition`, `ReferencePlan`, `Conversion`) |
| `modules/local/<process>/main.nf` | one typed process each, with a record type for the settings it takes; the command is in its `script:` block |
| `modules/local/common.nf` | helpers the modules share (`aggRun`: alnbase-agg with the task's CPUs and memory) |
| `modules/local/reference/main.nf` | the processes that build reference files the run did not find, and copy them into the reference cache |
| `lib/ReferenceCache.groovy` | the reference cache's folder for a FASTA, named after its content |
| `modules/local/run_settings/main.nf`, `lib/RunSettings.groovy` | `qc/run_settings.json`: every setting and what the run resolved (`lib/` because typed code cannot iterate the params) |
| `sql/` | the SQL that alnbase-agg runs: contacts, contact selection, methylation outputs |
| `src/hich/` | `hich edit` and the hook helpers (`hook.py`); `hich tag` (`tag.py`, no hook); the read-grouping check both use (`grouping.py`) and what both write (`output.py`); `hich samplesheet` (`samplesheet.py`); `hich cram-reference` (`cramref.py`); `hich run` (`run.py`), which runs the pipeline installed with hich, or the checkout |
| `assets/` | alnbase query files, and empty stand-ins for optional inputs the SQL reads (`assets/README.md`) |
| `bin/` | small scripts Nextflow puts on each task's `PATH` (`conversion_composition.awk`; `record_settings.py`, which records the settings in each final file) |
| `hooks/` | the built-in record hooks (`read_name`, `tag`, `file`), loaded by name; copy one to write your own |
| `examples/quickstart/` | `run.sh`: a whole single-cell run from a simulated FASTA and reads |
| `examples/params/` | starting params files for common library types |
| `examples/configs/` | `slurm.config` and `slurm-launch.sh`: running on a SLURM cluster |
| `packaging/conda/hictk/` | the conda recipe of hich's hictk build (bioconda's, plus the `.hic` I/O patch, without telemetry), published to the `bskubi` channel |
| `packaging/conda/minibwa/` | the conda recipe of minibwa r429 (bioconda's, at the commit hich uses), published to the `bskubi` channel |
| `packaging/conda/hich/` | hich's conda package: the `hich` command, the pipeline in `share/hich` (run by `hich run`) and every tool as a dependency |
| `tests/` | `run.py` (the test datasets, `--quick` for the quick tier), `check.py` (results against the simulation's truth), `scaling.py` (per-step scaling with CPUs), unit tests |

The first implementation (the TileDB engine, its CLI, old modules, test configurations and
old run outputs) was moved to `~/hich-v1-archive/`, and its real-data test assets (CEMBA
snm3C cells, 4DN bulk Hi-C, hg38 and mm10) to `~/hich_test_data/`, outside the repository.

## Checking code before a run

hich uses Nextflow's static typing, so most mistakes in the Nextflow code (a misspelled
setting or record field, a process called with arguments of the wrong type or in the
wrong order) are found without running anything:

```
micromamba run -n hich-dev nextflow lint .
```

The Nextflow VS Code extension (language version 26.10) runs the same checks as you type,
and shows types, defaults and doc comments on hover. Keep `nextflow lint` free of errors
and warnings; `nextflow run` only warns about type errors.

No setting or record field is a Nextflow `MemoryUnit`: `nextflow run` 26.10.2 to 26.10.6
rejects valid `MemoryUnit` code in its own type check ("MemoryUnit is not compatible with
MemoryUnit"; `nextflow lint` accepts it) and cannot hash a `MemoryUnit` task input for
`-resume`. CPUs and memory live in `nextflow.config`; a script reads them from `task`. Any "Type checking found ... error(s)" line from `nextflow run` is now a
real error.

## Checking a change by hand

`examples/quickstart/run.sh OUT_DIR` runs a whole single-cell co-assay in about a minute:
it simulates a 950 kb genome and four barcodes' reads with `tests/sim/simulate.py`, gives
hich only the FASTA (so every reference file is built) and no conversion (so it is
detected), and keeps the default `cells_min_reads`.

The test datasets are in `tests/datasets.yaml`: `python tests/run.py [NAME ...]` simulates
each one's reads, runs hich and checks the results against the simulator's truth tables
(`tests/check.py`). It clears each run's `results/` first, so an earlier run's outputs
cannot pass for this one's. Each run has its own reference cache (`runs/NAME/reference_cache`),
emptied first, unless the dataset names another run's with `cache_from`. All 45 datasets
take about an hour; `python tests/run.py --quick` runs the quick tier (about a dozen, one per
data type, input kind and filter) for routine changes. Run all of them before a release.

`python -m pytest` runs the unit tests and the examples in docstrings.

`python -m pytest tests/test_samplesheet.py` tests `hich samplesheet` on small FASTQ, BAM
and CRAM files it writes itself: `--pattern` matching and pairing, the missing-library
error, and BAM/CRAM checks against a FASTA.
`python -m pytest tests/test_cramref.py` tests `hich cram-reference` with a local checksum
store in place of the EBI registry (no network).

## Documentation

The documentation website is built from `docs/` with MkDocs. `mkdocs.yml` sets its pages and
navigation, and Read the Docs builds it as `.readthedocs.yaml` says.

```
pip install -r docs/requirements.txt
mkdocs serve                # a live preview at http://127.0.0.1:8000
mkdocs build --strict       # fails on a broken link or anchor
```

Pages kept in `docs/` but not on the site (`features.md`, `planned-analyses.md`, `headway/`,
`archive/`) are listed in `exclude_docs`. Link to them, and to files outside `docs/`, by their
GitHub URL, so the links work on the site too.
