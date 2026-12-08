# hich

hich's conda package: the `hich` command, the pipeline (in `share/hich`, which `hich run`
runs) and, as dependencies, every tool a run calls, at the versions hich is tested with.
`noarch: python`, so one package serves every platform its dependencies are built for.

```
mamba create -n hich -c bskubi -c conda-forge -c bioconda hich
```

The recipe builds this repository at the release tag `v<version>` (the version in
`src/hich/__init__.py`), from what is committed there, not from the working tree.

## Release

1. Raise `__version__` in `src/hich/__init__.py`, and the same version in `nextflow.config`
   (`manifest.version`) and `meta.yaml`; reset
   `build: number` to 0. When hictk, minibwa, alnbase or alnbase-agg change, update their
   pins under `run`.
2. Commit, tag (`git tag v0.2.0`) and push the tag.
3. Build and upload:

```
mamba activate condabuild
conda build -c bskubi -c conda-forge -c bioconda packaging/conda/hich
anaconda upload --user bskubi <conda-bld>/noarch/hich-*.conda
```
