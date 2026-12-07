# minibwa for hich

Bioconda's minibwa 0.7 recipe (`bioconda-recipes/recipes/minibwa`), unchanged except:

- The source is commit `18bd00a` (r429), 8 commits after v0.7. hich needs the fixes in
  them: the exit code was always 0, even on error (so a failed alignment looked like a
  finished one); the `sr` preset set `--adap=yes` by mistake (r424); mismatches were
  miscounted (r427).
- The build string starts with `r429_`, so the build can be pinned:
  `omictools::minibwa=0.7=*r429*`. `minibwa version` prints `0.7-r429-dirty`.

Build with conda-forge's pinning file (`-m`), as bioconda does, then upload:

```
mamba activate condabuild
conda build -m "$CONDA_PREFIX/conda_build_config.yaml" -c conda-forge -c bioconda packaging/conda/minibwa
anaconda upload --user omictools <conda-bld>/linux-64/minibwa-0.7-r429_*.conda
```

When a minibwa release includes these fixes and reaches bioconda, drop this recipe and
install bioconda's.
