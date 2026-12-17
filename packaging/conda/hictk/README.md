# hictk for hich

Bioconda's hictk 2.2.0 recipe (`bioconda-recipes/recipes/hictk`), unchanged except:

- HDF5 is held below 2.0 (`hdf5 >=1.14,<2` in the build env, `hdf5 <2` at run time):
  HighFive 3's CMake files look for an `HDF5::HDF5` target that HDF5 2.x does not define.
- The host libraries are unversioned, so conda-forge's pinning file sets their versions.
  libdeflate is the exception, held at 1.25: bioconda's htslib 1.25, which samtools and
  bwa-mem3 0.19 need, is built against 1.25, and conda-forge's pinning has moved to 1.26.
  Build 0 was built against 1.26 and cannot be installed with bwa-mem3. Drop the pin when
  bioconda's htslib is rebuilt.

- `hictk-hic-io-perf.patch`: removes two quadratic costs in `.hic` I/O. The writer rewrote
  every matrix's metadata and the master index after each matrix; the reader scanned the
  master index for every contig-pair lookup. `hictk convert` of a 1M-pair, 11-resolution
  `.mcool`: 412 s stock, 26 s patched, with the same output.
- No telemetry: built with `-DHICTK_ENABLE_TELEMETRY=OFF`, so it sends no usage data and does
  not depend on opentelemetry-cpp. `hictk-build-without-telemetry.patch` lets the build
  metadata leave opentelemetry-cpp out.
- The version suffix is `hich` (`hictk --version` prints `hictk-v2.2.0-hich`), and the build
  string starts with `hich_`, so the build can be pinned: `bskubi::hictk=2.2.0=*hich*`.

Build with conda-forge's pinning file (`-m`), as bioconda does: without it the package is
built against the newest library versions and cannot share an environment with packages
built to the pinning (pyarrow, for one). Build and upload:

```
mamba create -n condabuild -c conda-forge conda-build conda-forge-pinning anaconda-client
conda build -m "$CONDA_PREFIX/conda_build_config.yaml" -c conda-forge -c bioconda packaging/conda/hictk
anaconda upload --user bskubi <conda-bld>/linux-64/hictk-2.2.0-hich_*.conda
```

On a new hictk release: rebase the patch onto it, update `version` and `sha256` in
`meta.yaml`, and reset `build: number` to 0. Rebuild with the number raised when
conda-forge's libraries move on.
