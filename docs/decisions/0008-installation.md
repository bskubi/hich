# 0008. Installation and distribution

Status: Proposed
Date: 2026-11-18

## Context

A run needs Nextflow >= 26.10 (Java >= 17) and about fifteen tools on the PATH. Most are
on bioconda or conda-forge. Five are not, or not in the form hich needs:

- minibwa: bioconda has 0.7; hich needs the fixes after it (tested at r429). Settled
  2026-12-07: bioconda's recipe at commit `18bd00a` (r429), published as
  `bskubi::minibwa=0.7=*r429*` (`packaging/conda/minibwa/`). Since 2026-12-16 the default
  aligner is bwa-mem3 0.19 ([0009](0009-bwa-mem3.md)), installed from bioconda as it is;
  minibwa stays for `aligner: minibwa`.
- hictk: bioconda has stock 2.2.0; hich uses a build with two `.hic` I/O fixes (stock
  `convert` is about 17-30x slower; `hich_planning/hictk/`). Settled 2026-11-30: built
  from bioconda's recipe plus the patch, without telemetry, and published as
  `bskubi::hictk=2.2.0=*hich*` (`packaging/conda/hictk/`). It prints `hictk-v2.2.0-hich`,
  which the tool check can look for.
- alnbase (Rust) and alnbase-agg (Python): settled 2026-12-07, published as
  `bskubi::alnbase` and `bskubi::alnbase-agg` (0.1.35 and 0.8.2), built from release
  tags (`v<version>`, `agg-v<version>`) by the recipes in the alnbase repository
  (`packaging/conda/`). Bioconda later, once their versions settle.
- hich itself: settled 2026-12-07, `bskubi::hich` (`packaging/conda/hich/`) holds the
  `hich` command and the pipeline (`share/hich`, run by `hich run`), and depends on every
  tool above, pinned, so `mamba create -n hich -c bskubi -c conda-forge -c bioconda hich`
  installs a whole run.
- Channel: since 2026-12-08 all five are on the `bskubi` channel (the user's own
  anaconda.org account). They were first published to an `omictools` organization, which
  was easily confused with an unrelated, defunct one of the same name.

Today a missing or wrong tool shows only as a failure deep in a run.

## Decision

- **alnbase and alnbase-agg will be public** on github.com/bskubi/alnbase, so they can be
  packaged and built into public images.
- **Linux first.** Users run on Linux. An arm64 (Apple silicon) build is made when someone
  asks for it.
- **Apptainer is the main container runtime.** The Adey lab nodes have it (or it can be
  installed with mamba), as most HPC clusters do. Docker and Podman get profiles too.
- **Images live on Docker Hub or the GitHub container registry** (ghcr.io); which one is
  still open. Earlier hich images were on Docker Hub.
- Proposed plan, to be settled:
  1. One image per hich release, built from a Dockerfile: a pinned conda environment, plus
     minibwa (pinned commit), patched hictk and alnbase built from source, alnbase-agg and
     hich installed with pip. Profiles `apptainer`, `docker`, `podman`, `conda`, and a
     `test` profile running the quick start.
  2. A first task that checks each tool's version (and that hictk is the patched build),
     stopping with a clear message.
  3. hich on PyPI, for `hich samplesheet` and `hich cram-reference` outside a run.
  4. Upstream: the hictk fixes; a minibwa release with the post-0.7 fixes and a bioconda
     bump; bioconda recipes for alnbase, alnbase-agg and hich. Then the `conda` profile is
     complete and the Dockerfile could give way to images built from conda packages (Wave).
  5. CI: each release tag builds the image and runs the `test` profile in it.

## Consequences

- To be filled in when the plan is settled.

## To verify

- The registry, and the organisation or account images are published under.
- Whether the lab's clusters allow pulling from Docker Hub and ghcr.io (some HPC sites
  block or rate-limit them).
