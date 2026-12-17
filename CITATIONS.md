# Citations

If you use hich, please also cite the tools it runs.

- **Nextflow**: Di Tommaso P, et al. Nextflow enables reproducible computational workflows.
  *Nature Biotechnology* 35, 316–319 (2017).
- **bwa-mem3** (alignment): Fulcrum Genomics. https://github.com/fg-labs/bwa-mem3. It is
  derived from bwa-mem2: Vasimuddin M, Misra S, Li H, Aluru S. Efficient architecture-aware
  acceleration of BWA-MEM for multicore systems. *IEEE IPDPS* (2019).
- **minibwa** (alignment with `aligner: minibwa`): Li H, Homer N. Fast genomic read alignment
  with minibwa. arXiv:2606.15357 (2026). https://github.com/lh3/minibwa
- **SAMtools / HTSlib** (grouping, sorting, duplicate marking): Danecek P, et al. Twelve years
  of SAMtools and BCFtools. *GigaScience* 10, giab008 (2021).
- **alnbase and alnbase-agg** (methylation calling, mate overlap, alignment ends, contacts,
  aggregation): https://github.com/bskubi/alnbase
- **DuckDB** (filters, QC and aggregation SQL): Raasveldt M, Mühleisen H. DuckDB: an embeddable
  analytical database. *SIGMOD* (2019).
- **hictk** (`.cool`, `.mcool`, `.hic`, balancing): Rossini R, Paulsen J. hictk: blazing fast
  toolkit to work with .hic and .cool files. *Bioinformatics* 40, btae408 (2024).
- **cooler** (restriction digests): Abdennur N, Mirny LA. Cooler: scalable storage for Hi-C
  data and other genomically labeled arrays. *Bioinformatics* 36, 311–316 (2020). It finds
  restriction sites with **Biopython**: Cock PJA, et al. *Bioinformatics* 25, 1422–1423 (2009).
- **pysam** (hich's Python tools): https://github.com/pysam-developers/pysam
- **seqtk** (reverse-complementing single-end GA reads): https://github.com/lh3/seqtk
- **Amethyst** (the single-cell methylation H5 format hich writes): https://github.com/lrylaarsdam/amethyst
