# Introduction

Within the cell nucleus, tightly regulated epigenetic processes physically organize and chemically modify chromatin. The large-scale 3D folding, or conformation, of chromatin, allows linearly distal regulatory noncoding elements, such as enhancers and promoters, to come to close contact, even skipping intervening genes. The addition of a methyl group to cytosine bases, particularly in a CG context, directly modifies the affinity of transcription factors and histones for DNA. Together, chromatin conformation and DNA methylation are profoundly involved in core cellular processes, including transcription and DNA repair. Separately and jointly, these epigenetic factors are receiving increasing scientific attention in a wide range of biological contexts, including development, disease, and evolution. Furthermore, both chromatin conformation and DNA methylation have shown clinical promise both as diagnostic readouts and therapeutic targets.

A wide range of DNA sequencing-based technologies have been developed to probe chromatin conformation and DNA methylation, separately or jointly, and in bulk or single cell formats. Chromatin conformation is probed by the "Hi-C" family of assays, which crosslink, fragment and religate the genome within intact nuclei or cells based on 3D proximity. The count of reads aligned to each pair of loci measures their proximity. DNA methylation is measured by assays that use bisulfite or enzymatic means to deaminate unmethylated cytosines to produce thymine. C-T mismatches with respect to a reference genome identify unmethylated cytosines, while C-C matches identify methylated cytosines. Single cell formats enable assigning each read to its cell of origin, while joint assays combine Hi-C with cytosine conversion to simultaneously profile conformation and DNA methylation.

Technological maturation and decreased sequencing costs are enabling experiments that probe chromatin conformation and DNA methylation with increasing resolution and detail. This has created substantial computational challenges to process the resulting data into an analytically tractable format. Existing pipelines have high computational resource requirements, struggle with experiments with multiple conditions and replicates, have limited quality control (QC) capabilities, and produce formats incompatible with mainstream visualization and analysis software. Furthermore, no single pipeline accommodates the full range of chromatin conformation and DNA methylation assays, ranging from unimodal bulk formats to single cell coassays. These computational barriers limit the ability of scientists to apply novel technologies to probe chromatin conformation and DNA methylation.

To overcome this barrier, we developed Hich, a flexible pipeline to profile chromatin conformation and DNA methylation. Hich accepts unimodal and coassay data, from bulk and single-cell formats. To accommodate a range of experimental designs, data formats, and analytic requirements, the Hich engine is specifically designed for customizeable data extraction, storage schema, and QC statistics. To expand the QC capabilities of Hich, we also incorporated an improved version of the standard Hi-C reproducibility too, HiCRep, improving its performance, accuracy on sparse datasets, and expanding it from a one-vs-one to a many-vs-many format, enabling comparisons across many conditions and replicates. Furthermore, Hich uniquely exploits TileDB, a spatial data engine, to write outputs at bp-resolution a single, highly compressed array for rapid and flexible spatial queries. Hich exports data selections from TileDB to standard bioinformatics formats, including contact matrices and Amethyst H5 files, for integration with established downstream visualization and analysis tools. We anticipate that Hich will become a standard pipeline for processing data from sequencing-based chromatin conformation and DNA methylation technologies.

# Results

A large number of previous pipelines process Hi-C data, but primarily target bulk applications and have high runtime, memory, and disk space requirements. To demonstrate Hich's superior performance, we chose three prominent pipelines, HiC-Pro, Juicer, and TADbit, and compared their performance in processing a single public bulk Hi-C sample from raw reads to a standard contact matrix. In order to investigate how the performance characteristics scaled with an increasing dataset size, we downsampled the input dataset to a range of sizes from 30 million to 381 million reads. Hich was substantially more performant than these pipelines at all sizes and showed a more favorable scaling trend, while achieving equal or superior QC statistics and a similar contact matrix result to the existing options, demonstrating that it produces consistent scientific results for bulk Hi-C.

To demonstrate the utility of Hich's TileDB-backed storage engine for DNA methylation processing, 

To demonstrate Hich's advanced capabilities, we reprocessed approximately 1,000 cells (1 billion reads) from a recent single cell methyl-Hi-C (snm3C-seq) mouse brain atlas. We used Hich's customization capabilities to produce a single cell data schema, configured the DNA methylation engine to extract CH methylation due to its importance in neurons, and simultaneously extracted bp-resolution DNA methylation and chromatin conformation. By leveraging Hich's TileDB-backed bp-resolution storage engine, we were able to immediately extract and aggregate chromatin conformation and DNA methylation over a large number of transcription factor binding sites.



## Figure 1. Hich Pipeline Schematic.

## Figure 2. Hich Performance Comparison.

## Figure 3. HiCRep

## Figure 4. Single Sell Methyl-Hi-C.

# Discussion



# Methods