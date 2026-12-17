#!/bin/sh
# hich quick start: a single-cell Hi-C + methylation run (snm3C-seq-like, CtoT, PBAT-like
# read orientation) on a small simulated genome, from nothing but the FASTA and the reads.
#
#   examples/quickstart/run.sh [OUT_DIR]          (default: ./hich-quickstart)
#
# Run it from an environment with hich's tools on the PATH (docs/development.md). It
# simulates a 950 kb genome and four cells' reads (three real cells and one near-empty
# barcode), writes a sample sheet and a params file, and runs hich. hich then:
#   - builds the FASTA index, contig sizes, bwa-mem3's methylation index and the alnbase index, since the
#     params file gives only the FASTA, and keeps them in the reference cache (here
#     reference-cache/, normally ~/.hich/references), where later runs find them;
#   - detects that read 1 is the GA read and read 2 the CT read, since the params file does
#     not declare the conversion (qc/*.conversion_check.tsv);
#   - keeps the barcodes with at least 10,000 non-duplicate read pairs as cells, the default
#     cells_min_reads, which drops the near-empty one (qc/cells.tsv).
# A second run of the same command reuses everything (-resume).
set -e

here=$(cd "$(dirname "$0")" && pwd)
hich=$(cd "$here/../.." && pwd)
out=${1:-$PWD/hich-quickstart}
mkdir -p "$out"
cd "$out"

# A random three-contig genome, and reads from it. The simulator is hich's own test simulator.
if [ ! -f ref/ref.fa ]; then
    python "$hich/tests/sim/simulate.py" reference ref
fi
if [ ! -f reads/lib1_L1_R2.fastq.gz ]; then
    echo "Simulating reads (about a minute)..."
    python "$hich/tests/sim/simulate.py" reads ref/ref.fa reads \
        --hic --chemistry CtoT --orientation pbat --cell-molecules 13000,13000,13000,1500
    rm -f reads/truth_*.tsv   # the simulator's answers, used by hich's tests only
fi

# One input file per row, written by hich samplesheet. The pattern says how the file names
# (lib1_L1_R1.fastq.gz) give the library, the lane (a column) and which read is which, so
# R1 and R2 pair up. The cell barcode is the read name's prefix (cell0:..., cell1:...),
# which the built-in read_name hook puts in the CB tag.
hich samplesheet reads --pattern '{library}_L{lane}_R{read}.fastq.gz' -o samples.tsv --force

# Only what has no default. The reference is the FASTA alone; the endedness (paired) comes from
# the sample sheet; the conversion is left out, so hich detects which read is CT and which GA.
cat > params.yaml <<YAML
input: samples.tsv
assay: hic_methylation
mode: single_cell
reference_fasta: ref/ref.fa
conversion_chemistry: CtoT
hook: read_name

# Coarser single-cell matrices than the default, for a 1 Mb genome.
scool_resolutions: [100000, 500000]

# The quick start's own reference cache, so that it leaves nothing in your home directory.
reference_cache: reference-cache
YAML

# -profile small caps every task at 2 CPUs and 4 GB, for a laptop and small data.
nextflow run "$hich" -params-file params.yaml -profile small -resume

echo
echo "Done. Results are in $out/results:"
echo "  qc/run_settings.json         every setting, and what hich found or detected"
echo "  qc/summary.tsv               per barcode: reads, contacts, methylation calls"
echo "  qc/cells.tsv                 the barcodes kept as cells"
echo "  qc/*.conversion_check.tsv    the conversion each read showed"
echo "  matrices/run.*.scool         contacts per cell, per resolution"
echo "  methylation/run.h5           methylation calls per cell (Amethyst)"
echo "  ../reference-cache/          the reference files hich built, for later runs"
