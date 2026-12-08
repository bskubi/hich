# Example params files

Starting points for common library types. Copy one, set `input` and `reference_fasta`, and
check every commented line against your protocol: hich never infers settings from a
protocol's name, so these are suggestions, not presets. The [settings reference](../../docs/config.md) explains every setting.

| File | Library |
|---|---|
| `bulk-hic.yaml` | bulk in situ Hi-C with a restriction digest |
| `micro-c.yaml` | bulk Micro-C (no restriction sites) |
| `bulk-methylation.yaml` | bulk WGBS or EM-seq |
| `bulk-taps.yaml` | bulk TAPS |
| `snm3c-seq.yaml` | single-cell Hi-C and methylation, one FASTQ pair per cell (plate-based) |

Run with `nextflow run hich -params-file <file> -resume`; add `-profile small` on a laptop.
