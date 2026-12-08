# Choose thresholds from the QC tables

Use this guide when a setting should depend on your run's own data. The common case is the
cell threshold of a first single-cell run of a new protocol. It also covers changing any
filter value after a run. Skip it if the defaults suit your data.

hich never sets thresholds from your data itself. Instead, you stop the run after QC, read
the QC tables, set the thresholds, and resume. A run cannot wait for input mid-way, so
stopping and resuming is how it pauses, as in any Nextflow pipeline.

## 1. Stop after QC

Add this line to the params file:

```yaml
stop_after_qc: true
```

Then run as usual:

```
hich run -params-file params.yaml -resume
```

The run aligns, calls, extracts contacts and writes every QC table, combined across
partitions. It then stops before any final file: `.mcool`, `.hic`, `.scool`, bedGraph or
Amethyst H5.

## 2. Read the QC tables

For the cell threshold, read `qc/summary.tsv`. It lists every barcode with its non-duplicate
mapped read pairs (`nondup_mapped`), contacts, CG calls and CH level, all measured before any
filter. Look for where the cells separate from the background. The default
`cells_min_reads` is 10,000, a starting point. Sensible values differ by protocol and depth.

Each filter has a table that shows the distribution it acts on:

| Setting | Table |
|---|---|
| `cells_min_reads` and the other `cells_` thresholds | `qc/summary.tsv` |
| `methylation_trim_*` | `qc/mbias.tsv` |
| `methylation_max_ch_fraction` | `qc/conversion.tsv` |
| `contacts_cis_min_distance_*` | `qc/contact_distance.tsv` |
| `methylation_fill_in` | `qc/meth_cut_distance.tsv` |

[QC tables](outputs.md#qc-tables) describes every table.

## 3. Set the thresholds and resume

Edit the params file. Remove `stop_after_qc: true` and set the values you chose:

```yaml
cells_min_reads: 5000                  # an example; use the value you chose
```

Run the same command again:

```
hich run -params-file params.yaml -resume
```

Nextflow reruns only the tasks whose inputs changed. So changing the cell threshold or a
filter value reruns only the final-output steps.

## Details

- **Why only the final steps rerun.** Each setting is passed only to the processes that use
  it. Alignment never sees a filter value, and calling never sees the cell threshold.
- **Keep the work directory.** `-resume` needs the run's Nextflow work directory. Once it is
  cleaned up, a rerun starts over, so keep it until the settings are final.
- **Re-filtering later.** The stored pairs and hits tables (`pairs/`, `hits/`) let you change
  filters and rebuild the outputs without re-calling. See [Outputs](outputs.md).
- **The stop point in the settings reference.** See [Stopping and
  resuming](config.md#stopping-and-resuming).
