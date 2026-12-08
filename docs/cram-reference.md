# Use CRAMs without their FASTA

Use this page when your input is CRAM and you do not have the FASTA it was written with.
`hich cram-reference` rebuilds that FASTA, which you then give the run as `reference_fasta`.
Skip this page if you have the FASTA, or if your CRAMs store their sequences (`no_ref`) or
embed their reference (`embed_ref`).

## Rebuild the FASTA

```
hich cram-reference samples.tsv -o genome.fa
```

Then set `reference_fasta: genome.fa` in the params file.

CRAM headers usually record each contig's checksum (`@SQ M5`), the MD5 of its sequence.
`hich cram-reference` reads the headers of the sample sheet's CRAMs (and BAMs). It then
fetches each contig by checksum, checks it against the checksum, and writes the FASTA, contigs
in header order, with its `.fai`.

By default it fetches from the EBI's CRAM reference registry
(`https://www.ebi.ac.uk/ena/cram/md5/%s`). That needs internet, and about 3 GB for a human
genome.

## Options

```
hich cram-reference samples.tsv -o genome.fa [--source TEMPLATE ...] [--cache DIR]
```

- `--source` gives other places to look, tried in order. Each is a URL or path in which `%s`
  is the checksum and `%2s` its next two characters, as in htslib's `REF_PATH`. An example is
  a site's local store, `/data/refs/%2s/%2s/%s`.
- `--cache DIR` keeps fetched sequences for good, in htslib's `REF_CACHE` layout.

## When it stops

- **A contig without a checksum, or files that disagree.** It stops unless every CRAM contig
  has a checksum and every contig has one length and checksum across the files. Files written
  against different references cannot share a run.
- **Contigs the registry does not hold.** Custom contigs, spike-ins such as lambda or pUC19,
  and patched or masked sequences stop it. It lists them and writes nothing. What it fetched is
  kept in `<output>.download/`, so a second try only fetches the rest.

## Details

- The FASTA is upper case. The checksums are of the upper-case sequence, so soft-masking is
  not recoverable.
- How the run decodes CRAMs is in the [settings reference](config.md#sample-sheet).
