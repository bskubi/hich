"""Tests of `hich cram-reference` (src/hich/cramref.py), on small CRAMs made here, with a
local checksum store standing in for the EBI registry.

    python -m pytest tests/test_cramref.py
"""

import hashlib
import random

import pysam
import pytest

from hich.cramref import CramReferenceError, build as build_reference, expand

CONTIGS = {"chr1": 2000, "chr2": 1500, "spikein": 300}


def md5(seq):
    return hashlib.md5(seq.upper().encode()).hexdigest()


@pytest.fixture
def genome(tmp_path):
    """A FASTA (chr1 soft-masked in part), and a store of its sequences by checksum."""
    rng = random.Random(1)
    seqs = {n: "".join(rng.choice("ACGT") for _ in range(l)) for n, l in CONTIGS.items()}
    seqs["chr1"] = seqs["chr1"][:500] + seqs["chr1"][500:600].lower() + seqs["chr1"][600:]
    fa = tmp_path / "ref" / "ref.fa"
    fa.parent.mkdir()
    fa.write_text("".join(f">{n}\n" + "\n".join(s[i:i + 70] for i in range(0, len(s), 70)) + "\n"
                          for n, s in seqs.items()))
    pysam.faidx(str(fa))
    store = tmp_path / "store"
    for s in seqs.values():
        m = md5(s)
        (store / m[:2]).mkdir(parents=True, exist_ok=True)
        (store / m[:2] / m[2:]).write_text(s.upper())
    return fa, seqs, f"{store}/%2s/%s"


def aligned(path, fa, seqs, cram=True):
    header = {"HD": {"VN": "1.6", "SO": "unsorted"},
              "SQ": [{"SN": n, "LN": len(s)} for n, s in seqs.items()]}
    bam = path.with_suffix(".tmp.bam")
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        for i in range(10):
            r = pysam.AlignedSegment(out.header)
            r.query_name, r.flag, r.reference_id, r.reference_start = f"r{i}", 0, 0, 100 + 10 * i
            r.query_sequence = seqs["chr1"][100 + 10 * i:150 + 10 * i].upper()
            r.query_qualities = pysam.qualitystring_to_array("I" * 50)
            r.cigarstring, r.mapping_quality = "50M", 60
            out.write(r)
    if not cram:
        bam.rename(path)
        return path
    pysam.view("-C", "-T", str(fa), "-o", str(path), str(bam), catch_stdout=False)
    bam.unlink()
    return path


def sheet(tmp_path, rows):
    path = tmp_path / "samples.tsv"
    path.write_text("library\tcram\tbam\n" + "".join(
        f"lib\t{r.get('cram', '')}\t{r.get('bam', '')}\n" for r in rows))
    return path


def build(tmp_path, sheet_path, *sources, cache=None):
    out = tmp_path / "out" / "genome.fa"
    build_reference(sheet_path, out, list(sources), cache)
    return out


def test_expand():
    m = "0123456789abcdef0123456789abcdef"
    assert expand("https://x/md5/%s", m) == f"https://x/md5/{m}"
    assert expand("/refs/%2s/%2s/%s", m) == f"/refs/01/23/{m[4:]}"
    assert expand("/refs", m) == f"/refs/{m}"


def test_builds_the_reference(tmp_path, genome):
    fa, seqs, store = genome
    (tmp_path / "in").mkdir()
    aligned(tmp_path / "in" / "a.cram", fa, seqs)
    aligned(tmp_path / "in" / "b.cram", fa, seqs)
    out = build(tmp_path, sheet(tmp_path, [{"cram": "in/a.cram"}, {"cram": "in/b.cram"}]), store)
    built = pysam.FastaFile(str(out))
    assert list(built.references) == list(CONTIGS)
    for n, s in seqs.items():
        assert built.fetch(n) == s.upper()      # soft-masking is not in the checksums
    assert not (tmp_path / "out" / "genome.fa.download").exists()
    # The CRAMs decode with it.
    with pysam.AlignmentFile(str(tmp_path / "in" / "a.cram"), reference_filename=str(out)) as f:
        assert sum(1 for _ in f) == 10


def test_falls_through_sources_and_checks_checksums(tmp_path, genome):
    fa, seqs, store = genome
    aligned(tmp_path / "a.cram", fa, seqs)
    wrong = tmp_path / "wrong"
    wrong.mkdir()
    for s in seqs.values():
        (wrong / md5(s)).write_text("ACGT" * 10)    # right names, wrong sequences
    out = build(tmp_path, sheet(tmp_path, [{"cram": "a.cram"}]), str(tmp_path / "empty"), str(wrong), store)
    assert pysam.FastaFile(str(out)).fetch("chr2") == seqs["chr2"]


def test_missing_contig_stops_and_writes_nothing(tmp_path, genome):
    fa, seqs, store = genome
    aligned(tmp_path / "a.cram", fa, seqs)
    m = md5(seqs["spikein"])
    (tmp_path / "store" / m[:2] / m[2:]).unlink()
    with pytest.raises(CramReferenceError, match=r"1 of 3 contig sequences.*\n  spikein"):
        build(tmp_path, sheet(tmp_path, [{"cram": "a.cram"}]), store)
    assert not (tmp_path / "out" / "genome.fa").exists()
    # What was fetched is kept, so a second try with the missing one finds the rest cached.
    cached = list((tmp_path / "out" / "genome.fa.download").rglob("*"))
    assert sum(p.is_file() for p in cached) == 2


def test_cache_reused(tmp_path, genome):
    fa, seqs, store = genome
    aligned(tmp_path / "a.cram", fa, seqs)
    s = sheet(tmp_path, [{"cram": "a.cram"}])
    build(tmp_path, s, store, cache=tmp_path / "cache")
    out = build(tmp_path, s, str(tmp_path / "nothing-here"), cache=tmp_path / "cache")
    assert pysam.FastaFile(str(out)).fetch("chr1") == seqs["chr1"].upper()


def test_different_references_stop(tmp_path, genome):
    fa, seqs, store = genome
    aligned(tmp_path / "a.cram", fa, seqs)
    other = dict(seqs, chr2=seqs["chr2"][::-1])    # same name and length, another sequence
    other_fa = tmp_path / "other.fa"
    other_fa.write_text("".join(f">{n}\n{s}\n" for n, s in other.items()))
    aligned(tmp_path / "b.cram", other_fa, other)
    with pytest.raises(CramReferenceError, match="contig chr2 has checksum .* in a.cram but .* in b.cram"):
        build(tmp_path, sheet(tmp_path, [{"cram": "a.cram"}, {"cram": "b.cram"}]), store)


def test_bam_lengths_checked(tmp_path, genome):
    fa, seqs, store = genome
    aligned(tmp_path / "a.cram", fa, seqs)
    aligned(tmp_path / "b.bam", fa, dict(seqs, chr2=seqs["chr2"][:1000]), cram=False)
    with pytest.raises(CramReferenceError, match="chr2 is 1500 bp in a.cram but 1000 bp in b.bam"):
        build(tmp_path, sheet(tmp_path, [{"cram": "a.cram"}, {"bam": "b.bam"}]), store)


def test_cram_without_checksums_stops(tmp_path, genome):
    fa, seqs, store = genome
    # Written without a FASTA (no_ref), so samtools had no sequences to checksum.
    bam = aligned(tmp_path / "a.bam", fa, seqs, cram=False)
    pysam.view("-C", "--output-fmt-option", "no_ref=1", "-o", str(tmp_path / "a.cram"), str(bam),
               catch_stdout=False)
    with pytest.raises(CramReferenceError, match=r"gives no checksum \(M5\) for 3 contig"):
        build(tmp_path, sheet(tmp_path, [{"cram": "a.cram"}]), store)


def test_sheet_without_crams_stops(tmp_path, genome):
    with pytest.raises(CramReferenceError, match="no CRAM rows"):
        build(tmp_path, sheet(tmp_path, []))
