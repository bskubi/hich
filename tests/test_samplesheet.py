"""Tests of `hich samplesheet` (src/hich/samplesheet.py), on small files made here.

    python -m pytest tests/test_samplesheet.py
"""

import gzip
import random

import pysam
import pytest

from hich.samplesheet import SheetError, read_token, sample_sheet, write


def fastq(path, names=("r1", "r2")):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as f:
        for n in names:
            f.write(f"@{n}\nACGT\n+\nIIII\n")
    return path


def rows_of(tmp_path, *names, **kwargs):
    for n in names:
        fastq(tmp_path / n)
    rows, notes = sample_sheet([tmp_path], **kwargs)
    return sorted(rows, key=lambda r: (r["library"], r["fastq1"].name)), notes


# ---- FASTQ ----------------------------------------------------------------------------------

ILLUMINA = "{library}_S{}_L{lane}_R{read}_001.fastq.gz"


@pytest.mark.parametrize("name,key,read", [
    ("A_S1_L001_R1_001.fastq.gz", "A_S1_L001_{}_001", 1),
    ("SRR123_2.fq.gz", "SRR123_{}", 2),
    ("R1lib_R2.fastq.gz", "R1lib_{}", 2),       # the last read token counts
    ("sample.fastq.gz", "sample", None),
])
def test_read_token(tmp_path, name, key, read):
    assert read_token(tmp_path / name) == (key, read)


def test_illumina_pattern_pairs_lanes(tmp_path):
    rows, _ = rows_of(tmp_path, *[f"A_S1_L00{l}_R{r}_001.fastq.gz" for l in (1, 2) for r in (1, 2)],
                      "B_S2_L001_R1_001.fastq.gz", "B_S2_L001_R2_001.fastq.gz", pattern=ILLUMINA)
    assert [(r["library"], r["fastq1"].name, r["fastq2"].name, r["fields"]["lane"]) for r in rows] == [
        ("A", "A_S1_L001_R1_001.fastq.gz", "A_S1_L001_R2_001.fastq.gz", "001"),
        ("A", "A_S1_L002_R1_001.fastq.gz", "A_S1_L002_R2_001.fastq.gz", "002"),
        ("B", "B_S2_L001_R1_001.fastq.gz", "B_S2_L001_R2_001.fastq.gz", "001"),
    ]


def test_library_can_hold_underscores(tmp_path):
    rows, _ = rows_of(tmp_path, "plate1_cell023_R1.fq.gz", "plate1_cell023_R2.fq.gz",
                      pattern="{library}_R{read}.fq.gz")
    assert [r["library"] for r in rows] == ["plate1_cell023"]


def test_library_template_from_fields_and_columns(tmp_path):
    rows, _ = rows_of(tmp_path, "p1/A01_R1.fq.gz", "p1/A01_R2.fq.gz", "p2/B07_R1.fq.gz", "p2/B07_R2.fq.gz",
                      pattern="{plate}/{well}_R{read}.fq.gz", library="{plate}_{well}")
    assert [r["library"] for r in rows] == ["p1_A01", "p2_B07"]
    out = tmp_path / "samples.tsv"
    write(rows, out)
    assert out.read_text().splitlines() == [
        "library\tfastq1\tfastq2\tplate\twell",
        "p1_A01\tp1/A01_R1.fq.gz\tp1/A01_R2.fq.gz\tp1\tA01",
        "p2_B07\tp2/B07_R1.fq.gz\tp2/B07_R2.fq.gz\tp2\tB07",
    ]


def test_mates_in_different_folders(tmp_path):
    rows, _ = rows_of(tmp_path, "R1/x.fq.gz", "R2/x.fq.gz", pattern="R{read}/{library}.fq.gz")
    assert [(r["fastq1"].parent.name, r["fastq2"].parent.name) for r in rows] == [("R1", "R2")]


def test_fields_from_folder_names_given_folders(tmp_path):
    # Each run folder is given; the pattern reads the run from the folder's name, and every
    # file is its own library.
    runs = [tmp_path / "451697-20261130_2136", tmp_path / "452369-20261201_1107"]
    for run in runs:
        fastq(run / "MS8A_MP.Z0001.fastq.gz")
    fastq(runs[0] / "MS8A_MP.Z0002.fastq.gz")
    rows, _ = sample_sheet(runs, pattern="{run}-{}/{name}.fastq.gz", library="{run}_{name}")
    assert sorted(r["library"] for r in rows) == [
        "451697_MS8A_MP.Z0001", "451697_MS8A_MP.Z0002", "452369_MS8A_MP.Z0001"]
    assert all("fastq2" not in r for r in rows)


def test_a_path_pattern_matches_the_last_parts_at_any_depth(tmp_path):
    rows, _ = rows_of(tmp_path, "batch1/p1/A01_R1.fq.gz", "batch1/p1/A01_R2.fq.gz",
                      pattern="{plate}/{well}_R{read}.fq.gz", library="{plate}_{well}")
    assert [(r["library"], r["fastq2"].name) for r in rows] == [("p1_A01", "A01_R2.fq.gz")]


def test_without_a_slash_mates_pair_within_a_folder(tmp_path):
    fastq(tmp_path / "run1" / "x_R1.fastq.gz")
    fastq(tmp_path / "run2" / "x_R2.fastq.gz")
    with pytest.raises(SheetError, match="is read 2, but no read 1"):
        sample_sheet([tmp_path], pattern="{library}_R{read}.fastq.gz")


def test_digits_spec(tmp_path):
    rows, _ = rows_of(tmp_path, "s_1.fq.gz", "s_2.fq.gz", pattern="{library}_{read:d}.fq.gz")
    assert len(rows) == 1 and "fastq2" in rows[0]


def test_bad_read_value(tmp_path):
    with pytest.raises(SheetError, match="it must be 1, 2, R1 or R2"):
        rows_of(tmp_path, "x_R3.fq.gz", pattern="{library}_{read}.fq.gz")


def test_same_fields_stop(tmp_path):
    # {lane:d} reads 01 and 1 as the same number.
    with pytest.raises(SheetError, match="get the same fields from --pattern"):
        rows_of(tmp_path, "a_L01_R1.fq.gz", "a_L1_R1.fq.gz", pattern="{library}_L{lane:d}_R{read}.fq.gz")


def test_unmatched_stop_or_skip(tmp_path):
    names = ("a_R1.fq.gz", "a_R2.fq.gz", "notes.fq.gz")
    with pytest.raises(SheetError, match="does not match 1 FASTQ, e.g. notes.fq.gz"):
        rows_of(tmp_path, *names, pattern="{library}_R{read}.fq.gz")
    rows, notes = sample_sheet([tmp_path], pattern="{library}_R{read}.fq.gz", skip_unmatched=True)
    assert len(rows) == 1 and any("does not match" in n for n in notes)


def test_index_reads_skipped(tmp_path):
    rows, notes = rows_of(tmp_path, "A_S1_L001_R1_001.fastq.gz", "A_S1_L001_R2_001.fastq.gz",
                          "A_S1_L001_I1_001.fastq.gz", pattern=ILLUMINA)
    assert len(rows) == 1 and any("index-read" in n for n in notes)


def test_no_library_explains(tmp_path):
    for n in ("lib1_L1_R1.fastq.gz", "lib1_L1_R2.fastq.gz"):
        fastq(tmp_path / n)
    with pytest.raises(SheetError) as e:
        sample_sheet([tmp_path])
    text = str(e.value)
    assert "no library given for 1 row(s), e.g. lib1_L1_R1.fastq.gz" in text
    assert "duplicates within each library" in text
    assert "--pattern '{library}_R{read}.fastq.gz'    # lib1_L1_R1.fastq.gz: library lib1_L1" in text
    assert "--library lib1" in text
    with pytest.raises(SheetError, match=r"--pattern has no \{library\} field"):
        sample_sheet([tmp_path], pattern="{name}_R{read}.fastq.gz")


def test_library_template_needs_known_fields(tmp_path):
    fastq(tmp_path / "a_R1.fq.gz")
    with pytest.raises(SheetError, match=r"names \{plate\}, which --pattern does not have"):
        sample_sheet([tmp_path], pattern="{library}_R{read}.fq.gz", library="{plate}")
    with pytest.raises(SheetError, match="come from --pattern"):
        sample_sheet([tmp_path], library="{plate}")


def test_one_library_without_a_pattern(tmp_path):
    rows, _ = rows_of(tmp_path, "a_R1.fastq.gz", "a_R2.fastq.gz", "b_R1.fastq.gz", "b_R2.fastq.gz",
                      library="all")
    assert [(r["library"], "fastq2" in r) for r in rows] == [("all", True), ("all", True)]


def test_single_end(tmp_path):
    rows, _ = rows_of(tmp_path, "a_R1.fastq.gz", "b_R1.fastq.gz", pattern="{library}_R{read}.fastq.gz")
    assert [("fastq2" in r, "interleaved" in r) for r in rows] == [(False, False), (False, False)]


def test_interleaved(tmp_path):
    fastq(tmp_path / "x.fastq.gz", names=("frag1/1", "frag1/2", "frag2/1", "frag2/2"))
    rows, _ = sample_sheet([tmp_path], pattern="{library}.fastq.gz")
    assert rows[0]["interleaved"] == "true" and rows[0]["library"] == "x"


def test_mixed_endedness_stops(tmp_path):
    with pytest.raises(SheetError, match="all paired-end or all single-end"):
        rows_of(tmp_path, "a_R1.fastq.gz", "a_R2.fastq.gz", "b_R1.fastq.gz", pattern="{library}_R{read}.fastq.gz")


def test_written_paths_relative_to_the_sheet(tmp_path):
    rows, _ = rows_of(tmp_path, "fq/a_R1.fastq.gz", "fq/a_R2.fastq.gz", pattern="{library}_R{read}.fastq.gz")
    out = tmp_path / "samples.tsv"
    write(rows, out)
    assert out.read_text().splitlines() == ["library\tfastq1\tfastq2", "a\tfq/a_R1.fastq.gz\tfq/a_R2.fastq.gz"]


# ---- BAM and CRAM ---------------------------------------------------------------------------

@pytest.fixture
def reference(tmp_path):
    rng = random.Random(1)
    seq = "".join(rng.choice("ACGT") for _ in range(2000))
    fa = tmp_path / "ref" / "ref.fa"
    fa.parent.mkdir()
    fa.write_text(">chr1\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")
    pysam.faidx(str(fa))
    return fa, seq


def bam(path, seq, mapped=True, tag=False):
    header = {"HD": {"VN": "1.6", "SO": "unsorted"}, "SQ": [{"SN": "chr1", "LN": len(seq)}],
              "RG": [{"ID": "rg1", "LB": "libX"}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i in range(20):
            for mate, flag in ((0, 0x1 | 0x2 | 0x40 | 0x20), (1, 0x1 | 0x2 | 0x80 | 0x10)):
                r = pysam.AlignedSegment(out.header)
                r.query_name = f"frag{i}"
                start = 100 + 10 * i + 200 * mate
                r.query_sequence = seq[start:start + 50]
                r.query_qualities = pysam.qualitystring_to_array("I" * 50)
                if mapped:
                    r.flag = flag
                    r.reference_id, r.reference_start, r.cigarstring = 0, start, "50M"
                    r.mapping_quality = 60
                    r.next_reference_id, r.next_reference_start = 0, 100 + 10 * i + 200 * (1 - mate)
                else:
                    r.flag = (flag & (0x1 | 0x40 | 0x80)) | 0x4 | 0x8
                r.set_tag("RG", "rg1")
                if tag:
                    r.set_tag("CB", f"cell{i % 2}")
                out.write(r)
    return path


def cram(src, out, fa, *options):
    pysam.view("-C", "-T", str(fa), *[a for o in options for a in ("--output-fmt-option", o)],
               "-o", str(out), str(src), catch_stdout=False)
    return out


def test_aligned_bam(tmp_path, reference):
    fa, seq = reference
    (tmp_path / "in").mkdir()
    bam(tmp_path / "in" / "x.bam", seq, tag=True)
    rows, notes = sample_sheet([tmp_path / "in"], reference=fa)
    assert rows == [{"bam": tmp_path / "in" / "x.bam", "library": "libX", "fields": {}}]
    assert any("endedness: paired" in n for n in notes)
    assert any("hook: tag" in n for n in notes)


def test_unaligned_bam_stops(tmp_path, reference):
    _, seq = reference
    (tmp_path / "in").mkdir()
    bam(tmp_path / "in" / "x.bam", seq, mapped=False)
    with pytest.raises(SheetError, match="is not aligned"):
        sample_sheet([tmp_path / "in"])


def test_other_reference_stops(tmp_path, reference):
    fa, seq = reference
    (tmp_path / "in").mkdir()
    bam(tmp_path / "in" / "x.bam", seq)
    other = tmp_path / "other.fa"
    other.write_text(">chr1\n" + seq[:1500] + "\n")
    with pytest.raises(SheetError, match="aligned to another reference"):
        sample_sheet([tmp_path / "in"], reference=other)


def test_reference_based_cram_checked(tmp_path, reference):
    fa, seq = reference
    (tmp_path / "in").mkdir()
    cram(bam(tmp_path / "x.bam", seq), tmp_path / "in" / "x.cram", fa)
    rows, notes = sample_sheet([tmp_path / "in"], reference=fa)
    assert rows[0]["cram"].name == "x.cram"
    assert any("endedness: paired" in n for n in notes)
    # The same contigs and lengths, another sequence: only the checksums tell.
    altered = tmp_path / "alt.fa"
    altered.write_text(">chr1\n" + ("T" if seq[0] != "T" else "A") + seq[1:] + "\n")
    with pytest.raises(SheetError, match=r"checksums \(M5\) do not match .*hich cram-reference"):
        sample_sheet([tmp_path / "in"], reference=altered)


def test_self_contained_cram_needs_no_reference(tmp_path, reference):
    fa, seq = reference
    (tmp_path / "in").mkdir()
    cram(bam(tmp_path / "x.bam", seq), tmp_path / "in" / "x.cram", fa, "no_ref=1")
    fa.unlink()     # gone: the CRAM must decode without it
    rows, notes = sample_sheet([tmp_path / "in"])
    assert any("endedness: paired" in n for n in notes)
