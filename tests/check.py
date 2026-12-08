"""Check one hich run against the simulator's truth tables.

    python tests/check.py RESULTS_DIR TRUTH_DIR PARAMS_YAML

Which checks run follows from the run's params: contacts for Hi-C assays, methylation
calls for methylation assays, and the final files the mode produces. Each check prints a
line of counts and passes or fails; the exit status is the number of failed checks.

Tolerances are deliberate and listed here (docs/decisions/0002-test-datasets.md):

  junction ends     a contact side at a ligation junction inside a read (single-end) may
                    differ by up to JUNCTION_BP bases: the aligner decides where to split.
  near junctions,   methylation calls within 10 bases of a junction, in a piece of a read
  short pieces,     too short to align on its own (SHORT_PIECE bases; SHORT_PIECE_MCTOT under
  multimapping      mCtoT, whose converted bases are mismatches), or on a multimapping
                    fragment, may be missing.
  read ends (mCtoT) under mCtoT a read end may be soft-clipped, and its calls missing.
  locus read twice  when both mates read one reference position outside their overlap (a
                    walk that visits a locus twice), alnbase overlap may clip read 2 from
                    there, so read 2's calls may be missing (decision 0003).
  over-conversion   under mCtoT, a molecule with every cytosine converted does not map; it
  (mCtoT)           is left out of the truth checks (its calls still count in the outputs).
  read 2 in the     read 2's call inside the overlap is the only call there when read 1's
  overlap           copy was soft-clipped; it is not counted twice.

Two outcomes are reported as WARN, not FAIL, because they come from deliberate thresholds
in the tools, and are measured rather than hidden:

  misplaced calls   calls from bases the aligner aligned past a ligation junction instead of clipping
                    them; reduced by -B4 -L5 (decision 0001), not eliminated.
  double calls      a base called by both mates that alnbase overlap left in both: the
                    mates' alignments put it at different positions (bases next to a
                    junction inside the overlap), so nothing there is pairable.

Everything else must match exactly. Every call that is present must be right.

The QC tables are checked against the truth where it knows the answer (read pairs per
barcode), and otherwise against the stored tables, counted independently here: contacts
and calls per barcode, the cells the thresholds pick, and the kept counts, which must
cover every contact and call and equal the outputs.
The region mask, the restriction digest and the cells are applied here independently too.
"""

import json
import re
import sys
from pathlib import Path

import duckdb
import yaml

JUNCTION_BP = 10
SHORT_PIECE = 40
SHORT_PIECE_MCTOT = 60   # under mCtoT, converted bases are mismatches: a 40-60 bp piece may score too low
READ_END = 20
# Recognition sites as regular expressions, with the cut's offset into the site and the 5'
# overhang a fill-in synthesizes. cooler digest puts each fragment start 2 bp after the cut
# (it adds one to Biopython's 1-based positions); the expected fragment starts follow it.
ENZYMES = {"DpnII": ("GATC", 0, 4), "HinfI": ("GA.TC", 1, 3)}
COOLER_SHIFT = 2
METHYLATION_NAMES = ("CpG_methylated", "CpG_unmethylated", "CHG_methylated",
                     "CHG_unmethylated", "CHH_methylated", "CHH_unmethylated")

failures = 0


def report(name, ok, detail, warn=False):
    global failures
    failures += 0 if ok or warn else 1
    print(f"  {'PASS' if ok else ('WARN' if warn else 'FAIL')}  {name}: {detail}")


def one(con, sql):
    return con.execute(sql).fetchone()


def main(results, truth, params_path):
    params = yaml.safe_load(open(params_path))
    # What the run made of its settings (the endedness, when the params file leaves it out).
    resolved = json.load(open(Path(results) / "qc" / "run_settings.json"))["resolved"]
    params["endedness"] = resolved["endedness"]
    results, truth = Path(results), Path(truth)
    con = duckdb.connect()
    global PAIRS
    PAIRS = f"{results}/pairs/pairs_*.parquet"
    hic = "hic" in params["assay"]
    meth = "methylation" in params["assay"]
    single_cell = params["mode"] == "single_cell"
    paired = params["endedness"] == "paired"
    mctot = params.get("conversion_chemistry") == "mCtoT"
    finals = not params.get("stop_after_qc")
    # Per-cell files only when some barcode is a cell; qc/cells.tsv is itself checked against
    # the thresholds in check_qc.
    cells_file = Path(results) / "qc" / "cells.tsv"
    any_cells = cells_file.exists() and len(cells_file.read_text().splitlines()) > 1
    per_cell = finals and (not single_cell or any_cells)
    # The bulk outputs: a bulk run's, or a single-cell run's pseudobulk over its cells.
    pseudobulk = single_cell and params.get("pseudobulk", True)
    bulk_files = per_cell and (not single_cell or pseudobulk)

    con.execute(f"""
        -- Under mCtoT, a molecule with every cytosine converted does not map: left out.
        CREATE VIEW truth_molecules AS SELECT * FROM read_csv('{truth}/truth_molecules.tsv', delim='\t', header=true)
            WHERE NOT ({str(mctot).lower()} AND conversion_failure);
        CREATE VIEW truth_contacts AS SELECT * FROM read_csv('{truth}/truth_contacts.tsv', delim='\t', header=true,
            types={{'chrom1': 'VARCHAR', 'chrom2': 'VARCHAR'}}) SEMI JOIN truth_molecules USING (read);
        CREATE VIEW truth_calls AS SELECT c.*, m.length AS read_length
            FROM read_csv('{truth}/truth_calls.tsv', delim='\t', header=true) c JOIN truth_molecules m USING (read);
        -- hich appends ':f<row>' to every read name (twice, for BAM input from an earlier run).
        CREATE VIEW hits AS SELECT * REPLACE (regexp_replace(qname, '(:f[0-9]+)+$', '') AS qname),
                NOT is_secondary AND NOT is_supplementary AS is_primary
            FROM read_parquet('{results}/hits/hits_*.parquet');
        -- A read's duplicate status, from its primary record.
        CREATE TABLE read_dup AS
            SELECT qname AS read, coalesce(bool_or(is_duplicate) FILTER (WHERE is_primary), false) AS dup
            FROM hits GROUP BY qname;
        CREATE TABLE mask (chrom VARCHAR, start BIGINT, "end" BIGINT);
    """)
    if params.get("mask"):
        rows = [l.split("\t")[:3] for l in open(params["mask"]) if l.strip() and not l.startswith("#")]
        con.executemany("INSERT INTO mask VALUES (?, ?, ?)", [(c, int(a), int(b)) for c, a, b in rows])
    con.execute("CREATE TABLE cut_sites (chrom VARCHAR, site BIGINT, cut BIGINT, fill INTEGER)")
    if params.get("contacts_enzymes"):
        con.executemany("INSERT INTO cut_sites VALUES (?, ?, ?, ?)", cut_sites(params))
    expected_cells(con, params, single_cell, paired, hic)

    # ---- outputs exist -----------------------------------------------------------------
    expected = ["bam/run.bam", "hits/hits.manifest.json"]
    expected += [f"qc/{t}.tsv" for t in ("reads", "mapq", "summary", "cells", "filtered")]
    if hic:
        expected += [f"qc/{t}.tsv" for t in ("contact_types", "contact_cis", "contact_distance", "contact_chroms")]
        expected += ["matrices/run.mcool", "matrices/run.hic"] if bulk_files else []
        expected += [f"matrices/run.{r}.scool" for r in params["scool_resolutions"]] if single_cell and per_cell else []
    if meth:
        expected += [f"qc/{t}.tsv" for t in ("meth_calls", "mbias", "conversion", "meth_cut_distance")]
        expected += [f"methylation/run.{c}.bedGraph" for c in params["methylation_contexts"]] if bulk_files else []
        expected += ["methylation/run.h5", "methylation/run.cellInfo.txt"] if single_cell and per_cell else []
    missing = [p for p in expected if not (results / p).exists()]
    report("outputs exist", not missing, f"{len(expected) - len(missing)}/{len(expected)}" +
           (f"; missing {missing}" if missing else ""))
    if single_cell and per_cell and not pseudobulk:
        bulk = [p.name for p in Path(results).glob("*/run.*") if p.suffix in (".mcool", ".hic", ".bedGraph")]
        report("no pseudobulk (pseudobulk: false)", not bulk, f"present: {bulk or 'none'}")
    if not finals or not per_cell:
        unwanted = [p for p in ("methylation", "matrices") if (Path(results) / p).exists()]
        report("no final files" if not finals else "no per-cell files without cells",
               not unwanted, f"present: {unwanted or 'none'}")

    # ---- duplicates ----------------------------------------------------------------------
    dup = one(con, """
        WITH g AS (SELECT molecule, count(*) copies, count(*) FILTER (WHERE NOT d.dup) kept
                   FROM truth_molecules m JOIN read_dup d USING (read)
                   -- Copies of a multimapping read go to either copy of the duplicated
                   -- segment at random, so markdup cannot see them as duplicates.
                   WHERE m.kind <> 'multimap' GROUP BY molecule)
        SELECT count(*) FILTER (WHERE copies > 1), count(*) FILTER (WHERE copies > 1 AND kept = 1),
               count(*) FILTER (WHERE copies = 1 AND kept = 0) FROM g""")
    report("duplicates: one copy kept per molecule", dup[0] == dup[1] and dup[2] == 0,
           f"{dup[1]}/{dup[0]} duplicated molecules keep exactly one copy; {dup[2]} single copies marked duplicate")

    if hic:
        check_contacts(con, results, paired, mctot, params.get("contacts_min_mapq", 30))
        if per_cell:
            check_matrices(con, results, params, single_cell, bulk_files)
    if meth:
        check_calls(con, paired, mctot, params.get("methylation_min_mapq", 30))
        check_methylation_outputs(con, results, params, single_cell, per_cell, bulk_files)
        if params.get("contacts_enzymes"):
            check_fill_in(con, results, truth, params)
    check_qc(con, results, truth, params, single_cell, hic, meth)
    if meth:
        # Declared: it must match. Detected (`auto`): every read must have shown CT or GA; the
        # calls checked above against the truth show it was the right one.
        verdicts = one(con, f"""SELECT count(*), count(*) FILTER (WHERE verdict = 'pass'
                                                       OR (verdict = 'auto' AND detected IN ('CT', 'GA')))
                                FROM read_csv('{results}/qc/*.conversion_check.tsv', delim='\t', header=true)""")
        report("conversion check", verdicts[0] == verdicts[1] and verdicts[0] > 0,
               f"{verdicts[1]}/{verdicts[0]} read files pass")
    return failures


def prefixed(params, prefix):
    """The params whose names start with `prefix`, without it: cells_min_reads -> min_reads."""
    return {k[len(prefix):]: v for k, v in params.items() if k.startswith(prefix)}


def chrom_ok(column, params):
    """SQL: the contig in `column` is in the run's `chromosomes` list, if it has one."""
    chroms = params.get("chromosomes")
    return f"({column} IN ({', '.join(repr(c) for c in chroms)}))" if chroms else "true"


def cut_sites(params):
    """Every cut site of the run's enzymes, found in the reference by pattern, as (contig,
    fragment start as cooler digest places it, cut, fill-in length)."""
    seqs, name = {}, None
    for line in open(params["reference_fasta"]):
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        else:
            seqs[name].append(line.strip().upper())
    fill_in = params.get("methylation_fill_in")
    return sorted({(chrom, m.start() + cut + COOLER_SHIFT, m.start() + cut, fill if fill_in is None else fill_in)
                   for enzyme in params["contacts_enzymes"]
                   for chrom, seq in seqs.items()
                   for site, cut, fill in [ENZYMES[enzyme]]
                   for m in re.finditer(f"(?={site})", "".join(seq))})


def expected_cells(con, params, single_cell, paired, hic):
    """Counts per barcode from the hit and pairs tables, the cells the run's thresholds pick
    from them, and the contacts the matrices should hold (`kept_pairs`): all counted here,
    independently of the QC tables."""
    cells = {"min_reads": 10000, **prefixed(params, "cells_")}   # hich's default threshold
    con.execute(f"""
        CREATE TABLE barcode_counts AS
        WITH r AS (SELECT CB AS barcode, count(DISTINCT qname) FILTER (WHERE NOT is_unmapped AND NOT is_duplicate) AS nondup
                   FROM hits WHERE is_primary AND (is_first_in_template OR NOT {str(paired).lower()}) GROUP BY CB),
             m AS (SELECT CB AS barcode, count(*) FILTER (WHERE name LIKE 'CpG%') AS cg_calls,
                          count(*) FILTER (WHERE name IN ('CHG_methylated', 'CHH_methylated')) AS ch_meth,
                          count(*) FILTER (WHERE name LIKE 'CH%') AS ch_calls
                   FROM hits GROUP BY CB)
        SELECT r.barcode, r.nondup, coalesce(m.cg_calls, 0) AS cg_calls,
               round(m.ch_meth / nullif(m.ch_calls, 0), 4) AS ch_level, 0::BIGINT AS contacts
        FROM r LEFT JOIN m USING (barcode)""")
    if hic:
        con.execute(f"""
            CREATE VIEW all_pairs AS SELECT * FROM read_parquet('{PAIRS}');
            UPDATE barcode_counts b SET contacts = c.n FROM (
                SELECT block, count(*) AS n FROM all_pairs WHERE pair_type = 'UU' AND NOT dup GROUP BY block) c
            WHERE c.block = b.barcode""")
    test = ["true"] if not single_cell else (
        ["false"] if cells.get("min_reads") is None else
        [f"nondup >= {cells['min_reads']}"]
        + ([f"contacts >= {cells['min_contacts']}"] if cells.get("min_contacts") is not None else [])
        + ([f"cg_calls >= {cells['min_cg_calls']}"] if cells.get("min_cg_calls") is not None else [])
        + ([f"coalesce(ch_level, 0) <= {cells['max_ch_level']}"] if cells.get("max_ch_level") is not None else [])
        + ([f"barcode IN ({', '.join(repr(l.strip()) for l in open(cells['barcodes']) if l.strip())})"]
           if cells.get("barcodes") else []))
    con.execute(f"ALTER TABLE barcode_counts ADD COLUMN is_cell BOOLEAN; UPDATE barcode_counts SET is_cell = {' AND '.join(test)}")
    if hic:
        digest = str(bool(params.get("contacts_enzymes"))).lower()
        dist = {"+-": params.get("contacts_cis_min_distance_inward", 1000),
                "-+": params.get("contacts_cis_min_distance_outward", 1000),
                "++": params.get("contacts_cis_min_distance_same_strand", 0)}
        short_len = params.get("contacts_short_piece_length", 50)
        short_mapq = params.get("contacts_short_piece_min_mapq", 60)
        con.execute(f"""
            CREATE VIEW kept_pairs AS
            SELECT p.*, b.is_cell FROM all_pairs p JOIN barcode_counts b ON b.barcode = p.block
            WHERE pair_type = 'UU' AND NOT dup AND least(mapq1, mapq2) >= 30
              -- A short piece needs a higher MAPQ.
              AND (span1 >= {short_len} OR mapq1 >= {short_mapq}) AND (span2 >= {short_len} OR mapq2 >= {short_mapq})
              AND (chrom1 <> chrom2 OR abs(pos2 - pos1) >=
                   CASE strand1 || strand2 WHEN '+-' THEN {dist['+-']} WHEN '-+' THEN {dist['-+']} ELSE {dist['++']} END)
              -- Same fragment (with a digest): no cut site between the two sides.
              AND (NOT {digest} OR chrom1 <> chrom2 OR EXISTS (SELECT 1 FROM cut_sites c WHERE c.chrom = chrom1
                   AND c.site > least(pos1, pos2) - 1 AND c.site <= greatest(pos1, pos2) - 1))
              AND {chrom_ok('chrom1', params)} AND {chrom_ok('chrom2', params)}
              -- Pair positions are 1-based, the mask a BED.
              AND NOT EXISTS (SELECT 1 FROM mask m WHERE (m.chrom = chrom1 AND pos1 - 1 >= m.start AND pos1 - 1 < m."end")
                                                      OR (m.chrom = chrom2 AND pos2 - 1 >= m.start AND pos2 - 1 < m."end"))""")


def check_qc(con, results, truth, params, single_cell, hic, meth):
    """The QC tables: read pairs against the truth; contacts, calls, cells and the kept
    counts against the counts made here."""
    tsv = lambda name: f"read_csv('{results}/qc/{name}.tsv', delim='\t', header=true)"
    # Every simulated read pair, including molecules the truth checks leave out.
    key = "cell" if single_cell else "library"
    diff = one(con, f"""
        WITH want AS (SELECT {key} AS barcode, count(*) AS n FROM read_csv('{truth}/truth_molecules.tsv', delim='\t', header=true) GROUP BY ALL)
        SELECT count(*), count(*) FILTER (WHERE w.n IS DISTINCT FROM s.read_pairs)
        FROM want w FULL JOIN {tsv('summary')} s USING (barcode)""")
    report("QC: read pairs per barcode equal the truth", diff[1] == 0, f"{diff[0]} barcodes; {diff[1]} differ")
    cols = ["nondup", "cg_calls"] + (["contacts"] if hic else [])
    names = {"nondup": "nondup_mapped", "cg_calls": "cg_calls", "contacts": "contacts"}
    diff = one(con, f"""SELECT count(*), count(*) FILTER (WHERE {' OR '.join(f'b.{c} IS DISTINCT FROM s.{names[c]}' for c in cols)})
                        FROM barcode_counts b FULL JOIN {tsv('summary')} s USING (barcode)""")
    report("QC: summary counts per barcode", diff[1] == 0,
           f"{', '.join(names[c] for c in cols)} for {diff[0]} barcodes; {diff[1]} differ")
    # The library size reproduces the unique pairs at the current depth, and deeper gains are ordered.
    diff = one(con, f"""SELECT count(library_size), count(*) FILTER (WHERE abs(library_size * (1 - exp(-mapped / library_size)) - nondup_mapped) > 1
                                                    OR NOT (nondup_mapped <= unique_2x AND unique_2x <= unique_10x AND unique_10x <= library_size))
                        FROM (SELECT mapped, nondup_mapped, library_size::DOUBLE AS library_size, unique_2x::DOUBLE AS unique_2x,
                                     unique_10x::DOUBLE AS unique_10x FROM {tsv('summary')})
                        WHERE library_size IS NOT NULL""")
    report("QC: library complexity fits the duplicates", diff[1] == 0, f"{diff[0]} barcodes with an estimate; {diff[1]} do not fit")
    want ={r[0] for r in con.execute("SELECT barcode FROM barcode_counts WHERE is_cell").fetchall()}
    got = {r[0] for r in con.execute(f"SELECT barcode FROM {tsv('cells')}").fetchall()}
    report("QC: cells chosen by the thresholds", want == got,
           f"{len(got)} cells of {one(con, 'SELECT count(*) FROM barcode_counts')[0]} barcodes" +
           (f"; expected {sorted(want)}, got {sorted(got)}" if want != got else ""))
    filtered = f"{tsv('filtered')}"
    undecided = "false"
    checks = []
    if hic:
        checks.append(("contacts", "SELECT block AS barcode, count(*) AS n FROM all_pairs GROUP BY ALL",
                       "SELECT block AS barcode, count(*) AS n FROM kept_pairs GROUP BY ALL"))
    if meth:
        checks.append(("methylation", f"SELECT CB AS barcode, count(*) AS n FROM hits WHERE name IN ({', '.join(repr(n) for n in METHYLATION_NAMES)}) GROUP BY ALL",
                       "SELECT cell AS barcode, count(*) AS n FROM kept_calls GROUP BY ALL"))
    for modality, total_sql, kept_sql in checks:
        bad = one(con, f"""
            WITH f AS (SELECT barcode, sum(count) AS total, sum(count) FILTER (WHERE kept) AS kept
                       FROM {filtered} WHERE modality = '{modality}' GROUP BY ALL),
                 t AS ({total_sql}), k AS ({kept_sql})
            SELECT count(*),
                   count(*) FILTER (WHERE t.n IS DISTINCT FROM f.total),
                   count(*) FILTER (WHERE coalesce(f.kept, 0) <> CASE WHEN b.is_cell OR {undecided} THEN coalesce(k.n, 0) ELSE 0 END)
            FROM t FULL JOIN f USING (barcode) LEFT JOIN k USING (barcode) LEFT JOIN barcode_counts b USING (barcode)""")
        report(f"QC: {modality} kept counts cover every unit and match the outputs", sum(bad[1:]) == 0,
               f"{bad[0]} barcodes; totals differ for {bad[1]}, kept for {bad[2]}")


def check_contacts(con, results, paired, mctot, min_mapq):
    # Tolerated: a side at a junction inside a read within JUNCTION_BP; under mCtoT, a side
    # moved by a soft-clipped read end within READ_END. Reported as WARN: a junction side moved
    # further (up to 50 bp), from the aligner aligning through a junction tail.
    tolerated = f"(shift <= {JUNCTION_BP} AND junction_end) OR ({str(mctot).lower()} AND shift <= {READ_END})"
    con.execute(f"""
        CREATE VIEW pairs AS SELECT * FROM (
                SELECT * REPLACE (regexp_replace(fragment, '(:f[0-9]+)+$', '') AS fragment)
                FROM read_parquet('{results}/pairs/pairs_*.parquet'))
            WHERE fragment IN (SELECT read FROM truth_molecules);
        CREATE TABLE contact_cmp AS
        SELECT t.read, t.walk_index, t.junction_end, t.pair_type AS t_type, p.pair_type AS o_type,
               p.fragment IS NOT NULL AS observed,
               t.chrom1 = p.chrom1 AND t.chrom2 = p.chrom2 AND t.strand1 = p.strand1
                 AND t.strand2 = p.strand2 AND t.pair_type = p.pair_type AS same_sides,
               greatest(abs(t.pos1 - p.pos1), abs(t.pos2 - p.pos2)) AS shift,
               least(p.mapq1, p.mapq2) < {min_mapq} AS below_filter
        FROM truth_contacts t LEFT JOIN pairs p ON p.fragment = t.read AND p.walk_index = t.walk_index;
        CREATE TABLE contact_verdict AS
        SELECT *, CASE WHEN NOT observed THEN 'missing'
                       WHEN same_sides AND shift = 0 THEN 'exact'
                       WHEN same_sides AND ({tolerated}) THEN 'tolerated'
                       WHEN same_sides AND junction_end AND shift <= 50 THEN 'junction tail'
                       -- Stored contacts are unfiltered: a wrong one the MAPQ filter removes
                       -- never reaches a matrix.
                       WHEN below_filter THEN 'wrong, below the MAPQ filter'
                       ELSE 'wrong' END AS verdict
        FROM contact_cmp;
    """)
    counts = dict(con.execute("SELECT verdict, count(*) FROM contact_verdict GROUP BY verdict").fetchall())
    extra, extra_low = one(con, f"""SELECT count(*) FILTER (WHERE least(p.mapq1, p.mapq2) >= {min_mapq}),
                                           count(*) FILTER (WHERE least(p.mapq1, p.mapq2) < {min_mapq})
                                    FROM pairs p ANTI JOIN truth_contacts t
                                    ON p.fragment = t.read AND p.walk_index = t.walk_index""")
    n = sum(counts.values())
    low = counts.get("wrong, below the MAPQ filter", 0) + extra_low
    report("contacts match the truth", not counts.get("wrong") and not counts.get("missing") and extra == 0,
           f"{n} expected: {counts.get('exact', 0)} exact, {counts.get('tolerated', 0)} within tolerance, "
           f"{counts.get('wrong', 0)} wrong, {counts.get('missing', 0)} missing, {extra} extra"
           + (f"; {low} wrong or extra below MAPQ {min_mapq}, removed by the filter" if low else ""))
    if counts.get("wrong"):
        print("        e.g.", con.execute("""SELECT c.read, m.kind, c.t_type, c.o_type, c.shift
                             FROM contact_verdict c JOIN truth_molecules m USING (read)
                             WHERE verdict = 'wrong' LIMIT 5""").fetchall())
    if counts.get("junction tail"):
        report("contact sides at junctions within 10 bp", False,
               f"{counts['junction tail']} sides moved 11-50 bp by the aligner aligning past a ligation junction",
               warn=True)


def check_matrices(con, results, params, single_cell, bulk_files):
    """The matrices against the stored contacts, with sql/contacts_selected.sql's fixed rules
    applied independently. Whether the stored contacts are right is check_contacts' job."""
    import cooler
    expected = dict(con.execute("SELECT block, count(*) FROM kept_pairs WHERE is_cell GROUP BY block").fetchall())
    if bulk_files:
        # A single-cell run's pseudobulk holds its cells' contacts, as a bulk run's holds all.
        base = min(params["mcool_resolutions"])
        c = cooler.Cooler(f"{results}/matrices/run.mcool::/resolutions/{base}")
        total = int(c.pixels()[:]["count"].sum())
        want = sum(expected.values())
        report(".mcool total equals the contacts that pass the rules" + (" (pseudobulk of the cells)" if single_cell else ""),
               total == want, f"{total} in the matrix, {want} expected")
        weights = "SCALE" in c.bins().columns
        report(".mcool carries SCALE weights", weights, "present" if weights else "absent")
    if not single_cell:
        return
    for res in params["scool_resolutions"]:
        path = f"{results}/matrices/run.{res}.scool"
        cells = {name.split("/")[-1]: int(cooler.Cooler(f"{path}::{name}").pixels()[:]["count"].sum())
                 for name in cooler.fileops.list_scool_cells(path)}
        want = {k: v for k, v in expected.items() if v}
        diff = {k: (cells.get(k), want.get(k)) for k in set(cells) | set(want) if cells.get(k) != want.get(k)}
        report(f".scool {res}: contacts per cell", not diff,
               f"{len(cells)} cells, {sum(cells.values())} contacts; {len(diff)} cells differ" +
               (f" {list(diff.items())[:3]}" if diff else ""))


def check_calls(con, paired, mctot, min_mapq):
    names = ", ".join(f"'{n}'" for n in METHYLATION_NAMES)
    read_len = "150" if paired else "read_length"
    con.execute(f"""
        CREATE TABLE obs_calls AS
        SELECT qname AS read, CASE WHEN is_first_in_template OR NOT {paired} THEN 1 ELSE 2 END AS mate,
               ref_name AS chrom, refr_pos AS pos, strand, name LIKE '%\\_methylated' ESCAPE '\\' AS call,
               name, CB AS cell, is_qc_fail, mapq, qual
        FROM hits h WHERE name IN ({names}) AND h.qname IN (SELECT read FROM truth_molecules);
        -- Read pairs whose mates both read one reference position outside their overlap.
        CREATE TABLE locus_twice AS
        SELECT DISTINCT a.read FROM truth_calls a JOIN truth_calls b USING (read, chrom, pos)
        WHERE a.mate = 1 AND b.mate = 2 AND NOT a.overlap AND NOT b.overlap;
        -- Where a call may legitimately be missing: next to a junction, in a piece too short to
        -- align, on a multimapping fragment, (mCtoT) at a soft-clipped read end, or on read 2 of
        -- a pair that reads a locus twice.
        CREATE TABLE truth_tagged AS
        SELECT *, near_junction OR multimap OR piece < {SHORT_PIECE_MCTOT if mctot else SHORT_PIECE}
                  OR ({str(mctot).lower()} AND ("offset" < {READ_END} OR "offset" >= {read_len} - {READ_END}))
                  OR (mate = 2 AND read IN (SELECT read FROM locus_twice)) AS may_miss
        FROM truth_calls;
        -- Expected in the hit tables: read 1 everywhere; read 2 outside the overlap, or all of
        -- it when it lies inside read 1 (kept, but flagged QC-fail).
        CREATE TABLE exp_calls AS SELECT * FROM truth_tagged WHERE mate = 1 OR NOT overlap OR contained;
    """)
    n, correct, wrong, missing, tol_missing = one(con, """
        SELECT count(*),
               count(*) FILTER (WHERE o.read IS NOT NULL AND o.call = e.call),
               count(*) FILTER (WHERE o.read IS NOT NULL AND o.call <> e.call AND NOT (e.near_junction OR e.piece < 40)),
               count(*) FILTER (WHERE o.read IS NULL AND NOT e.may_miss),
               count(*) FILTER (WHERE o.read IS NULL AND e.may_miss)
        FROM exp_calls e LEFT JOIN obs_calls o USING (read, mate, chrom, pos, strand)""")
    # Calls not expected in the hit tables, by why they are there.
    con.execute(f"""
        CREATE TABLE extra AS
        SELECT o.*, t.call AS truth_call,
               CASE WHEN t.read IS NOT NULL THEN 'read 2 in the overlap'
                    WHEN o.read IN (SELECT read FROM truth_tagged WHERE multimap) THEN 'multimapping'
                    -- Hits are unfiltered: a misplaced short piece below the MAPQ filter
                    -- never reaches an output.
                    WHEN o.mapq < {min_mapq} THEN 'below the MAPQ filter'
                    -- A junction tail extends a piece past its fragment's end: the call sits
                    -- just beyond the same read's own calls on that contig.
                    WHEN EXISTS (SELECT 1 FROM truth_tagged x WHERE x.read = o.read AND x.mate = o.mate
                                 AND x.chrom = o.chrom AND abs(x.pos - o.pos) <= 30) THEN 'junction tail'
                    ELSE 'other' END AS why
        FROM obs_calls o ANTI JOIN exp_calls e USING (read, mate, chrom, pos, strand)
        LEFT JOIN truth_tagged t USING (read, mate, chrom, pos, strand)""")
    extra = dict(con.execute("SELECT why, count(*) FROM extra GROUP BY why").fetchall())
    # A wrong call next to a junction is the same junction-tail misalignment as a misplaced call.
    extra["junction tail"] = extra.get("junction tail", 0) + one(con, """
        SELECT count(*) FROM exp_calls e JOIN obs_calls o USING (read, mate, chrom, pos, strand)
        WHERE o.call <> e.call AND (e.near_junction OR e.piece < 40)""")[0]
    if not extra["junction tail"]:
        del extra["junction tail"]
    extra_wrong = one(con, "SELECT count(*) FROM extra WHERE why = 'read 2 in the overlap' AND call <> truth_call")[0]
    # Read 2's call inside the overlap is the only call there when read 1's copy was clipped. A
    # base is counted twice only when both mates call it.
    doubled = one(con, """SELECT count(*), count(DISTINCT read) FROM (
        SELECT read, chrom, pos, strand FROM obs_calls WHERE NOT is_qc_fail
        GROUP BY ALL HAVING count(DISTINCT mate) = 2)""")
    report("methylation calls match the truth",
           wrong == 0 and missing == 0 and extra_wrong == 0 and not extra.get("other"),
           f"{n} expected: {correct} correct, {wrong} wrong, {missing} missing "
           f"({tol_missing} more where allowed); extra: {extra or 'none'}")
    if doubled[0]:
        report("no base called by both mates", False,
               f"{doubled[0]} bases in {doubled[1]} read pairs, where the mates' alignments place the "
               "same base at different positions", warn=True)
    if extra.get("junction tail"):
        report("no calls misplaced from junction tails", False,
               f"{extra['junction tail']} calls from bases the aligner aligned past a ligation junction", warn=True)


def check_methylation_outputs(con, results, params, single_cell, per_cell, bulk_files):
    """The final files against the hit tables, with the filters applied independently."""
    max_ch = params.get("methylation_max_ch_fraction", 0.5)
    min_calls = params.get("methylation_min_ch_calls", 3)
    min_qual = params.get("methylation_min_base_quality", 20)
    trim = prefixed(params, "methylation_trim_")
    names = ", ".join(f"'{n}'" for n in METHYLATION_NAMES)
    con.execute(f"""
        -- Every call in the hit tables, including reads the truth leaves out of its checks:
        -- the final files are built from all of them.
        CREATE TABLE all_calls AS
        SELECT qname AS read, CASE WHEN is_first_in_template OR NOT {str(params['endedness'] == 'paired').lower()} THEN 1 ELSE 2 END AS mate,
               ref_name AS chrom, refr_pos AS pos, strand, name LIKE '%\\_methylated' ESCAPE '\\' AS call,
               name, CB AS cell, is_qc_fail, mapq, qual, read_5p, read_3p
        FROM hits WHERE name IN ({names});
        -- The calls outside the mask and the fill-in bases, on the selected contigs, and not
        -- trimmed off a read end.
        CREATE TABLE selected_calls AS
        SELECT * FROM all_calls c
        WHERE NOT EXISTS (SELECT 1 FROM mask m WHERE m.chrom = c.chrom AND c.pos >= m.start AND c.pos < m."end")
          AND NOT EXISTS (SELECT 1 FROM cut_sites s WHERE s.chrom = c.chrom AND c.pos >= s.cut AND c.pos < s.cut + s.fill)
          AND {chrom_ok('chrom', params)}
          AND NOT CASE WHEN mate = 1 THEN read_5p < {trim.get('r1_5p', 0)} OR read_3p < {trim.get('r1_3p', 0)}
                       ELSE read_5p < {trim.get('r2_5p', 0)} OR read_3p < {trim.get('r2_3p', 0)} END;
        CREATE TABLE kept_calls AS
        WITH ch AS (SELECT read, mate, count(*) n, count(*) FILTER (WHERE call) m FROM selected_calls
                    WHERE name LIKE 'CH%' AND NOT is_qc_fail AND mapq >= 30 AND qual >= {min_qual}
                    GROUP BY read, mate)
        SELECT c.* FROM selected_calls c JOIN read_dup d USING (read) LEFT JOIN ch USING (read, mate)
        WHERE NOT d.dup AND NOT c.is_qc_fail AND c.mapq >= 30 AND c.qual >= {min_qual}
          AND NOT (coalesce(ch.n, 0) >= {min_calls} AND ch.m::DOUBLE / ch.n > {max_ch});
    """)
    if not per_cell:
        return
    if single_cell:
        import h5py
        with h5py.File(f"{results}/methylation/run.h5") as f:
            for ctx in params["methylation_contexts"]:
                like = "CpG%" if ctx == "CG" else ("CHG%" if ctx == "CHG" else ("CHH%" if ctx == "CHH" else "CH%"))
                want = {cell: (m, n) for cell, m, n in con.execute(f"""
                    SELECT cell, count(*) FILTER (WHERE call), count(*) FILTER (WHERE NOT call)
                    FROM kept_calls WHERE name LIKE '{like}'
                      AND cell IN (SELECT barcode FROM barcode_counts WHERE is_cell) GROUP BY cell""").fetchall()}
                got = {cell: (int(f[ctx][cell]["1"]["c"].sum()), int(f[ctx][cell]["1"]["t"].sum()))
                       for cell in f[ctx]}
                diff = {k: (got.get(k), want.get(k)) for k in set(got) | set(want) if got.get(k) != want.get(k)}
                report(f"Amethyst H5 {ctx}: methylated and unmethylated calls per cell", not diff,
                       f"{len(got)} cells; {len(diff)} differ" + (f" {list(diff.items())[:3]}" if diff else ""))
    if not bulk_files:
        return
    # A single-cell run's pseudobulk holds its cells' calls, as a bulk run's holds all.
    cells_only = "AND cell IN (SELECT barcode FROM barcode_counts WHERE is_cell)" if single_cell else ""
    for ctx in params["methylation_contexts"]:
        like = "CpG%" if ctx == "CG" else ("CHG%" if ctx == "CHG" else ("CHH%" if ctx == "CHH" else "CH%"))
        # CG is reported on the plus-strand cytosine, with both strands added together.
        site = "CASE WHEN strand = '-' THEN pos - 1 ELSE pos END" if ctx == "CG" else "pos"
        diff = one(con, f"""
            WITH want AS (SELECT chrom, {site} AS start, 100.0 * count(*) FILTER (WHERE call) / count(*) AS pct
                          FROM kept_calls WHERE name LIKE '{like}' {cells_only} GROUP BY ALL),
                 got AS (SELECT column0 AS chrom, column1 AS start, column3 AS pct
                         FROM read_csv('{results}/methylation/run.{ctx}.bedGraph', delim='\t', header=false, types={{'column3': 'DOUBLE'}}))
            SELECT (SELECT count(*) FROM want), (SELECT count(*) FROM got),
                   (SELECT count(*) FROM want w FULL JOIN got g USING (chrom, start)
                    WHERE w.pct IS NULL OR g.pct IS NULL OR abs(w.pct - g.pct) > 0.01),
                   (SELECT list((chrom, start, round(w.pct, 2), round(g.pct, 2)))[:3] FROM want w FULL JOIN got g USING (chrom, start)
                    WHERE w.pct IS NULL OR g.pct IS NULL OR abs(w.pct - g.pct) > 0.01)""")
        report(f"bedGraph {ctx}: sites and levels" + (" (pseudobulk of the cells)" if single_cell else ""), diff[2] == 0,
               f"{diff[1]} sites written, {diff[0]} expected, {diff[2]} differ" + (f"; e.g. (chrom, start, expected, written) {diff[3]}" if diff[2] else ""))


def check_fill_in(con, results, truth, params):
    """qc/meth_cut_distance.tsv against the calls counted here by their nearest cut site, and,
    for reads simulated with a fill-in, that the fill-in bases are where hich drops calls."""
    diff = one(con, f"""
        WITH near AS (
            SELECT c.rowid AS id, split_part(c.cell, ':', 1) AS library,
                   CASE WHEN c.name LIKE 'CpG%' THEN 'CG' ELSE left(c.name, 3) END AS context, c.call,
                   -- the nearest cut; at a tie, the one before the call
                   arg_min(c.pos - s.cut, 2 * abs(c.pos - s.cut) - (c.pos >= s.cut)::INT) AS distance
            FROM all_calls c JOIN cut_sites s ON s.chrom = c.chrom AND abs(c.pos - s.cut) <= 50
            GROUP BY ALL),
             want AS (SELECT library, context, distance, call AS methylated, count(*) AS n FROM near GROUP BY ALL),
             got AS (SELECT * FROM read_csv('{results}/qc/meth_cut_distance.tsv', delim='\t', header=true))
        SELECT (SELECT sum(n) FROM want), (SELECT count(*) FROM want w FULL JOIN got g USING (library, context, distance, methylated)
                                           WHERE w.n IS DISTINCT FROM g.count)""")
    report("QC: calls by distance from the nearest cut site", diff[1] == 0, f"{diff[0]} calls within 50 bp; {diff[1]} counts differ")
    if "fill_in" not in open(f"{truth}/truth_calls.tsv").readline().rstrip("\n").split("\t") or params.get("methylation_fill_in") is not None:
        return
    n, outside = one(con, """
        SELECT count(*), count(*) FILTER (WHERE NOT EXISTS (
            SELECT 1 FROM cut_sites s WHERE s.chrom = t.chrom AND t.pos >= s.cut AND t.pos < s.cut + s.fill))
        FROM truth_calls t WHERE fill_in""")
    report("fill-in bases lie where the filter drops calls", n > 0 and outside == 0,
           f"{n} simulated fill-in calls; {outside} outside the dropped bases")


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:4]))
