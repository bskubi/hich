"""Run hich on the test datasets and check the results.

    python tests/run.py [NAME ...]        all datasets in tests/datasets.yaml if none are named
    python tests/run.py --quick           the quick tier (datasets marked quick: true)

Run it from the development environment (docs/development.md), which has every tool on the
PATH. Everything it writes goes under tests/work/, or the folder HICH_TEST_WORK names:

  reference/   the simulated reference and every index, built once
  data/NAME/   simulated reads and truth tables, built once per dataset
  runs/NAME/   the sample sheet, params file, pipeline run and its results
"""

import os
import shutil
import subprocess
import sys
from pathlib import Path

import yaml

TESTS = Path(__file__).resolve().parent
REPO = TESTS.parent
WORK = Path(os.environ.get("HICH_TEST_WORK") or TESTS / "work").resolve()
REF = WORK / "reference"


def sh(cmd, cwd=None, log=None):
    out = subprocess.run(cmd, shell=True, cwd=cwd, capture_output=True, text=True)
    if log:
        Path(log).write_text(out.stdout + out.stderr)
    return out


def build_reference():
    fasta = REF / "ref.fa"
    # Every reference file beside the FASTA, under the names hich looks for.
    if not (REF / "ref.fa.aref").exists():
        run_steps([f"python {TESTS}/sim/simulate.py reference {REF}",
                   f"samtools faidx {fasta}",
                   f"alnbase index {fasta} {REF}/ref.fa.aref"])
    # bwa-mem3's index with the methylation index (--meth also writes the plain one).
    if not (REF / "ref.fa.meth.bwt.2bit.64").exists():
        run_steps([f"bwa-mem3 index --meth {fasta}"])
    # minibwa's, for the aligner: minibwa datasets.
    if not (REF / "ref.fa.meth.mbw").exists():
        run_steps([f"minibwa index --meth {fasta}"])


def run_steps(steps):
    for step in steps:
        out = sh(step)
        if out.returncode:
            sys.exit(f"reference: '{step}' failed:\n{out.stderr[-2000:]}")



def simulate(name, spec, defaults):
    data = WORK / "data" / name
    if (data / "truth_calls.tsv").exists():
        return data
    sim = {**defaults["sim"], **spec["sim"]}
    args = []
    for k, v in sim.items():
        flag = "--" + k.replace("_", "-")
        if v is True:
            args.append(flag)
        elif v is not False:
            args += [flag, str(v)]
    out = sh(f"python {TESTS}/sim/simulate.py reads {REF}/ref.fa {data} {' '.join(args)}")
    if out.returncode:
        sys.exit(f"{name}: simulation failed:\n{out.stderr[-2000:]}")
    return data


def sample_sheet(run, data, spec, endedness, runs):
    rows = []
    aligned = None
    if "input" in spec:
        aligned = WORK / "runs" / spec["input"]["bam_from"] / "results" / "bam" / "run.bam"
        if "cram" in spec["input"]:
            # As a CRAM: `reference` (reads stored against the FASTA) or `no_ref` (sequences stored).
            cram = run / "lib1.cram"
            option = "--output-fmt-option no_ref=1" if spec["input"]["cram"] == "no_ref" else ""
            out = sh(f"samtools view -C -T {REF / 'ref.fa'} {option} -o {cram} {aligned}")
            if out.returncode:
                sys.exit(f"CRAM: {out.stderr[-2000:]}")
            aligned = cram
    if spec.get("sheet") == "generated":
        # Written by `hich samplesheet` from the reads' folder (or the aligned file, whose read
        # groups name two libraries, so it is given one).
        library = "--library lib1" if aligned else "--pattern '{library}_L{lane}_R{read}.fastq.gz'"
        out = sh(f"hich samplesheet {aligned or data} {library} -o {run / 'samples.tsv'} --force "
                 f"--reference {REF / 'ref.fa'}",
                 log=run / "samplesheet.out")
        if out.returncode:
            sys.exit(f"hich samplesheet failed:\n{out.stderr[-2000:]}")
        return
    if aligned:
        rows.append({"library": "lib1", aligned.suffix[1:]: str(aligned)})
    else:
        for r1 in sorted(data.glob("*_R1.fastq.gz")):
            library = r1.name.split("_")[0]
            r2 = r1.with_name(r1.name.replace("_R1.", "_R2."))
            if spec.get("interleaved"):
                inter = run / r1.name.replace("_R1.", "_interleaved.")
                sh(f"seqtk mergepe {r1} {r2} | gzip -1 > {inter}")
                rows.append({"library": library, "fastq1": str(inter), "interleaved": "true"})
            elif r2.exists() and endedness == "paired":
                rows.append({"library": library, "fastq1": str(r1), "fastq2": str(r2)})
            else:
                rows.append({"library": library, "fastq1": str(r1)})
    columns = sorted({k for row in rows for k in row}, key=["library", "fastq1", "fastq2", "interleaved", "bam", "cram"].index)
    names = [spec.get("rename_columns", {}).get(c, c) for c in columns]
    with open(run / "samples.tsv", "w") as f:
        f.write("\t".join(names) + "\n")
        for row in rows:
            f.write("\t".join(row.get(c, "") for c in columns) + "\n")


def run_dataset(name, spec, catalog):
    defaults = catalog["defaults"]
    source = spec.get("data", name)
    data = simulate(source, catalog["datasets"][source], defaults)
    if "input" in spec and not (WORK / "runs" / spec["input"]["bam_from"] / "results" / "bam" / "run.bam").exists():
        run_dataset(spec["input"]["bam_from"], catalog["datasets"][spec["input"]["bam_from"]], catalog)

    if "cache_from" in spec and not (WORK / "runs" / spec["cache_from"] / "reference_cache").exists():
        run_dataset(spec["cache_from"], catalog["datasets"][spec["cache_from"]], catalog)

    run = WORK / "runs" / name
    run.mkdir(parents=True, exist_ok=True)
    # The reference cache: the run's own, emptied first, so that what a run builds does not
    # depend on the runs before it; or another run's (`cache_from`), to test reusing it.
    if "cache_from" in spec:
        cache = WORK / "runs" / spec["cache_from"] / "reference_cache"
    else:
        cache = run / "reference_cache"
        shutil.rmtree(cache, ignore_errors=True)
    # Results go to Nextflow's default output directory, `results` in the run directory.
    params = {
        "input": "samples.tsv",
        "reference_fasta": str(REF / "ref.fa"), "reference_cache": str(cache),
        "methylation_contexts": ["CG", "CH"],
        "mcool_resolutions": [1000, 10000, 100000], "scool_resolutions": [100000, 500000],
        **spec["params"],
    }
    if spec.get("reference") == "fasta":
        # Only the FASTA, in a folder of its own: hich builds every other reference file.
        ref = run / "ref"
        ref.mkdir(exist_ok=True)
        if not (ref / "ref.fa").exists():
            (ref / "ref.fa").write_bytes((REF / "ref.fa").read_bytes())
        params["reference_fasta"] = str(ref / "ref.fa")
    if params["mode"] == "single_cell":
        params.setdefault("hook", spec.get("hook", "read_name"))   # a built-in hook
        # Every barcode is a cell unless a dataset says otherwise (a null keeps hich's default).
        params = {"cells_min_reads": 1, **params}
    if params.get("mask"):
        params["mask"] = str(TESTS / params["mask"])
    if params.get("cells_barcodes"):
        params["cells_barcodes"] = str(TESTS / params["cells_barcodes"])
    # An explicit null means "unset": leave it out of the params file.
    params = {k: v for k, v in params.items() if v is not None}
    with open(run / "run.yaml", "w") as f:
        yaml.safe_dump(params, f, sort_keys=False)
    # The endedness the reads were simulated with, when the params leave it to hich to find.
    endedness = params.get("endedness") or catalog["datasets"][source]["sim"].get("endedness", "paired")
    sample_sheet(run, data, spec, endedness, WORK / "runs")

    # Outputs of an earlier run must not stand in for this one's: -resume needs the work
    # directory, not the published results.
    shutil.rmtree(run / "results", ignore_errors=True)
    out = sh(f"nextflow run {REPO} -params-file run.yaml -profile small -resume -ansi-log false", cwd=run,
             log=run / "nextflow.out")
    text = out.stdout + out.stderr
    if "expect_failure" in spec:
        ok = out.returncode != 0 and spec["expect_failure"] in text
        print(f"  {'PASS' if ok else 'FAIL'}  stops with \"{spec['expect_failure']}\"")
        return ok
    if out.returncode:
        print("  FAIL  pipeline run; see", run / "nextflow.out")
        print("\n".join(l for l in text.splitlines() if "ERROR" in l or "hich:" in l)[:1500])
        return False
    if "expect_output" in spec:
        ok = spec["expect_output"] in text
        print(f"  {'PASS' if ok else 'FAIL'}  prints \"{spec['expect_output']}\"")
        if not ok:
            return False
    if "expect_task_log" in spec:
        ok = any(spec["expect_task_log"] in f.read_text() for f in (run / "work").glob("*/*/.command.err"))
        print(f"  {'PASS' if ok else 'FAIL'}  a task logs \"{spec['expect_task_log']}\"")
        if not ok:
            return False
    check = subprocess.run([sys.executable, str(TESTS / "check.py"), str(run / "results"), str(data),
                            str(run / "run.yaml")], capture_output=True, text=True)
    print(check.stdout.rstrip())
    if check.returncode and check.stderr:
        print(check.stderr[-1500:])
    return check.returncode == 0


def main(names):
    catalog = yaml.safe_load(open(TESTS / "datasets.yaml"))
    if names == ["--quick"]:
        names = [name for name, spec in catalog["datasets"].items() if spec.get("quick")]
    names = names or list(catalog["datasets"])
    build_reference()
    results = {}
    for name in names:
        print(f"== {name}")
        results[name] = run_dataset(name, catalog["datasets"][name], catalog)
    print(f"\n{sum(results.values())}/{len(results)} datasets pass")
    for name, ok in results.items():
        if not ok:
            print(f"  failed: {name}")
    return 0 if all(results.values()) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
