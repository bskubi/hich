"""How each hich step scales with CPUs: run a whole hich run at several CPU levels and compare.

    python tests/scaling.py run.yaml OUT_DIR --cpus 1,2,4,8,16 [-c site.config]

For each level N, hich runs from scratch in OUT_DIR/cN with every process given N CPUs and
one task at a time (`executor.queueSize = 1`), so tasks never compete and each one's time is
its own. `alnbase query` writes CPUs x alnbase_shards_per_worker partitions, and the steps
after it run once per partition, so the shards per worker are set to keep the same number of
partitions at every level (twice the highest level): the per-partition steps then do the same
work at every level. The levels must divide that number (powers of two do). Memory stays as nextflow.config (and any -c config) sets it. Nextflow's trace
(raw numbers) is kept in OUT_DIR/cN/trace.tsv.

Run it where the numbers will be used: a cluster node allocated whole (inside the job,
with the local executor) or an unshared workstation. A laptop that throttles its CPU, or a
machine shared with other work, gives speedups that say more about the machine than about
hich. Use a few million read pairs: at a few hundred thousand, fixed costs (loading an
index, starting DuckDB) hide the scaling.

Writes:
  OUT_DIR/tasks.tsv    every task at every level: process, cpus, wall s, CPU s, peak RSS MB
  OUT_DIR/scaling.tsv  per process and level: summed wall time, speedup and efficiency against
                       the lowest level, peak RSS
  OUT_DIR/summary.tsv  per process: the serial fraction s of Amdahl's law fitted to its times
                       (T(N) = T1 * (s + (1 - s) / N)), the knee (the largest N whose
                       efficiency is still >= 0.7), and peak RSS at the lowest and highest
                       level. Steps whose time does not fall with N show s near 1 and a knee
                       at the lowest level: give them few CPUs.
"""

import argparse
import subprocess
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parent.parent
EFFICIENT = 0.7


def run_level(params, out, n, configs, partitions):
    run = out / f"c{n}"
    run.mkdir(parents=True, exist_ok=True)
    (run / "scaling.config").write_text(f"""// tests/scaling.py: {n} CPUs per process, one task at a time.
executor {{ cpus = {n}; queueSize = 1 }}
process {{ cpus = {n}; resourceLimits = [cpus: {n}] }}
trace {{
    enabled = true; overwrite = true; raw = true; file = 'trace.tsv'
    fields = 'task_id,process,name,status,cpus,realtime,%cpu,peak_rss'
}}
""")
    extra = " ".join(f"-c {Path(c).resolve()}" for c in configs)
    cmd = (f"nextflow run {REPO} -params-file {Path(params).resolve()} {extra} -c scaling.config "
           f"--alnbase_shards_per_worker {partitions // n} -output-dir results -ansi-log false")
    print(f"== {n} CPUs: {run}", flush=True)
    done = subprocess.run(cmd, shell=True, cwd=run, capture_output=True, text=True)
    (run / "nextflow.out").write_text(done.stdout + done.stderr)
    if done.returncode:
        sys.exit(f"the run with {n} CPUs failed; see {run / 'nextflow.out'}")
    t = pd.read_csv(run / "trace.tsv", sep="\t")
    t = t[t.status.isin(["COMPLETED", "CACHED"])]
    return pd.DataFrame({
        "process": t.process.str.split(":").str[-1], "task": t.name, "cpus": n,
        "wall_s": t.realtime / 1000,
        "cpu_s": t.realtime / 1000 * t["%cpu"].astype(float) / 100,
        "peak_rss_mb": t.peak_rss / 2**20})


def amdahl(levels, times):
    """The serial fraction s that best fits T(N) = T1 * (s + (1 - s) / N), by least squares
    over s in [0, 1], T1 taken from the lowest level."""
    n0, t0 = levels[0], times[0]
    best = None
    for i in range(101):
        s = i / 100
        t1 = t0 / (s + (1 - s) / n0)        # one CPU's time implied by the lowest level and s
        err = sum((t1 * (s + (1 - s) / n) - t) ** 2 for n, t in zip(levels, times))
        if best is None or err < best[1]:
            best = (s, err)
    return best[0]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("params", help="the run's params file (input, reference, assay, ...)")
    p.add_argument("out", help="output folder; one subfolder per CPU level")
    p.add_argument("--cpus", default="1,2,4,8", help="comma-separated CPU levels [1,2,4,8]")
    p.add_argument("-c", dest="configs", action="append", default=[],
                   help="a Nextflow config to add, e.g. memory for your machine (repeatable)")
    a = p.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    levels = sorted(int(x) for x in a.cpus.split(","))
    partitions = 2 * levels[-1]
    if any(partitions % n for n in levels):
        sys.exit(f"every level must divide {partitions} (twice the highest), to keep the "
                 "number of partitions the same: use powers of two")

    tasks = pd.concat([run_level(a.params, out, n, a.configs, partitions) for n in levels])
    tasks.to_csv(out / "tasks.tsv", sep="\t", index=False)

    per = (tasks.groupby(["process", "cpus"])
           .agg(tasks=("task", "count"), wall_s=("wall_s", "sum"), cpu_s=("cpu_s", "sum"),
                peak_rss_mb=("peak_rss_mb", "max"))
           .reset_index())
    base = per[per.cpus == levels[0]].set_index("process")
    per["speedup"] = per.apply(lambda r: base.wall_s[r.process] / r.wall_s if r.wall_s else float("nan"), axis=1)
    per["efficiency"] = per.speedup * levels[0] / per.cpus
    per.round(3).to_csv(out / "scaling.tsv", sep="\t", index=False)

    rows = []
    for process, g in per.sort_values("cpus").groupby("process"):
        g = g[g.wall_s > 0]
        if len(g) < 2:
            continue
        good = g[g.efficiency >= EFFICIENT].cpus
        rows.append({
            "process": process,
            "wall_s_at_lowest": round(g.wall_s.iloc[0], 1),
            "wall_s_at_highest": round(g.wall_s.iloc[-1], 1),
            "speedup_at_highest": round(g.speedup.iloc[-1], 2),
            "serial_fraction": amdahl(list(g.cpus), list(g.wall_s)),
            "knee_cpus": int(good.max()) if len(good) else levels[0],
            "peak_rss_mb_lowest": round(g.peak_rss_mb.iloc[0]),
            "peak_rss_mb_highest": round(g.peak_rss_mb.iloc[-1]),
        })
    summary = pd.DataFrame(rows).sort_values("wall_s_at_lowest", ascending=False)
    summary.to_csv(out / "summary.tsv", sep="\t", index=False)
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
