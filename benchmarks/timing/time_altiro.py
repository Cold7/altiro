"""Step 2 of the timing benchmark: time complete altiro analyses in R and in Python.

Times the six simulated data sets made by make_timing_datasets.py (step 1) and the two example
data sets bundled with altiro. Every analysis runs as its own process (run_one_r.R or run_one_py.py)
with one thread for BLAS and OpenMP, so each measurement uses one processor core. For each run it
records the wall time of the analysis (differential expression and classification with the default
rules, without reading the input or loading the packages), the time of the classification alone,
the wall time of the whole process and its peak resident memory (os.wait4, Linux and macOS).

Before timing, the data sets are checked against reference_sha256.txt, so that every machine times
exactly the same tables. The machine and the software versions are written to system_info.json.

Usage:
    python time_altiro.py [--data timing_data] [--out timing_results] [--repeats 3]
                          [--languages R Python] [--rscript Rscript] [--quick]

Outputs in --out:
    timing_runs.csv     one row per run and repeat
    timing_summary.csv  median over repeats for each data set and language
    system_info.json    processor, memory, operating system and software versions

Requires: Python with altiro and pandas, and R (Rscript) with altiro and DESeq2.
"""
import argparse
import gzip
import hashlib
import json
import os
import platform
import subprocess
import sys
import time
from importlib import metadata

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ONE_THREAD = {k: "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                               "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")}


def check_data(folder):
    ref = dict(reversed(line.split()) for line in open(os.path.join(HERE, "reference_sha256.txt")))
    bad = []
    for name, h in sorted(ref.items()):
        p = os.path.join(folder, name + ".gz") if name.startswith("counts") else os.path.join(folder, name)
        data = gzip.open(p).read() if p.endswith(".gz") else open(p, "rb").read()
        if hashlib.sha256(data).hexdigest() != h:
            bad.append(name)
    return bad


def system_info(rscript):
    info = {"platform": platform.platform(), "machine": platform.machine(),
            "wsl": "microsoft" in platform.release().lower(), "logical_cpus": os.cpu_count(),
            "python": sys.version.split()[0]}
    try:
        info["cpu_model"] = next(l.split(":", 1)[1].strip() for l in open("/proc/cpuinfo") if l.startswith("model name"))
        info["memory_GB"] = round(int(next(l.split()[1] for l in open("/proc/meminfo") if l.startswith("MemTotal"))) / 1024 ** 2, 1)
    except (OSError, StopIteration):
        info["cpu_model"] = platform.processor()
    for pkg in ("altiro", "pydeseq2", "numpy", "pandas", "scipy"):
        try:
            info[f"py_{pkg}"] = metadata.version(pkg)
        except metadata.PackageNotFoundError:
            info[f"py_{pkg}"] = None
    try:
        r = subprocess.run([rscript, "-e", 'cat(R.version.string, as.character(packageVersion("DESeq2")), '
                                           'as.character(packageVersion("altiro")), sep = "\\n")'],
                           capture_output=True, text=True, check=True)
        info["R"], info["r_DESeq2"], info["r_altiro"] = r.stdout.strip().splitlines()
    except (OSError, subprocess.CalledProcessError, ValueError):
        info["R"] = None
    return info


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", default="timing_data", help="output folder of make_timing_datasets.py")
    ap.add_argument("--out", default="timing_results")
    ap.add_argument("--repeats", type=int, default=3, help="runs per data set and language (median reported)")
    ap.add_argument("--languages", nargs="+", default=["R", "Python"], choices=["R", "Python"])
    ap.add_argument("--rscript", default="Rscript")
    ap.add_argument("--quick", action="store_true",
                    help="time only the smallest simulated data set once, to check the installation")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    bad = check_data(a.data)
    if bad:
        sys.exit("These data sets differ from the reference ones, run make_timing_datasets.py again: " + ", ".join(bad))
    print("Data sets checked against reference_sha256.txt.")
    info = system_info(a.rscript)
    json.dump(info, open(os.path.join(a.out, "system_info.json"), "w"), indent=2)
    print(json.dumps(info, indent=2))

    import altiro as alt
    jobs = []
    for nm, label in (("rice_salt", "rice example"), ("ovarian_brequinar", "ovarian example")):
        f = alt.example_files(nm)
        jobs.append((label, str(f["counts"]), str(f["samples"])))
    for s in (12, 48):
        for g in (10000, 20000, 40000):
            jobs.append((f"simulated {g // 1000}k genes, {s} samples",
                         os.path.join(a.data, f"counts_{g}_{s}.tsv.gz"), os.path.join(a.data, f"samples_{s}.tsv")))
    if a.quick:
        jobs = [j for j in jobs if j[0] == "simulated 10k genes, 12 samples"]
        a.repeats = 1
    cmds = {"R": [a.rscript, os.path.join(HERE, "run_one_r.R")], "Python": [sys.executable, os.path.join(HERE, "run_one_py.py")]}
    env = dict(os.environ, **ONE_THREAD)

    rows = []
    for rep in range(1, a.repeats + 1):
        for i, (name, cnt, smp) in enumerate(jobs):
            nsamp = len(pd.read_csv(smp, sep="\t"))
            for lang in a.languages:
                out = os.path.join(a.out, f"run_{lang}_{i}.json")
                t0 = time.perf_counter()
                p = subprocess.Popen(cmds[lang] + [cnt, smp, out], env=env,
                                     stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
                _, status, ru = os.wait4(p.pid, 0)
                wall = time.perf_counter() - t0
                err = p.stderr.read().decode()
                if status != 0:
                    print("FAILED", name, lang, err[-600:])
                    continue
                r = json.load(open(out))
                rss_mb = ru.ru_maxrss / (1024 ** 2 if sys.platform == "darwin" else 1024)
                rows.append(dict(repeat=rep, data=name, language=lang, samples=nsamp,
                                 genes_tested=r["features_tested"], seconds_process=round(wall, 1),
                                 seconds_workflow=round(r["seconds_workflow"], 1),
                                 seconds_classification=round(r["seconds_classification"], 2),
                                 peak_memory_MB=round(rss_mb)))
                print(rows[-1], flush=True)
                pd.DataFrame(rows).to_csv(os.path.join(a.out, "timing_runs.csv"), index=False)

    runs = pd.DataFrame(rows)
    order = {name: i for i, (name, _, _) in enumerate(jobs)}
    summ = (runs.groupby(["data", "language", "samples", "genes_tested"], as_index=False)
                .agg(repeats=("repeat", "count"), seconds_workflow=("seconds_workflow", "median"),
                     seconds_classification=("seconds_classification", "median"),
                     seconds_process=("seconds_process", "median"), peak_memory_MB=("peak_memory_MB", "max")))
    summ = summ.sort_values(["data", "language"], key=lambda c: c.map(order) if c.name == "data" else c)
    summ.to_csv(os.path.join(a.out, "timing_summary.csv"), index=False)
    print(summ.to_string(index=False))


if __name__ == "__main__":
    main()
