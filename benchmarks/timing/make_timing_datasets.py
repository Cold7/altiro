"""Step 1 of the timing benchmark: generate the simulated count tables.

Makes the six data sets of Table 3 of the altiro manuscript: 10,000, 20,000 and 40,000 genes,
each with 12 and 48 samples (3 and 12 replicates per cell of the two-by-two design).
The same files are then timed in R and in Python (step 2, time_altiro.py), so both languages
analyse exactly the same data.

Gene means and dispersions are sampled from the DESeq2 fit of the rice data bundled with altiro
(rice_mean_dispersion.tsv.gz, beside this script, written by benchmarks/simulation/simulation_benchmark.R).
Relative to the control of group A, one tenth of the genes change in A stress, another tenth in
B control and another tenth in B stress, with log2 effects drawn from a normal distribution with
SD 1.5. Counts are negative binomial with the gene dispersion. The seed is fixed (7).

The output is reproducible byte for byte: gzip files carry no time stamp, and the SHA-256 of
every uncompressed table is written to sha256.txt and compared with reference_sha256.txt, the
checksums of the tables timed in the manuscript.

Usage:
    python make_timing_datasets.py [--out timing_data]

Requires Python >= 3.9, numpy and pandas >= 1.5.
"""
import argparse
import gzip
import hashlib
import io
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SIZES = [(g, s) for g in (10000, 20000, 40000) for s in (12, 48)]   # generation order matters (one RNG stream)


def tsv_bytes(df):
    buf = io.StringIO()
    df.to_csv(buf, sep="\t", lineterminator="\n")
    return buf.getvalue().encode()


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default="timing_data", help="output folder (default: timing_data)")
    ap.add_argument("--means", default=os.path.join(HERE, "rice_mean_dispersion.tsv.gz"),
                    help="table of gene means and dispersions (default: the one beside this script)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    md = pd.read_csv(a.means, sep="\t")
    rng = np.random.default_rng(7)
    sums = {}
    for n_genes, n_samples in SIZES:
        r = n_samples // 4
        cells = np.repeat(["A_control", "A_stress", "B_control", "B_stress"], r)
        pick = rng.integers(0, len(md), n_genes)
        mu0, disp = md["mean"].to_numpy()[pick], md["disp"].to_numpy()[pick]
        eff = np.zeros((n_genes, 4))
        k = n_genes // 10
        eff[:k, 1] = rng.normal(0, 1.5, k)            # A stress
        eff[k:2 * k, 2] = rng.normal(0, 1.5, k)       # B control
        eff[2 * k:3 * k, 3] = rng.normal(0, 1.5, k)   # B stress
        mu = mu0[:, None] * 2 ** eff[:, np.repeat(np.arange(4), r)]
        size = 1 / disp[:, None]
        counts = rng.negative_binomial(size, size / (size + mu))
        cdf = pd.DataFrame(counts, index=[f"g{i}" for i in range(n_genes)],
                           columns=[f"s{j}" for j in range(n_samples)])
        sdf = pd.DataFrame({"group": [c[0] for c in cells], "condition": [c[2:] for c in cells]},
                           index=pd.Index([f"s{j}" for j in range(n_samples)], name="sample"))
        cname, sname = f"counts_{n_genes}_{n_samples}.tsv", f"samples_{n_samples}.tsv"
        cb, sb = tsv_bytes(cdf), tsv_bytes(sdf)
        with open(os.path.join(a.out, cname + ".gz"), "wb") as fh, \
                gzip.GzipFile(filename="", mode="wb", fileobj=fh, mtime=0) as gz:
            gz.write(cb)
        with open(os.path.join(a.out, sname), "wb") as fh:
            fh.write(sb)
        sums[cname] = hashlib.sha256(cb).hexdigest()
        sums[sname] = hashlib.sha256(sb).hexdigest()
        print(f"written {cname}.gz ({n_genes} genes, {n_samples} samples)")

    with open(os.path.join(a.out, "sha256.txt"), "w") as fh:
        for k in sorted(sums):
            fh.write(f"{sums[k]}  {k}\n")

    ref = {}
    with open(os.path.join(HERE, "reference_sha256.txt")) as fh:
        for line in fh:
            h, name = line.split()
            ref[name] = h
    bad = [k for k in sorted(ref) if sums.get(k) != ref[k]]
    print(f"numpy {np.__version__}, pandas {pd.__version__}")
    if bad:
        print("WARNING: these tables differ from the ones timed in the manuscript:", ", ".join(bad))
        print("The design and sizes are the same, but the random numbers differ (another numpy version?).")
        sys.exit(1)
    print("All tables are identical to the ones timed in the manuscript (SHA-256 checked).")


if __name__ == "__main__":
    main()
