# Timing benchmark

Measures the wall time and peak memory of complete altiro analyses in R and in Python
(Table 3 and Table S16 of the altiro manuscript). The data and the measurement are two separate steps,
so that R and Python, and any two machines, time exactly the same tables.

| step | script | what it does |
|---|---|---|
| 1 | `make_timing_datasets.py` | writes six simulated count tables (10,000, 20,000 and 40,000 genes; 12 and 48 samples) and checks them against `reference_sha256.txt` |
| 2 | `time_altiro.py` | times every data set in R and in Python, each run in its own process on one core, and records the machine and software versions |
| | `run_one_r.R`, `run_one_py.py` | one analysis in one language, called by `time_altiro.py` |

The simulated tables are reproducible byte for byte. Gene means and dispersions come from the DESeq2 fit
of the bundled rice data (`rice_mean_dispersion.tsv.gz`, made by `../simulation/simulation_benchmark.R`),
the seed is fixed, and the gzip files carry no time stamp. They were checked to be identical with numpy 1.26
and 2.5, pandas 2.2 and 3.0, and Python 3.11 and 3.13.

## Environment

`environment.yml` creates a conda environment with R and Python and the versions used in the manuscript
(R 4.5.3, DESeq2 1.50.2, PyDESeq2 0.5.4). Every package comes prebuilt, so nothing is compiled. altiro is then
installed into it from the cloned repository:

```bash
git clone https://github.com/Cold7/altiro.git
cd altiro
mamba env create -f benchmarks/timing/environment.yml      # or: conda env create -f ...
conda activate altiro-bench
pip install --no-deps ./python
R CMD INSTALL r-package
python -m pytest python/tests -q                          # package tests, Python
Rscript -e 'testthat::test_local("r-package")'            # package tests, R
```

## Run

With altiro installed in Python and in R (the environment above, or see the main README):

```bash
cd benchmarks/timing
python make_timing_datasets.py --out timing_data            # step 1, a few seconds
python time_altiro.py --data timing_data --quick            # check the installation, about 1 minute
python time_altiro.py --data timing_data --out timing_results --repeats 3   # step 2
conda env export > timing_results/environment_used.yml     # exact versions of the run
```

With `--repeats 3` the full run takes about three times as long as one pass; one pass took 18 minutes on one
core of a 2.1 GHz Intel Xeon. Close other heavy programs while it runs. On WSL, work in the Linux file
system (for example `~/altiro`), not under `/mnt/c`, which is much slower.

## Outputs (in `--out`)

- `timing_runs.csv`: one row per data set, language and repeat
- `timing_summary.csv`: median wall time over repeats and maximum peak memory
- `system_info.json`: processor, memory, operating system, and versions of R, DESeq2, PyDESeq2 and altiro

`seconds_workflow` is the time of `altiro()` in R or `run_altiro()` in Python (differential expression and
classification with the default rules), without reading the input or loading the packages.
`seconds_classification` is the classification alone and `seconds_process` the whole process.
