# Benchmarks

Scripts behind the benchmark results of the altiro manuscript. They are not part of the packages.

- `simulation/simulation_benchmark.R`: simulated data of known truth (two groups, two conditions, and two
  species with orthologs of different length), their analysis with altiro and every performance measure
  (Table 2, Fig. 4, Figs. S7 and S8, Tables S11 to S13 and the simulation part of Table S17). Run with `Rscript simulation_benchmark.R`.
  With R 4.5.3, DESeq2 1.50.2 and altiro 0.7.1 it reproduces the published results exactly.
- `timing/`: computing time and memory in R and Python (Table 3, Table S16). See `timing/README.md`.
