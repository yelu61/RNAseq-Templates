# Statistical calibration benchmark

Run separately from the unit suite:

```sh
Rscript tests/benchmark_science.R --replicates 20 --genes 1000 \
  --seed 20260917 --out-dir /tmp/rnaseq-science-benchmark
```

The output directory must be new or empty. No packages are installed and no
network retrieval is required. The benchmark requires the analysis packages
already used by this repository and the two pasilla files bundled with DESeq2.

The three repeated negative-binomial scenarios cover balanced groups,
unbalanced groups and identifiable partial batch confounding. The script uses
the actual DESeq2 and limma-voom helpers, with known simulated null/non-null
genes, and reports false discovery proportion, power and direction accuracy
per replicate plus Monte Carlo intervals. Differential-expression calls use
adjusted P < 0.05 without a separate effect-size filter. Simulated FDP variability
is evidence to inspect, not a unit-test failure criterion.

The public pasilla check independently fits `~ type + condition` through the
helpers and native DESeq2 calls, then compares raw statistics and ashr shrinkage
values. It records file hashes, package versions, model and sample alignment.
This is a numerical consistency reference: the dataset supplies no biological
ground truth and cannot establish true-positive or false-positive discoveries.

`simulation_replicates.csv`, `simulation_summary.csv`,
`pasilla_numeric_agreement.csv` and the output `README.md` contain the results
and limits. Exact helper sources are copied alongside hashes because the
working tree may change during development. Twenty replicates remain a small
calibration exercise, and these simple count-generating models do not cover
correlated genes, hidden confounding, outliers, repeated measures, broad
composition changes or the downstream pathway/network/survival modules.
