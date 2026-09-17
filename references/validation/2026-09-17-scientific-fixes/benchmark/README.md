# Scientific calibration benchmark

Simulation truth: independent negative-binomial genes; 20% condition effects, balanced up/down, |log2FC|=1.
Baseline mean is log-normal (median100, logSD1); dispersion median0.1/logSD0.3; library factors logSD0.25.
Batch scenario additionally has 40% batch effects +/-0.75, with condition/batch partly confounded but identifiable.
Calls use padj<0.05 without a post hoc fold-change threshold. Each method uses its documented prefilter/normalization.
Mean FDP estimates FDR for these simulated populations. Power denominator includes all simulated true signals.
Directional FDP includes null discoveries and wrong-sign true discoveries; direction accuracy concerns called true signals only.
Zero-discovery FDP is zero by definition. Undefined direction accuracy is omitted with replicate count reported.
95% Monte Carlo intervals are t intervals for replicate means, clipped to [0,1]; small replication yields imprecise estimates.
Degenerate intervals (e.g. all directions correct) do not prove zero population error. Individual FDP>.05 is not a failed test.
These NB settings do not establish universal calibration: no gene correlation, outliers, hidden covariates, repeated measures or compositional shifts.
Pasilla is only a public numerical-agreement reference, comparing independently fitted helper/native DESeq2 models.
The DESeq2 extdata provide no biological ground truth; numerical agreement is not independent biological validation.
No ORA/GSEA/GSVA/TF/TME, WGCNA or survival calibration is claimed by this benchmark.
backend_source/ preserves the exact helpers used; source hashes, seeds, parameters and session versions accompany the results.
Elapsed wall time: 142.11 seconds.
