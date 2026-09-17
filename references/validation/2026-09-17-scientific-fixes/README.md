# Scientific repair acceptance evidence

See [the repair assessment](../../SCIENTIFIC_REPAIR_2026-09-17.md) for scope,
interpretation and remaining limits. The earlier audit directory is retained
unchanged as evidence of the pre-repair findings.

- `unit-tests.log`: final full suite, 1,680 PASS / 0 FAIL / 4 WARN / 0 SKIP.
- `syntax-validation.log`: 10 notebooks and 20 shared R files parse successfully.
- `integration*.log`, workflow and ORA tables: real clean-kernel General notebook,
  CLI, HTML rendering, zero-result derivative and relocated delivery verification.
- `notebook-warnings.csv`: captured notebook warnings, including external plotting
  deprecations and limitations of the deliberately small enrichment fixture.
- `general-tme-independent-lm.*`: real score-statistics closure versus independent
  OLS. `paired-batch-independent-review.R` additionally checks ordering and pairing.
- `benchmark/`: 100 simulations per scenario (600 fits), public pasilla numerical
  agreement, parameters, versions, hashes and exact loaded helper snapshots.
- `environment-*.log`: installed-package snapshot and attempted fresh subset
  restoration; the latter failed on a missing system Fortran runtime.
- `source-checksums.tsv`: source/reference hashes at final acceptance.

No real project's data or outputs were overwritten. Absolute `/tmp` and local
repository paths in logs identify the original execution locations; tests and
benchmarks can be rerun using the tracked scripts with new output directories.
The full temporary integration project, executed notebook, draft HTML, PDFs and
all result tables were retained at the path printed in `integration.log`; they
are not all duplicated in Git. Only representative reviewed previews are kept.
