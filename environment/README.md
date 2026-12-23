# Captured validation environment · 2026-09-17

`renv.lock` records the installed package closure of the repository installer,
IOBR, ESTIMATE and renv. The observed environment is R 4.6.1 on macOS arm64,
Bioconductor 3.23. IOBR is pinned to its captured GitHub SHA; package versions
and available source SHAs are retained. This captures the environment used for
the scientific repair tests, not a claim that every source will remain
downloadable or that every platform has equivalent binaries.

`ActivePathways` is included as a CRAN dependency for the General
`RUN_REVERSAL_DPM` branch and is recorded in `renv.lock`. The standard installer
installs it with the other CRAN packages. The DPM branch remains opt-in through
the configuration switch.

`coverage.csv` names requested packages missing locally: **dorothea and viper**.
The optional TF branch was not executed or included in the lock. The main
workflow, local topic tests and public/numerical benchmarks were executed with
the installed packages. `sessionInfo.txt` describes the snapshot process; full
analysis-session information accompanies the benchmark evidence.

The notebook harness uses Python 3.11 and `notebook-requirements.txt`. RMarkdown
rendering was exercised with Pandoc 3.10. Quarto was unavailable locally, so its
Rmd twin was rendered. CI tests the supported current R release with the normal
installer, rather than claiming to restore this macOS snapshot on Ubuntu.

## Explicit, isolated restoration

From the repository root, with `renv` and `rprojroot` already available:

```sh
Rscript environment/restore.R /absolute/path/to/new/library
# Or restore exactly a selected package dependency closure:
Rscript environment/restore.R /absolute/path/to/another/new/library limma edgeR
```

The destination must be empty and must not be an active/global library. No
project autoloader or global-library changes are performed. To use a successfully
restored library in a new R session, set `R_LIBS_USER` to its absolute path.
Record external tools and any site-specific compiler flags alongside it.

**Observed restoration limit:** the limma/edgeR subset was actually requested
in a new `/tmp` library. R-Forge index requests initially timed out; the subset
helper now omits that unrelated repository when its package closure does not
contain an R-Forge package. Downloads then progressed, but edgeR source linking
failed because this host's R configuration points to missing
`/opt/gfortran/lib` libraries (`emutls_w`). No global compiler or R installation
was changed. Consequently **a complete isolated restore has not passed**;
the available installed environment passed the analysis checks. See the
[attempt log](../references/validation/2026-09-17-scientific-fixes/environment-restore-attempt.log).
A host with the corresponding R toolchain or matching package binaries is
needed to complete that acceptance step.

`snapshot.R` regenerates the capture from the actual installed libraries without
installing packages. Its repository URLs deliberately specify Bioconductor
3.23; updating to another Bioconductor release requires an intentional change
and new acceptance runs. Regenerating a lock is an environment change.

Package locking does not freeze GO/KEGG services, ortholog mappings, GDC records,
or CIBERSORT/IOBR caches. Use explicit project reference files and record their
hashes. The original Charoentong S6 reference is frozen and checked under
[`RNAseq_lib/resources/`](../RNAseq_lib/resources/charoentong_2017_table_s6.md).
