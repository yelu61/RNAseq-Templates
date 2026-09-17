# Real-project Output Layout

## Recommended production model

Use `bulk-rnaseq-analysis` to inspect the input scale, sample design, and
research question, then select the backend and create a project-specific
configuration. General's notebook is the interactive interface; its CLI runs
the same 14 stages in batch. Both produce formal runs under the
[General workflow contract](GENERAL_WORKFLOW.md). The other five topic
notebooks/runners retain their existing interfaces; their parity has not been
unified by this General change.

Keep two explicit output layers:

```text
workflows/bulk-rnaseq/             new v2 workflow-owned source
  config/ scripts/ notebooks/     configuration, custom methods, interactive source
analysis/
  runs/<run_id>/                  complete backend-native run bundle
    0-Config/ 1-DEG/ 2-GSEA/ 3-Visualization/ 4-TME/
    Analysis_summary.txt sessionInfo.txt run_manifest.csv
    workflow_state.rds workflow_status.csv     General saved state/status
  runs/<derivative_id>/            changed downstream stages and parent lineage
  runs/RUN_REGISTRY.csv           rebuilt index; duplicate/lifecycle overview
results/                          independently shareable General delivery
  README.html MANIFEST.tsv
  00_report/provenance/
  01_qc/ 02_degs/ 03_ORA/ 04_GSEA/ 05_custom_genes/
    tables/ figures/              matching threshold names where applicable
```

All six production runners write the listed config snapshot, summary,
`sessionInfo.txt`, and `run_manifest.csv`. The native run bundle preserves completeness and reproducibility. `results/`
contains the complete standard module outputs plus source/checksum records;
the reviewed narrative can emphasize selected findings. Do not force a choice
between a concise report and complete deliverable tables/figures. Existing
projects keep their established configuration locations without automatic
migration.

New native schema-v2 records include `path_base=run`: input/reference paths
resolve against that native run, not the project root. Delivery `MANIFEST.tsv`
paths resolve against `results/`, while `source_path` belongs to its named
source run. The skills registration bridge checks these bases and hashes.

## Why `notebooks/` becomes messy

Relative paths such as `./1-DEG` or `./3-Visualization` resolve against the
process working directory, not the notebook file's conceptual role. If a
notebook is executed while the working directory is `notebooks/`, hundreds of
tables and figures are created beside the notebook. Adding a later curated
`results/` layer then appears to duplicate the analysis.

Avoid this by setting one explicit run root before execution, verifying it in
the first cell, and never treating `notebooks/` as an output root. A notebook
copied into a project remains the interactive source, while General notebook
and CLI outputs both belong in `analysis/runs/<run_id>/`. A saved-state
derivative has a separate ID and contains only changed downstream stages.
The optional RunReview notebook is not required to make a notebook run formal.

## Ownership and duplication rules

- One canonical analysis source per artifact. Physical delivery copies are
  expected and carry source/checksum records; recipients must not need a
  symbolic link into `analysis/runs/`. Do not edit delivery copies independently.
- Use meaningful derivative IDs and register their parent, checksum and change
  reason. The current delivery index should spare readers from searching a
  sequence of unexplained `v1`, `v2` folders.
- PNG report previews are derived assets; PDF/SVG files are figure masters.
- Never overwrite a completed run. Use a new `run_id` and record backend
  revision, configuration hash, input checksums, session information, and
  worktree state. Runners reject existing native artifacts before writing; this
  does not lock against concurrent jobs or later manual edits. Require a fresh
  directory and archive the finalized bundle after report/figure review.
- Classify each run as `candidate`, `canonical`, `sensitivity`, `repro_check`
  or `superseded`; record its parent and concise change note. Rebuild
  `RUN_REGISTRY.csv` from per-run manifests after batch execution. A candidate
  duplicate requires complete schema-v2 input/reference inventories and matching
  analysis, backend and runtime signatures. `run_inputs.csv` hashes declared
  auxiliary files; `run_runtime.csv` records R/packages. Unknown references,
  missing checksums and old schemas block grouping. This is not proof of
  identical results: custom inputs still need project-level provenance. Do not
  prune from `duplicate_of` alone. The manifest also records backend revision and dirty
  state. Within one duplicate family, a full canonical run is preferred as the
  retained owner;
  other rows point to it through `duplicate_of`.
- Retention is explicit and non-destructive: canonical runs stay `full`;
  sensitivity runs may become `slim`; superseded or exact reproducibility
  copies may become `metadata_only` only after curated provenance points to a
  retained owner. The template never prunes automatically.
- Separate exhaustive diagnostic plots from manuscript-facing primary figures.
  A figure manifest should record role, source table, dimensions, format, and
  QA status.

## Export and share General results

Run `tools/export_results.R RUN_DIR RESULTS_DIR [DERIVATIVE_DIR]` or use
`export_results(run_dir, output_dir, derivative_dir = NULL, layout = NULL)`. The exporter
requires completed `finalize`, resolved stage statuses and no failed/incomplete
ORA jobs. An absent/empty destination is accepted; a lone ordinary `README.md`
from project scaffolding is preserved byte-for-byte. Other populated
destinations and symbolic links are refused.

The generated `README.html` navigates copied physical files. `MANIFEST.tsv`
identifies each file's module, threshold, stage, source run/path and checksum.
For a derivative, its parent state must match; recomputed stages replace old
artifacts as a group, so removed tiers and empty recalculations do not retain
stale plots. Copy the whole delivery folder for sharing. Original HTML/Rmd and
model caches are excluded; a project narrative report needs its own reviewed,
self-contained package. These rules describe new General runs with recorded
status, not automatic certification of legacy or topic runs.

## Lesson from `202607XXR_RPE`

The project is scientifically coherent and its curated `results/` layer is
well organized. The apparent disorder comes from historical layering: the
General notebook first generated a complete native bundle under `notebooks/`;
project scripts later read that bundle and built a cleaner `results/` package.
Some root-level PDFs are compatibility copies, while `report_assets/` contains
intentional HTML previews. The problem is therefore output ownership and
naming—not a broken differential-analysis design.

For future projects, declare the native run and physical delivery layers from
day one, regardless of whether General is executed through notebook or CLI.
