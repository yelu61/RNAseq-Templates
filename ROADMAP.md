# RNAseq-Templates Roadmap

## Status

This project provides production-oriented bulk RNA-seq analysis templates with
a shared R helper library (`RNAseq_lib/`). General's notebook is the preferred
interactive entry and its CLI calls the same stage implementation for batch
execution. Every template — General plus the five topic templates — ships
a `config.R` + `run_analysis.R` + `visualize_results.R` runner under
`templates/`, the core pipeline and six topic templates are functional, and all
helper modules have unit tests. `tools/notebook_to_runner.R` converts a
notebook's parameter cell into a `config.R` + runner draft.

**Released version: v0.11.1** (see [CHANGELOG.md](CHANGELOG.md)). The released
`v0.11.x` baseline remains feature-frozen. Development now includes the
user-approved General workflow integration below; it has not been tagged or
released as part of that baseline.

The [freeze audit](references/FREEZE_AUDIT.md) records the original defects,
maintenance corrections and post-fix validation. No new analysis modules were
added. Project-level scientific acceptance and environment restoration remain
separate from backend acceptance.

- [x] Correct WGCNA module/eigengene mapping, hub uniqueness and missing-trait sample counts.
- [x] Route human/mouse native CIBERSORT against matching original-species references.
- [x] Use actual ssGSEA and gate native/IOBR comparisons on matching reference and preprocessing.
- [x] Record auxiliary/reference checksums and runtime signatures; unknown/old manifests cannot prove duplicates.
- [x] Reject reused run directories before output writes across all six runners.
- [x] Apply limma `MIN_SAMPLE_FRAC` with documented edgeR-only compatibility mode.
- [x] Preserve GSEA test identities and quality, filter on actual overlap and separate FDR significance from ranking.
- [ ] For each real project, verify its restorable environment and the optional/network paths it actually needs.

Historical affected outputs must be recomputed or explicitly superseded; never
rewrite old run bundles or infer scientific approval from a passing test suite.

## Workflow integration — 2026-09-07

**Status: implemented and locally validated; unreleased.** The
[integration audit](references/WORKFLOW_INTEGRATION_AUDIT.md) records the
pre-change findings. Packages A–F below are complete for General and the two
installed skills. See the [workflow contract](references/GENERAL_WORKFLOW.md)
and [execution evidence](references/validation/2026-09-07-workflow/README.md).
The other five templates passed regression demos; their execution interfaces
have not been unified. Real-project migration and scientific acceptance remain
outside this implementation. No version bump or release has been made.

### Scope and ownership

- Start with General. The other five templates receive regression coverage for
  shared changes; do not rewrite all six workflows simultaneously.
- Make the complete General notebook the preferred human-facing entry for this
  user's workflow; retain CLI for batch execution. Both must use the same
  implementation and satisfy the same execution/output checks.
- Deliver all configured standard outputs in a self-contained, module-oriented
  `results/` package. Keep the narrative report selective and evidence-backed.
- RNAseq-Templates owns analysis stages, threshold expansion, output status,
  replotting and export. `bulk-rnaseq-analysis` owns study interpretation,
  configuration, execution selection and domain acceptance.
  `manage-research-project` owns project roots, source protection, generic
  lineage, current-result indexing and archival.
- Upstream-Pipelines stays upstream. ZJF and its edited copy are read-only
  regression/layout references during backend development; historical project
  migration is a separate later operation.

### Ordered work packages

| Package | Work and owner | Observable completion |
|---|---|---|
| A — acceptance contract | Joint: freeze the configured module/contrast/threshold/output matrix, notebook/CLI roles, module delivery tree and change-impact rules using existing contracts | One consistent expected behavior, with legacy compatibility stated; no duplicate new governance layer |
| B — correctness repairs | Backend: inherit pairing/comparisons/test settings in all analysis/review/replot entry points; distinguish marked all-gene tables from filtered DEG exports; preserve empty/failed/not-applicable ORA states | Small paired/unpaired and empty-result fixtures pass; changing the entry point cannot silently change the test |
| C — common General execution | Backend: extract existing stages once, make notebook cells and CLI call them, complete all threshold-dependent outputs, expose supported saved-result operations | Clean-kernel notebook and CLI agree numerically and in output coverage; adding a DEG threshold does not refit the model or repeat threshold-independent work |
| D — complete delivery | Backend: implement one manifest-driven module exporter and report navigation; align table/figure threshold names; retain provenance and all resources needed for sharing | Copy results alone to a new directory and verify every required file/reference; no per-project curation script is needed for standard outputs |
| E — skill alignment | Skills: update instructions, references, generated templates, relevant executable helpers and tests together; bridge native metadata into project records | A newly scaffolded project permits validated notebook production, respects the selected result layout, and records runs without hand-written project glue |
| F — integrated acceptance | Both repositories: run focused tests, complete required suites, then exercise a disposable project from inputs to delivery through each entry | All acceptance scenarios below pass; package-level evidence states exactly what ran and what remains unverified |

Package A is a short design checkpoint. Reproduce only the known problematic
branches and inspect their consumers before B; do not defer all fixes until a
new exhaustive review. Draft the skill contract in A, but enable instructions
for new backend capabilities only after C/D are available and verified.

### RNAseq-Templates change map

1. **Statistics and export contracts:** `RNAseq_lib/deg_utils.R`,
   `enrichment_utils.R`, `pathway_utils.R`, `plot_utils.R`, plus their callers.
   Add filtered DEG exports with unambiguous names while retaining an explicit
   all-gene/marked-table contract and readers for historical bundles. Empty
   tables must retain schemas and work in Excel. Do not feed filtered-only
   tables to consumers that need the full testing universe.
2. **One execution implementation:** `templates/General/run_analysis.R`,
   `config.R`, `visualize_results.R`, `notebooks/RNAseq_General.ipynb` and the
   RunReview pair. Extract the existing stages without changing statistical
   algorithms as part of the extraction. The notebook must expose intermediate
   results, not merely launch a hidden full CLI run. RunReview remains optional
   and backward-compatible while its overlapping behavior is consolidated.
3. **Complete threshold propagation:** apply each declared threshold to DEG
   volcano/heatmap, ORA/theme/compareCluster and overlap outputs. QC, fitted
   model, all-gene statistics, full-ranking GSEA and fixed-set GSVA remain
   shared. `DEFAULT_THRESHOLD` controls reading priority only. Record disabled,
   empty, inapplicable and failed work distinctly.
4. **Limited missing interfaces:** accept frozen references, project gene sets
   and plotting settings through supported configuration; use saved fits/tables
   for downstream work. Keep truly new research contrasts or methods in a
   clearly named project extension. No speculative plugin framework.
5. **Delivery and reports:** extend the existing run/report utilities and add a
   single export entry in `tools/`. Generate the complete module tree from an
   artifact inventory, with tables and figures arranged consistently by tier.
   Narrative reports and figure selections reference this package. Keep caches,
   model objects and execution logs in the native bundle, not disguised as
   deliverable tables. Ensure `.qmd`/`.Rmd` report behavior remains aligned.
6. **Documentation and tests:** synchronize README, BEST_PRACTICES, General
   README, output/report/function contracts and CHANGELOG with actual behavior.
   Replace string-presence-only parity checks with small execution comparisons;
   retain focused safety tests where useful.

### bulk-rnaseq-analysis change map

The installed skill resolves to the canonical `agent-ready-research-skills`
repository. Edit its `skills/bulk-rnaseq-analysis/` source, not a second copy.

1. `SKILL.md`, `references/rnaseq-templates.md`, `output-contract.md`: allow
   validated notebook production, follow the user's entry preference, use one
   configuration and the selected backend's supported interfaces, and require
   complete configured module/tier coverage. Do not equate exploratory claims
   with disposable or incomplete deliverables.
2. Describe change impact precisely: data/sample/design/model-parameter changes
   require a new fit; a pure DEG selection cutoff change reuses the full result
   table; gene-set changes rerun affected enrichment/scoring; display/prose
   changes rerender. A model alpha/independent-filtering change is not merely a
   display cutoff change. Preserve parent identities and relevant cache keys.
3. `references/analysis-spec.md`, `scripts/preflight.py` and related tests:
   explicitly identify capability preflight versus execution/interpretation
   assessment. Retain scale, unsupported-design and stale-input checks. Do not
   rename machine verdicts incompatibly or fabricate scientific approval.
4. Provide the RNA-seq-specific mapping from native manifests to the generic
   project contract, reusing generic registration machinery rather than writing
   new project-local hash/registry scripts. The two skills must remain
   independently installable; communicate through documented files, not Python
   imports or hard-coded paths into a sibling skill.
5. Update `test-prompts.json` and `tests/test_bulk_rnaseq_analysis.py`,
   `test_bulk_preflight.py`, `test_backend_lock.py` as applicable. Test notebook
   preference, mixed thresholds, partial rerendering, portable delivery and
   unsupported claims. Preserve TCGA routing and validate its unchanged behavior.

### manage-research-project change map

Edit `skills/manage-research-project/` in the same canonical skills repository.
Its current source tree contains pre-existing uncommitted work; preserve and
review that baseline before implementation.

1. `SKILL.md`, layout/provenance/document contracts: manage ownership and
   traceability without mandating CLI or a universal question-first result
   tree. Permit the domain/user-selected module navigation while maintaining a
   single current delivery root. Validated notebook output can be formal;
   unreviewed scratch output remains disposable.
2. `assets/templates/AGENTS.md`, `CLAUDE.md`, results README, relevant docs and
   `scripts/scaffold_project.py`: generate the same rules. Editing SKILL.md
   alone is insufficient because generated project instructions currently
   reproduce the old restriction. Do not rewrite established project rules
   automatically or create extra project roots.
3. `scripts/audit_project.py` / `project_contracts.py`: validate declared artifact
   types and selected layout rather than guessing that every field containing
   `path` is a file. Add a regression for commit-valued `path_or_value` records
   without suppressing genuine missing-file detection.
4. Generic provenance utilities: import compatible run/artifact metadata,
   distinguish a native artifact from its delivery copy, and index the current
   main/sensitivity/delivery selections. Reuse existing registries; avoid a
   third parallel registry or manual per-file bookkeeping in each project.
5. Readiness and handoff: keep capability checks, execution evidence and domain
   assessment separate. Import verified facts without promoting structure
   status to scientific validity. Update only documents whose triggers fire.
6. Update `test-prompts.json`, `tests/test_manage_research_project.py` and
   `tests/test_manage_research_contracts.py` plus affected fixtures. Cover
   notebook production, module delivery, legacy preservation, typed manifests
   and source protection. Do not introduce a new layout version unless an
   actual incompatible schema change requires it.

### Acceptance scenarios and checks

- **Equivalent execution:** small paired and unpaired fixtures, same config;
  notebook from a fresh kernel and CLI agree on numerical results, comparisons,
  expected artifacts and relevant metadata. Do not require byte-identical PDFs.
- **Complete multi-threshold execution:** at least two comparisons and both
  padj/pvalue tiers; each enabled DEG-dependent job has its output or a specific
  valid status. Include zero DEG, no enriched terms and simulated ORA failure.
  Instrument calls to confirm the model and threshold-independent stages are
  not repeated merely for another DEG tier.
- **Local changes:** modifying key genes/colors/prose preserves saved-fit
  checksums and only changes declared derivatives; changing samples/design
  invalidates the fit. Partial executions record their parent and status.
- **Standalone delivery:** export into a fresh staging directory, relocate it,
  and check all files, table/figure tier mapping and report resources without
  access to `analysis/runs/`. Failed required jobs cannot masquerade as complete.
- **Skill composition:** scaffold an empty disposable project and run the
  routine workflow without creating custom runner, threshold-completion,
  registry or curation scripts. A genuine project-specific analysis extension
  remains allowed and explicitly recorded.
- **Existing behavior:** old run readers remain supported; other topic demos
  and TCGA skill routing retain their prior scope. ZJF comparison uses selected
  tables/coverage from accepted sources, not the entire manual copy as ground
  truth. No migration or historical deletion is part of this acceptance run.

Run relevant focused tests after each package. For backend integration, run
`Rscript tests/testthat.R`, `Rscript tests/validate_notebooks.R` and the six-demo
smoke in a disposable copy, with explicit network/cache status. Execute the new
notebook/CLI and export scenarios in addition to the old suite. After skill
changes, its repository AGENTS.md requires `python3 scripts/validate_skills.py`
and `python3 -m unittest discover -s tests -v`; update its root CHANGELOG.
These checks have now run. The linked execution evidence distinguishes the
full paired notebook/CLI fixture, focused unpaired/review tests, six-template
smoke, installed-skill tests and paths that still need project-specific checks.

## Completed

- [x] General DESeq2 workflow with multi-threshold DEG (strict/standard/loose)
- [x] Publication-grade visualization theme and PDF outputs
- [x] ORA (GO/KEGG) and GSEA with theme dot-heatmaps and single-term figures
- [x] GSVA, single-gene plots, DEG overlap (UpSet + Jaccard), optional TF analysis
- [x] TME deconvolution (IOBR + ESTIMATE + ssGSEA)
- [x] WGCNA co-expression network template
- [x] TCGA/GEO public data mining template with survival KM/Cox
- [x] limma-voom alternative DE template
- [x] Time-course Mfuzz clustering template
- [x] Zero-programming-experience getting-started guide (Chinese)

## Recently implemented

- [x] Fixed `extract_deseq2_results()` undefined `raw_df` bug
- [x] Fixed limma-voom `BATCH_COLUMN` logic; replaced with `BATCH_VECTOR`
- [x] Synchronized `install_dependencies.R` with packages actually used in notebooks
- [x] Added demo smoke-test script: `examples/run_demo_smoke_test.R`
- [x] Improved empty-result logging in enrichment and plotting helpers
- [x] Implemented TimeCourse Section 6: time-point vs baseline DESeq2
- [x] Added batch-effect diagnostics (`batch_utils.R`)
- [x] Added paired-design helpers (`design_utils.R`)
- [x] Added multi-threshold DEG Excel export (`write_deg_excel`)
- [x] Added GEO SeriesMatrix download helpers (`geo_utils.R`)
- [x] Added TCGA id-map fallback from `rowData(se)` and clinical-variable KM
- [x] Created `references/` documentation and visualization style guide
- [x] Added final-size publication typography, safe multi-format export, and
      visual QA rules across shared plotting helpers
- [x] Added a two-layer real-project output contract based on the
      `202607XXR_RPE` implementation audit
- [x] Added separate complete-execution and read-only run-review General notebooks
- [x] Added run manifests, duplicate registry and explicit retention lifecycle
- [x] Added independent report re-rendering plus scientific-review publish gate

## Frozen scope and deferred work

Maintenance releases may fix defects, compatibility, security, tests,
documentation, and required database/API adaptations. The unchecked items
below are explicitly deferred; they are not commitments for `v0.11.x`.

- [x] Add automated CI/GitHub Actions to run `examples/run_demo_smoke_test.R` on push
- [x] Add formal unit tests for all `RNAseq_lib` helpers
- [x] Command-line runner for the General template (`templates/General/run_analysis.R` + `config.R`)
- [x] Optional TME deconvolution switch (`RUN_TME`) inside `run_analysis.R` (output to `4-TME/`)
- [x] Targeted re-visualization script (`templates/General/visualize_results.R`) from saved results
- [x] Fix paired-design and batch-covariate integration bugs in the General template
- [x] Get GitHub Actions smoke test fully green (dependency install + all six template demos)
- [x] Add limma-voom and WGCNA demos to the smoke test (now exercises all six templates)
- [x] Create a converter to turn notebook parameter cells into `config.R` + a
      `run_analysis.R` draft for headless execution (`tools/notebook_to_runner.R`,
      R + jsonlite; emits a conversion report for manual refinement)
- [ ] Add more public-data examples (GEO local-file mode, TCGA local-file mode)
- [x] Add interactive HTML report generation (`reports/analysis_report.qmd`, rendered via quarto or rmarkdown)
- [ ] Add single-cell reference integration / deconvolution (e.g., Bisque, CIBERSORTx)
- [ ] Support additional model organisms (rat, zebrafish) via configurable `org.*.eg.db`
- [ ] Introduce `renv.lock` for long-term dependency reproducibility (deferred; platform-specific binaries and GitHub/R-Forge sources make this non-trivial)
- [ ] Publish v1.0.0
- [x] Provide example datasets for each topic template (General, limma-voom, WGCNA, TME, TimeCourse, TCGA/GEO all done)
- [x] Add runnable demos for RNAseq_TME_Deconvolution_Template.ipynb
- [x] Add runnable demos for RNAseq_TimeCourse_Template.ipynb
- [x] Add runnable demos for RNAseq_TCGA_GEO_Template.ipynb (local-file mode)
- [x] Add unified HTML report generation (`reports/analysis_report.qmd` + `render_analysis_report()`)
- [x] Add command-line runners (`config.R` + `run_analysis.R` +
      `visualize_results.R`) for all five topic templates (Limma_Voom, WGCNA,
      TME, TimeCourse, TCGA_GEO), matching the General runner conventions;
      topic demos now drive these runners so CI exercises them

## How to contribute

1. Open an issue or discussion describing the improvement.
2. Prefer adding helpers to `RNAseq_lib/` rather than copying code into notebooks.
3. Update `references/FUNCTION_CATALOG.md` when adding new helpers.
4. Add or update `references/TROUBLESHOOTING.md` for common user issues.
5. If a new dependency is required, add it to `install_dependencies.R`.
