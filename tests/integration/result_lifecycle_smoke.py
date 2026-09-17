#!/usr/bin/env python3
"""Cross-repository contract smoke test; synthetic files, no statistical fitting.

Uses the real R provenance producers, both adapter routes and the manager CLI.
Requires Rscript/jsonlite and the two independently installed skills.
"""
import argparse
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def call(*args):
    result = subprocess.run(list(map(str, args)), text=True, capture_output=True)
    if result.returncode:
        raise RuntimeError(result.stdout + result.stderr)
    return result.stdout


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--skills-root", type=Path, required=True)
    parser.add_argument("--tcga-root", type=Path, required=True)
    args = parser.parse_args()
    backend = Path(__file__).resolve().parents[2]
    skills = args.skills_root.resolve() / "skills"
    mapper = skills / "bulk-rnaseq-analysis/scripts/build_run_registration.py"
    manager = skills / "manage-research-project/scripts"
    with tempfile.TemporaryDirectory(prefix="two-backend-results-") as temporary:
        project = Path(temporary)
        (project / "provenance").mkdir()
        fixture = project / "fixture.R"
        fixture.write_text(r'''
args <- commandArgs(TRUE)
root <- normalizePath(args[[1]])
source(file.path(args[[2]], "RNAseq_lib/run_utils.R"))
input <- file.path(root, "counts.tsv")
writeLines("gene\tA\nG1\t5", input)
run <- file.path(root, "analysis/runs/rna")
dir.create(run, recursive = TRUE)
config_file <- file.path(run, "config.R")
writeLines("fixture <- TRUE", config_file)
writeLines("gene\tlog2FoldChange\nG1\t1", file.path(run, "table.tsv"))
write_run_manifest(run, config_file, input, list(fixture = TRUE),
                   backend_root = args[[2]], inputs_complete = TRUE)
options(tcga_toolkit.root = file.path(args[[3]], "tcga_toolkit"),
        tcga_toolkit.output_root = root, tcga_toolkit.overwrite = FALSE)
source(file.path(args[[3]], "tcga_toolkit/scripts/common.R"))
source(file.path(args[[3]], "tcga_toolkit/scripts/run_provenance.R"))
config <- list(task = "contract_fixture", task_id = "contract", expression_file = input)
config_file <- file.path(root, "tcga_config.json")
write_json(config, config_file)
ctx <- new_provenance_context(config, config_file)
execution <- execute_provenance_task(config, ctx, function(config, ctx) {
  writeLines("gene,value\nG1,1", file.path(ctx$results_dir, "table.csv"))
  list()
})
stopifnot(execution$status == "success")
config$task_id <- "unused"
unused <- new_provenance_context(config, config_file)
execution <- execute_provenance_task(config, unused, function(config, ctx) {
  writeLines("gene,value\nG1,2", file.path(ctx$results_dir, "unused.csv"))
  list()
})
stopifnot(execution$status == "success")
''')
        call("Rscript", fixture, project, backend, args.tcga_root.resolve())
        tcga = next(p for p in (project / "tcga_runs").iterdir() if p.name.endswith("contract"))
        unused = next(p for p in (project / "tcga_runs").iterdir() if p.name.endswith("unused"))
        native_runs = [("analysis/runs/rna", "rnaseq-templates", "templates/General/run_analysis.R"),
                       (str(tcga.relative_to(project)), "tcga-toolkit", "tcga_toolkit/scripts/run_task.R"),
                       (str(unused.relative_to(project)), "tcga-toolkit", "tcga_toolkit/scripts/run_task.R")]
        for i, (native, name, entry) in enumerate(native_runs):
            metadata = f"provenance/registration-{i}.json"
            call(sys.executable, mapper, project, "--backend", name, "--run", native,
                 "--analysis-id", "contract-smoke", "--entry-point", f"backend:{name}/{entry}", "--output", metadata)
            call(sys.executable, manager / "register_run.py", project, "--metadata", metadata, "--apply")
        with (project / "provenance/ARTIFACTS.tsv").open() as handle:
            artifacts = list(csv.DictReader(handle, delimiter="\t"))
        chosen = [next(a for a in artifacts if a["path"] == "analysis/runs/rna/table.tsv"),
                  next(a for a in artifacts if a["path"] == str(tcga.relative_to(project)) + "/results/table.csv")]
        selection = {"schema_version": "research-results-selection/v1", "items": [
            {"artifact_id": a["artifact_id"], "destination": name}
            for a, name in zip(chosen, ("主要比较/all_genes.tsv", "公共验证/table.csv"))]}
        selection_path = project / "selection.json"
        selection_path.write_text(json.dumps(selection, ensure_ascii=False))
        results = project / "results"
        results.mkdir()
        lifecycle = manager / "manage_results.py"
        plan = json.loads(call(sys.executable, lifecycle, project, "publish", "--selection", "selection.json"))
        assert plan["status"] == "planned" and not (results / "RESULTS_MANIFEST.json").exists()
        call(sys.executable, lifecycle, project, "publish", "--selection", "selection.json", "--apply")
        call(sys.executable, lifecycle, project, "verify")
        plan = json.loads(call(sys.executable, lifecycle, project, "archive-plan"))
        assert plan["candidate_native_directories"] == [str(unused.relative_to(project))]
        plan_path = project / "archive-plan.json"
        plan_path.write_text(json.dumps(plan))
        call("Rscript", args.tcga_root.resolve() / "tcga_toolkit/scripts/cleanup_runs.R",
             "--output-root", project, "--keep", "0", "--archive-plan", plan_path, "--apply")
        assert tcga.is_dir() and not unused.exists()
        archive = next((project / "archive/tcga_runs").glob("*/ARCHIVE_MANIFEST.tsv"))
        with archive.open() as handle:
            moved = list(csv.DictReader(handle, delimiter="\t"))
        assert len(moved) == 1 and moved[0]["run_id"] == unused.name
        assert not Path(moved[0]["source_path"]).exists()
        Path(moved[0]["archive_path"]).rename(moved[0]["source_path"])
        assert unused.is_dir()
        (results / "README.md").write_text("Manually authored project notes; retain in the shared release.")
        selection["items"] = selection["items"][:1]
        selection_path.write_text(json.dumps(selection, ensure_ascii=False))
        call(sys.executable, lifecycle, project, "publish", "--selection", "selection.json", "--apply")
        assert not (results / "公共验证/table.csv").exists()
        call(sys.executable, lifecycle, project, "rollback", "--apply")
        assert (results / "公共验证/table.csv").is_file()
        call(sys.executable, lifecycle, project, "release", "--name", "milestone", "--apply")
        assert (project / "releases/milestone/README.md").read_bytes() == (results / "README.md").read_bytes()
        plan = json.loads(call(sys.executable, lifecycle, project, "archive-plan"))
        assert {"rna", tcga.name}.issubset(plan["protected_run_ids"])
        assert not plan["candidate_native_directories"]
        shutil.rmtree(project / "analysis")
        shutil.rmtree(project / "tcga_runs")
        (project / "counts.tsv").unlink()
        call(sys.executable, lifecycle, project, "verify", "--bundle", "releases/milestone")
        print("PASS: R-native RNAseq + TCGA → verified registration → mixed current results → update/rollback → portable release; manual notes and ancestor protection preserved. No scientific analysis performed.")


if __name__ == "__main__":
    main()
