#!/usr/bin/env python3
"""Full local release -> paired FASTQ -> General and matrix -> portable delivery test."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from datetime import date

from integration_bulk_handoff import ROOT, fixture, pipeline, run


def check(condition, label):
    if not condition:
        raise AssertionError(label)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def freeze(p, ds, name, source, lock):
    run(sys.executable,ds/"backend_lock.py","freeze","--backend",name,"--root",source,
        "--cache-root",p.parent/"releases","--output",lock,"--json",cwd=p,log=name+".json")
    root = Path(json.loads((p/(name+".json")).read_text())["root"])
    run(sys.executable,ds/"backend_lock.py","verify","--root",root,"--lock",lock,
        cwd=p,log=name+"-verified.log")
    return root


def bind(p, ds, backend, lock):
    # Real numerical contract checks, loaded from the frozen runtime.
    # This evidence is intentionally scoped to the disposable test project.
    code = """
    args <- commandArgs(TRUE)
    library(testthat)
    stopifnot(requireNamespace("DESeq2"),requireNamespace("ashr"))
    for(f in c("io_utils","design_utils","deg_utils")) {
      source(file.path(args[1],"RNAseq_lib",paste0(f,".R")))
    }
    test_file(args[2], reporter="summary",stop_on_failure=TRUE)
    cat("PASS DESeq2 interaction, cell-means parity, LRT and subject blocking\n")
    """
    run("Rscript","--vanilla","-e",code,backend,ROOT/"tests/testthat/test-general-interactions.R",
        cwd=p,log="numerical-review.log")
    evidence = p/"numerical-review.log"
    check("PASS DESeq2" in evidence.read_text(),"missing review evidence")
    base = (sys.executable,ds/"preflight.py")
    run(*base,"prepare-review","--backend-lock",lock,"--gate-id","rnaseq.deg",
        "--output","review-template.json",cwd=p,log="prepare.log")
    review = json.loads((p/"review-template.json").read_text())
    review.update(assessor="integration_locked_general.py (automated contract test)",
                  scope="Synthetic paired interaction fixture only. No external study or scientific approval.",
                  reviewed_at=date.today().isoformat())
    review["checks"][0].update(result="pass",kind="contract-test",artifact=evidence.name,sha256=sha(evidence))
    (p/"review.json").write_text(json.dumps(review,indent=2))
    run(*base,"bind-capabilities","--backend-lock",lock,"--backend-root",backend,
        "--review-evidence","review.json","--output","bound.json",cwd=p,log="binding.log")


def validate_result(p, ds, label, revision):
    name="bulk-rnaseq__"+label
    native=p/"analysis/runs"/name
    result=p/"results"/name
    receipt=json.loads((result/"audit.json").read_text())
    check(receipt["complete"] and receipt["revision"]==revision,"wrong backend revision")
    check(receipt["upstream_receipt_checked"]==(label=="reads"),"wrong entry path")
    registration=json.loads((result/"registration.json").read_text())
    check(registration["run"]["backend_revision"]==revision,"inconsistent registration")
    registered={item["path"] for item in registration["artifacts"] if item["direction"]=="input"}
    if label=="matrix":
        check({"external/counts.tsv","external/samples.tsv","external/features.tsv"} <= registered,
              "matrix inputs missing from registration")
    for item in registration["artifacts"]:
        check(sha(p/item["path"])==item["sha256"],"registration digest: "+item["path"])
    table=native/"1-DEG/all_genes/DESeq2_all_genes_delta.csv"
    with table.open() as handle:
        genes={r["feature_id"]:r for r in csv.DictReader(handle)}
    check(len(genes)==1100,"filter or sample regression")
    correct=sum(float(genes[f"G{i:04d}"]["log2FoldChange_raw"])*(1 if i<30 else -1)>0 for i in range(60))
    check(correct==60, "expected 60 known interaction directions")
    with (native/"1-DEG/interaction_LRT.csv").open() as handle:
        rows=list(csv.DictReader(handle))
    check(len(rows)==1100 and all(row["df"]=="1" for row in rows),"LRT degrees of freedom")
    with (result/"MANIFEST.tsv").open() as handle:
        files={r["source_path"] for r in csv.DictReader(handle,delimiter="\t")}
    html=" ".join((native/"RNAseq_report.html").read_text().split())
    check(all(term in html for term in ("Wald effects", "difference of effects arm A=1, B=-1",
                                         "simple effect arm A=1", "Omnibus interaction test")),
          "missing Wald estimands or omnibus LRT in rendered HTML")
    check({"1-DEG/interaction_LRT.csv","0-Config/design_matrix.csv","0-Config/reduced_design_matrix.csv",
           "0-Config/contrast_weights.csv","0-Config/locked_execution.json"} <= files,
          "incomplete delivery: "+str(sorted(files)[:12]))
    check(("0-Config/upstream_handoff.json" in files)==(label=="reads"),"unexpected handoff")
    relocated=p/("relocated "+label)
    shutil.copytree(result,relocated)
    verify=(sys.executable,ds/"run_general.py","--verify-delivery",relocated)
    run(*verify,cwd=p,log=label+"-delivery.log")
    (relocated/"README.html").write_text("changed")
    bad=subprocess.run(verify,cwd=p,capture_output=True)
    check(bad.returncode==3 and b"checksum" in bad.stderr,"modified delivery not detected")
    print(f"{label}: {correct} directions, {len(rows)} LRT rows, {len(files)} delivery files, "
          f"{len(registration['artifacts'])} registered artifacts. Relocation and tamper checks passed.",flush=True)
    return [sha(table),sha(table.with_name("DESeq2_all_genes_at_A.csv")),
            sha(native/"1-DEG/interaction_LRT.csv")]


def analyze(p, ds, backend, lock, label):
    config=p/(label+".R")
    if label=="reads":
        source='HANDOFF_FILE <- "../../../upstream/handoff/manifest.json"'
        inputs=dict(handoff="upstream/handoff/manifest.json",upstream_lock="upstream.lock.json",
                    upstream_receipt="upstream/provenance/locked_upstream.json")
    else:
        folder=p/"external"
        folder.mkdir()
        for f in ["counts.tsv","samples.tsv","features.tsv"]:
            shutil.copyfile(p/"upstream/handoff"/f,folder/f)
        source="""INPUT_FILE <- "../../../external/counts.tsv"
SAMPLE_METADATA_FILE <- "../../../external/samples.tsv"
FEATURE_ID_COL <- "feature_id"
FEATURE_ID_TYPE <- "other"
FEATURE_ANNOTATION_FILE <- "../../../external/features.tsv"
FEATURE_SYMBOL_COL <- "gene_symbol"
BIOTYPE_COL <- NULL"""
        inputs=dict(counts="external/counts.tsv",metadata="external/samples.tsv",features="external/features.tsv")
    config.write_text(source+"""
SPECIES <- "mouse"
GROUP_LEVELS <- c("C","T")
COMPARISONS <- list(c("delta","T","C"),c("at_A","T","C"))
DESIGN_FORMULA <- ~ pair_id + condition * arm
INTERACTION_FACTOR <- "arm"
INTERACTION_CONTRASTS <- list(delta=c(A=1,B=-1),at_A=c(A=1))
RUN_INTERACTION_LRT <- TRUE
RUN_GSVA <- RUN_ORA <- RUN_GSEA <- RUN_TF_ANALYSIS <- RUN_TME <- FALSE
GENERATE_HTML_REPORT <- TRUE
KEY_GENES <- character()
THRESHOLD_GRID <- subset(THRESHOLD_GRID,name=="standard")
""")
    spec=dict(question="Synthetic difference of paired changes",claim_class="exploratory",backend="rnaseq-templates",
              task="deg",input_scale="raw-counts",experimental_unit="patient",inputs=dict(inputs,config=config.name),
              design=dict(formula="~pair_id + condition * arm",pairing=True,interaction=True,modifier="arm",
                          interaction_lrt=True,weights={"delta":{"A":1,"B":-1},"at_A":{"A":1}},
                          contrasts={"delta":["T","C"],"at_A":["T","C"]}),
              workflow=dict(entry_interface="general-shared-stages",require_native_bundle=True,species="mouse",
                            feature_id_type="other",display_label="symbol",comparison_names=["delta","at_A"],
                            threshold_names=["standard"],requested_modules=["qc","deg","report"]))
    path=p/(label+".json")
    path.write_text(json.dumps(spec,indent=2))
    ready=p/(label+".readiness.json")
    run(sys.executable,ds/"preflight.py","check","--mode","execute","--spec",path,
        "--backend-lock",lock,"--backend-root",backend,"--capabilities",p/"bound.json",cwd=p,log=label+"-ready.log")
    record=json.loads(ready.read_text())
    check(record["verdict"]["execution_ready"] is True and not record["verdict"]["scientific_certification"],
          "readiness guard")
    cmd=(sys.executable,ds/"run_general.py","--project",p,"--spec",path,"--readiness",ready,
         "--run-id","bulk-rnaseq__"+label)
    original=config.read_bytes()
    config.write_bytes(original+b"# changed\n")
    blocked=subprocess.run(cmd,cwd=p,capture_output=True)
    check(blocked.returncode==3 and b"Stale" in blocked.stderr,"stale config not rejected")
    config.write_bytes(original)
    run(*cmd,cwd=p,log=label+"-run.log")
    check(subprocess.run(cmd,cwd=p,capture_output=True).returncode==3,"repeat run permitted")
    if label=="reads":
        # Simulate loss of the portable copy in this disposable fixture.
        name="bulk-rnaseq__"+label
        native=p/"analysis/runs"/name
        (p/"results"/name).rename(p/"first export")
        state=native/"workflow_state.rds"
        before=(state.stat().st_mtime_ns,sha(state))
        lrt=native/"1-DEG/interaction_LRT.csv"
        original=lrt.read_bytes()
        lrt.write_bytes(original.splitlines(keepends=True)[0])
        retry=(*cmd,"--delivery-only")
        blocked=subprocess.run(retry,cwd=p,capture_output=True)
        check(blocked.returncode==3 and b"LRT" in blocked.stderr,"partial LRT accepted")
        check(not (p/"results"/name).exists(),"failed audit published a result")
        lrt.write_bytes(original)
        extra=native/"unreviewed.txt"
        extra.write_text("unexpected")
        blocked=subprocess.run(retry,cwd=p,capture_output=True)
        check(blocked.returncode==3 and b"changed native" in blocked.stderr,"native drift accepted")
        extra.unlink()
        run(*retry,cwd=p,log="redelivery.log")
        check(before==(state.stat().st_mtime_ns,sha(state)),"delivery refitted the model")
        print("Re-export without refitting passed. Partial LRT and native drift rejected.",flush=True)
    return validate_result(p,ds,label,record["backend_binding"]["lock"]["revision"])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--upstream",type=Path,required=True)
    parser.add_argument("--skills",type=Path,required=True)
    parser.add_argument("--project",type=Path)
    args=parser.parse_args()
    p=(args.project or (Path(tempfile.mkdtemp(prefix="locked bulk "))/"project")).resolve()
    p.mkdir(parents=True,exist_ok=True)
    check(not any(p.iterdir()),"use an empty fixture directory")
    print(p,flush=True)
    ds=(args.skills/"bulk-rnaseq-analysis/scripts").resolve()
    lock=p/"backend.lock.json"
    up_lock=p/"upstream.lock.json"
    backend=freeze(p,ds,"rnaseq-templates",ROOT,lock)
    upstream=freeze(p,ds,"upstream-pipelines",args.upstream.resolve(),up_lock)
    bind(p,ds,backend,lock)
    run(sys.executable,ds/"backend_router.py","route","--source","fastq","--analyses","general",
        "--json",cwd=p,log="route.json")
    check(json.loads((p/"route.json").read_text())["backends"]==["upstream-pipelines","rnaseq-templates"],"route")
    truth=fixture(p,longitudinal=True)
    pipeline(p,upstream/"bulk-rnaseq/hisat2-featurecounts/scripts","upstream",truth,
             locked=(ds/"run_upstream.py",up_lock,upstream))
    reads=analyze(p,ds,backend,lock,"reads")
    matrix=analyze(p,ds,backend,lock,"matrix")
    check(reads==matrix,"handoff and plain matrix estimates differ")
    print("PASS: locked FASTQ and matrix inputs agree byte-for-byte for Wald and LRT. Synthetic fixture only.")


if __name__=="__main__":
    main()
