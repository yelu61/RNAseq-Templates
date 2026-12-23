#!/usr/bin/env python3
"""Synthetic human/mouse roles only. Real split, count, fit, GSEA and audit."""
import argparse
import csv
import gzip
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile

from integration_bulk_handoff import ROOT, N, NAMES, fixture, run
from integration_locked_general import freeze, bind, check

ROLES = {"human":"graft", "mouse":"host"}


def config(path, **kwargs):
    path.write_text("".join(f"{k}={shlex.quote(str(v))}\n" for k,v in kwargs.items()))


def rows(file, sep=","):
    with file.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter=sep))


def prepare(p, ds, us, upstream):
    # Offline artificial sets attached to arbitrary, locally mappable display
    # labels. No biological interpretation of the references or effects.
    run("Rscript","--vanilla","-e", """
    suppressPackageStartupMessages({library(org.Hs.eg.db); library(org.Mm.eg.db)})
    for (s in c("human","mouse")) {
      db <- if (s=="human") org.Hs.eg.db else org.Mm.eg.db
      d <- AnnotationDbi::select(db,keys=keys(db,"SYMBOL"),keytype="SYMBOL",columns="ENTREZID")
      d <- d[grepl("^[A-Za-z][A-Za-z0-9]+$",d$SYMBOL) & !is.na(d$ENTREZID) &
               !duplicated(d$SYMBOL) & !duplicated(d$SYMBOL,fromLast=TRUE) & !duplicated(d$ENTREZID),]
      writeLines(d$SYMBOL,paste0(s,".symbols"))
      sets <- data.frame(term=rep(paste0("SET",1:20),each=30), gene=d$ENTREZID[1:600])
      saveRDS(list(TERM2GENE=sets),paste0(s,".rds"))
    }
    """,cwd=p,log="labels.log")
    truth = {}
    for i,s in enumerate(ROLES):
        folder = p/(s+"-fixture")
        folder.mkdir()
        truth[s] = fixture(folder, seed=70+i, reference_id=s+"Toy",
                           symbols=(p/(s+".symbols")).read_text().splitlines())
    (p/"samples.tsv").write_text("sample\tanimal_id\tcondition\n"+"".join(
        f"{name}\t{i:03d}\t{name[0]}\n" for i,name in enumerate(reversed(NAMES),1)))
    (p/"mixed").mkdir()
    for sample in NAMES:
        for mate in (1,2):
            filename = f"{sample}_R{mate}.fastq.gz"
            with (p/"mixed"/filename).open("wb") as target:
                for s in ROLES:
                    src = p/(s+"-fixture")/"reads"/filename
                    with gzip.open(src,"rb") as f:
                        target.write(gzip.compress(f.read().replace(b"@"+sample.encode(),
                                                                  b"@"+s.encode()+sample.encode()),1))
    idx = p/"xengsort/index"
    run("bash",us/"prepare_reference_xengsort.sh","--host-fasta",p/"mouse-fixture/ref/genome.fa",
        "--graft-fasta",p/"human-fixture/ref/genome.fa","--host-label","mouse","--graft-label","human",
        "--host-reference-id","mouseToy","--graft-reference-id","humanToy","--index-prefix",idx,
        "--nobjects","2000000","--threads","2",cwd=p,log="xengsort-index.log")
    config(p/"split.env", MODEL_MODE="cross_species", THREADS=2, FASTQ_DIR=p/"mixed",
           HOST_LABEL="mouse", GRAFT_LABEL="human", HOST_REFERENCE_ID="mouseToy",
           GRAFT_REFERENCE_ID="humanToy", XENGSORT_INDEX=idx, OUTDIR=p/"split",
           RUN_FASTQC="yes",RUN_MULTIQC="yes")
    run("bash",us/"split_xenograft_xengsort.sh",p/"split.env",cwd=p,log="split.log")
    lock = p/"upstream.lock.json"
    up = freeze(p,ds,"upstream-pipelines",upstream,lock)
    for s,role in ROLES.items():
        folder = p/(s+"-fixture")
        config(p/(s+".env"), MODEL_MODE="cross_species_component",THREADS=2,
               FASTQ_DIR=p/"split/species_split", OUTDIR=p/s, REFERENCE_DIR=folder/"ref",
               REFERENCE_ID=s+"Toy",ANNOTATION_ID="toy1", HANDOFF_SAMPLES=p/"samples.tsv",
               HANDOFF_RUN_ID=s+"ToyRun", HANDOFF_FEATURE_ID_TYPE="other",
               HANDOFF_SPECIES=s, HANDOFF_EXPERIMENTAL_UNIT="sample", DO_TRIM="no",
               R1_SUFFIX=f".{role}.1.fq.gz", R2_SUFFIX=f".{role}.2.fq.gz",
               HISAT2_STRANDNESS="none", FEATURECOUNTS_STRAND=0, STRANDEDNESS_SOURCE="library_protocol",
               STRANDEDNESS_EVIDENCE=folder/"protocol.txt",RUN_MULTIQC="yes",RUN_FASTQC="yes")
        run(sys.executable,ds/"run_upstream.py","--root",up,"--lock",lock,
            "--config",p/(s+".env"),"--outdir",p/s,cwd=p,log=s+"-up.log")
        observed = {r["feature_id"]:[int(r[n]) for n in NAMES] for r in rows(p/s/"handoff/counts.tsv","\t")}
        check(observed==truth[s],s+" counts differ from simulated truth")
    cmd = (sys.executable,us/"pair_xenograft.py","--split",p/"split",
           "--human",p/"human/handoff/manifest.json","--mouse",p/"mouse/handoff/manifest.json")
    run(*cmd,"--output",p/"pair.json",cwd=p,log="paired.log")
    victim = p/"split/species_split/C1.host.1.fq.gz"
    data = victim.read_bytes()
    victim.write_bytes(data+b"x")
    check(subprocess.run([*cmd,"--output",p/"wrong.json"],capture_output=True).returncode==3,
          "split FASTQ drift not detected")
    victim.write_bytes(data)
    print(f"PASS: Xengsort and {2*N*len(NAMES)} fragment counts across two runs",flush=True)


def design(p, ds, external=False):
    lock = p/"backend.lock.json"
    if not external:
        backend = freeze(p,ds,"rnaseq-templates",ROOT,lock)
        bind(p,ds,backend,lock)
    else:
        backend = Path(json.loads((p/"rnaseq-templates.json").read_text())["root"])
    plan = {"schema":"bulk-xenograft/v1"}
    if external:
        plan["external_split_source"] = "Synthetic test. Already split using Xengsort."
    else:
        plan.update(pair="pair.json",assignment="split/qc/species_assignment.tsv")
        (p/"orthologs.tsv").write_text("human_id\tmouse_id\n"+"".join(
            f"G{i:04d}\tG{i:04d}\n" for i in range(N)))
        (p/"pathways.tsv").write_text("human_collection\thuman_id\tmouse_collection\tmouse_id\n"+
                                      "".join(f"Toy\tSET{i}\tToy\tSET{i}\n" for i in range(1,21)))
        (p/"ligand_receptor.tsv").write_text("ligand_species\tligand_id\treceptor_id\tevidence\n"
            "human\tG0001\tG0032\tsynthetic fixture only\nmouse\tG0002\tG0003\tsynthetic fixture only\n")
    for key in ("orthologs","pathways","ligand_receptor"):
        plan[key] = {"file":key+".tsv","source":"Synthetic crosswalk v1"}
    for s in ROLES:
        label = ("external-" if external else "")+s
        inputs = dict(config=label+".R", Toy=s+".rds")
        if not external:
            inputs.update(handoff=s+"/handoff/manifest.json",upstream_lock="upstream.lock.json",
                          upstream_receipt=s+"/provenance/locked_upstream.json")
            input_r = f'HANDOFF_FILE <- "../../../{s}/handoff/manifest.json"'
        else:
            inputs.update(counts=s+"/handoff/counts.tsv",features=s+"/handoff/features.tsv",metadata="samples.tsv")
            input_r = f"""INPUT_FILE <- "../../../{s}/handoff/counts.tsv"
SAMPLE_METADATA_FILE <- "../../../samples.tsv"
FEATURE_ID_COL <- "feature_id"
FEATURE_ID_TYPE <- "other"
FEATURE_ANNOTATION_FILE <- "../../../{s}/handoff/features.tsv"
FEATURE_SYMBOL_COL <- "gene_symbol"
BIOTYPE_COL <- NULL"""
        (p/inputs["config"]).write_text(input_r+f"""
SPECIES <- "{s}"
GROUP_LEVELS <- c("C","T")
COMPARISONS <- list(c("T_vs_C","T","C"))
DESIGN_FORMULA <- ~ condition
RUN_GSVA <- RUN_TF_ANALYSIS <- RUN_KEGG <- RUN_TME <- FALSE
RUN_GSEA <- RUN_ORA <- TRUE
ENRICHMENT_COLLECTIONS <- list(Toy=list(type="CUSTOM",reference="../../../{s}.rds",version="synthetic-v1"))
GENERATE_HTML_REPORT <- TRUE
KEY_GENES <- character()
THRESHOLD_GRID <- subset(THRESHOLD_GRID,name=="standard")
""")
        spec=dict(question="Synthetic software test of paired species compartments",claim_class="exploratory",
                  backend="rnaseq-templates",task="deg",input_scale="raw-counts",experimental_unit="sample",
                  inputs=inputs,design=dict(formula="~ condition",contrast=["T","C"],pairing=False,batch=False),
                  workflow=dict(entry_interface="general-shared-stages",require_native_bundle=True,species=s,
                                feature_id_type="other",display_label="symbol",comparison_names=["T_vs_C"],
                                threshold_names=["standard"],enrichment_collections=["Toy"],
                                requested_modules=["qc","deg","ora","gsea","report"]))
        specfile = p/(label+".json")
        specfile.write_text(json.dumps(spec, indent=2))
        run(sys.executable,ds/"preflight.py","check","--mode","execute","--spec",specfile,
            "--backend-lock",lock,"--backend-root",backend,"--capabilities",p/"bound.json",
            cwd=p,log=label+"-ready.log")
        plan[s] = dict(spec=specfile.name,readiness=label+".readiness.json",run_id="bulk-rnaseq__"+label)
    (p/("external-plan.json" if external else "plan.json")).write_text(json.dumps(plan,indent=2))


def joint_command(p, ds, external=False):
    tag = "external-" if external else ""
    return (sys.executable,ds/"run_xenograft.py","--project",p,"--plan",p/(tag+"plan.json"),
            "--run-id","bulk-rnaseq__"+tag+"joint")


def validate(p,ds):
    for tag in ("","external-"):
        root = p/"results"/("bulk-rnaseq__"+tag+"joint")
        audit = json.loads((root/"audit.json").read_text())
        check(audit["complete"] and not audit["scientific_certification"],"audit")
        check(("split" in audit)==(not tag),"unverified raw split claimed")
        for species in ROLES:
            parent = p/"results"/("bulk-rnaseq__"+tag+species)
            artifacts = json.loads((parent/"registration.json").read_text())["artifacts"]
            check(any(a["path"]==species+".rds" and a["direction"]=="input" for a in artifacts),
                  "frozen collection source missing from registered inputs")
            check(any(a["path"].endswith("/0-Config/ENRICHMENT_Toy.rds") and a["direction"]=="output"
                      for a in artifacts),"resolved collection not registered as a native output")
        check((root/"species_composition.csv").exists()==(not tag),"missing or fabricated composition")
        coverage = {r["module"]:int(r["evaluable"]) for r in rows(root/"coverage.csv")}
        check(coverage=={"orthologs":N,"pathways":20,"ligand_receptor":2},str(coverage))
        matched = rows(root/"matched_samples.csv")
        check(len(matched)==len(NAMES) and matched[0]["animal_id"]=="006","matched specimens")
        effects = rows(root/"orthologs_T_vs_C.csv")
        check(all(r["direction"]=="both_up" for r in effects[:30]) and
              all(r["direction"]=="both_down" for r in effects[30:60]),"wrong response directions")
        cross = rows(root/"paired_associations.csv")
        check([r["receptor_species"] for r in cross]==["mouse","human"] and
              all(int(r["n_animals"])==len(NAMES) for r in cross),"wrong ligand direction or animal count")
        run(sys.executable,ds/"run_xenograft.py","--verify-delivery",root,cwd=p,log=tag+"verify.log")
    def blocked(cmd, expected):
        proc = subprocess.run(cmd,capture_output=True)
        check(proc.returncode==3 and expected in proc.stderr,proc.stderr.decode()[-550:])
    cmd = joint_command(p,ds)
    blocked(cmd,b"fresh")
    rerun = (*cmd[:-1],"bulk-rnaseq__copy","--integrate-only")
    run(*rerun,cwd=p,log="reuse.log")
    results = p/"results"
    for filename in ("coverage.csv","orthologs_T_vs_C.csv","paired_associations.csv"):
        before = (results/"bulk-rnaseq__joint"/filename).read_bytes()
        for other in ("copy","external-joint"):
            check((results/("bulk-rnaseq__"+other)/filename).read_bytes()==before,"unexpected drift "+filename)
    copy = results/"bulk-rnaseq__copy"
    old = (copy/"coverage.csv").read_bytes()
    try:
        (copy/"coverage.csv").write_text("changed")
        blocked((sys.executable,ds/"run_xenograft.py","--verify-delivery",copy),b"checksum")
    finally:
        (copy/"coverage.csv").write_bytes(old)
    rerun = (*cmd[:-1],"bulk-rnaseq__stale","--integrate-only")
    for file,why in [(p/"split/qc/species_assignment.tsv",b"Pair"),
                     (p/"analysis/runs/bulk-rnaseq__mouse/1-DEG/vsd_feature_matrix.csv",b"inventory")]:
        old = file.read_bytes()
        try:
            file.write_bytes(old+b"\n")
            blocked(rerun,why)
        finally:
            file.write_bytes(old)
    check(not (results/"bulk-rnaseq__stale").exists(),"audit failure published a result")
    print("PASS: six animals, two locked General fits per route, 60 effect directions, GSEA, "
          "both ligand directions, receipt, replay, and tamper checks. Synthetic data only.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--skills",required=True,type=Path)
    parser.add_argument("--upstream",required=True,type=Path)
    parser.add_argument("--project",type=Path)
    args = parser.parse_args()
    p = (args.project or Path(tempfile.mkdtemp(prefix="xeno-"))/"project").resolve()
    p.mkdir(exist_ok=True,parents=True)
    check(not any(p.iterdir()),"Use an empty test directory")
    print(p,flush=True)
    ds = (args.skills/"bulk-rnaseq-analysis/scripts").resolve()
    us = (args.skills/"bulk-rnaseq-upstream/scripts").resolve()
    prepare(p,ds,us,args.upstream.resolve())
    for external in (False,True):
        design(p,ds,external)
        run(*joint_command(p,ds,external),cwd=p,log="external-joint.log" if external else "joint.log")
    validate(p,ds)


if __name__=="__main__":
    main()
