#!/usr/bin/env python3
"""Cross-repository engineering test with real tools and random synthetic paired reads."""
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import random
import shlex
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
N = 1100
NAMES = ["C1", "C2", "C3", "T1", "T2", "T3"]


def run(*args, log, cwd):
    print(f"{log}: {args[0]}", flush=True)
    with (cwd / log).open("w") as f:
        subprocess.run(args, check=True, cwd=cwd, stdout=f, stderr=subprocess.STDOUT,
                       env={**os.environ, "RNASEQ_LIB_DIR": str(ROOT / "RNAseq_lib"),
                            "MULTIQC_NO_VERSION_CHECK": "true", "PYTHONDONTWRITEBYTECODE": "1"})


def fixture(project, *, longitudinal=False, seed=70, reference_id="synthetic", symbols=None):
    # These random sequences, artificial IDs and single-exon coordinates are
    # generated together. No biological reference or prior bundle is relabelled.
    rng = random.Random(seed)
    seqs = ["".join(rng.choices("ACGT", k=500)) for _ in range(N)]
    ref = project / "ref"
    (ref / "hisat2_index").mkdir(parents=True)
    (ref / "genome.fa").write_text(">synthetic\n" + "".join(seqs) + "\n")
    with (ref / "genes.gtf").open("w") as gtf, (ref / "genes.bed12").open("w") as bed:
        for i in range(N):
            start = i * 500
            symbol = symbols[i] if symbols is not None else f"Label{i}"
            gtf.write(f'synthetic\tfixture\texon\t{start+1}\t{start+500}\t.\t+\t.\t'
                      f'gene_id "G{i:04d}"; transcript_id "T{i}"; gene_name "{symbol}";\n')
            bed.write(f"synthetic\t{start}\t{start+500}\tT{i}\t0\t+\t{start}\t{start+500}\t0\t1\t500,\t0,\n")
    prefix = ref / "hisat2_index/genome_hisat2_index"
    run("samtools", "faidx", ref / "genome.fa", cwd=project, log="faidx.log")
    run("hisat2-build", "-p", "2", ref / "genome.fa", prefix, cwd=project, log="index.log")
    files = {"fasta": ref / "genome.fa", "fai": ref / "genome.fa.fai",
             "gtf": ref / "genes.gtf", "bed12": ref / "genes.bed12",
             **{f"index_{i}": Path(f"{prefix}.{i}.ht2") for i in range(1, 9)}}
    meta = {"bundle_schema_version": 2, "reference_id": reference_id, "annotation_id": "toy1",
            "index_prefix": prefix.name, "index_suffix": "ht2",
            **{k + "_sha256": hashlib.sha256(p.read_bytes()).hexdigest() for k, p in files.items()}}
    (ref / "reference.meta.tsv").write_text("key\tvalue\n" + "".join(f"{k}\t{v}\n" for k, v in meta.items()))
    (project / "protocol.txt").write_text("Synthetic pairs. Unstranded counting for a software test.\n")
    names = [f"{c}{i}" for c in "CT" for i in range(1,7)] if longitudinal else NAMES
    header = "sample\tcondition\tpair_id" + ("\tpatient_id\tarm" if longitudinal else "")
    def row(s):
        base = f"{s}\t{s[0]}\tP{s[1]}"
        return base + (f"\tP{s[1]}\t{'A' if int(s[1])<=3 else 'B'}" if longitudinal else "")
    (project / "samples.tsv").write_text(header+"\n"+"".join(row(s)+"\n" for s in reversed(names)))
    reads = project / "reads"
    reads.mkdir()
    expected = {f"G{i:04d}": [] for i in range(N)}
    for sample in names:
        with gzip.open(reads / f"{sample}_R1.fastq.gz", "wt") as r1, \
                gzip.open(reads / f"{sample}_R2.fastq.gz", "wt") as r2:
            for i, seq in enumerate(seqs):
                mean = 35 + i % 20
                if sample[0] == "T" and i < 60 and int(sample[1]) <= 3:
                    mean = 150 if i < 30 else 6
                n = max(2, int(rng.gammavariate(18, mean / 18)))
                expected[f"G{i:04d}"].append(n)
                for j in range(n):
                    pos = rng.randrange(260)
                    left = seq[pos:pos+75]
                    right = seq[pos+145:pos+220].translate(str.maketrans("ACGT", "TGCA"))[::-1]
                    for mate, out, read in ((1, r1, left), (2, r2, right)):
                        out.write(f"@{sample}_{i}_{j}/{mate}\n{read}\n+\n{'I'*75}\n")
    return expected


def pipeline(project, scripts, name, expected, *, locked=None):
    out = project / name
    cfg = project / f"{name}.env"
    options = dict(THREADS=2, REFERENCE_DIR=project / "ref", REFERENCE_ID="synthetic",
                   ANNOTATION_ID="toy1", MODEL_MODE="single_species", FASTQ_DIR=project / "reads",
                   OUTDIR=out, DO_TRIM="no", RUN_FASTQC="yes", RUN_MULTIQC="yes",
                   HISAT2_STRANDNESS="none", FEATURECOUNTS_STRAND="0",
                   STRANDEDNESS_SOURCE="library_protocol", STRANDEDNESS_EVIDENCE=project / "protocol.txt",
                   HANDOFF_SAMPLES=project / "samples.tsv", HANDOFF_SPECIES="mouse",
                   HANDOFF_RUN_ID=name, HANDOFF_EXPERIMENTAL_UNIT="sample", HANDOFF_FEATURE_ID_TYPE="other")
    if locked:
        options["HANDOFF_EXPERIMENTAL_UNIT"] = "patient"
    cfg.write_text("".join(f"{key}={shlex.quote(str(value))}\n" for key, value in options.items()))
    runner = ("bash", scripts / "run_bulk_rnaseq_hisat2.sh", cfg)
    run(*runner, "--check-only", log=name + "-check.log", cwd=project)
    assert not out.exists()
    if locked:
        wrapper, lock, root = locked
        runner = (sys.executable, wrapper, "--lock",lock,"--root",root,"--config",cfg,"--outdir",out)
        wrong = subprocess.run([*runner[:-1],project/"wrong-output"],cwd=project,capture_output=True)
        if wrong.returncode!=3 or b"OUTDIR" not in wrong.stderr or out.exists():
            raise AssertionError("locked runner must reject output mismatch before processing reads")
    run(*runner, log=name + ".log", cwd=project)
    names = sorted(p.name.removesuffix("_R1.fastq.gz") for p in (project / "reads").glob("*_R1.fastq.gz"))
    with (out / "handoff/counts.tsv").open() as f:
        rows = csv.reader(f, delimiter="\t")
        assert next(rows) == ["feature_id", *names]
        actual = {row[0]: list(map(int, row[1:])) for row in rows}
    assert actual == expected, "raw fragment counts differ from the generated pairs"
    with (out / "handoff/sample_qc.tsv").open() as f:
        quality = list(csv.DictReader(f, delimiter="\t"))
    assert [r["sample"] for r in quality] == names
    assert all(r["rrna_percent"] == "NA" and r["duplication_source"] == "fastqc_raw_mate_mean"
               and 0 <= float(r["duplication_percent"]) <= 100 for r in quality)
    print(name, "matched", sum(map(sum, actual.values())), "paired fragments", flush=True)


def downstream(project, ds):
    manifest = project / "upstream/handoff/manifest.json"
    run(sys.executable, ds / "bulk_handoff.py", "--manifest", manifest, log="validated.json", cwd=project)
    result = json.loads((project / "validated.json").read_text())
    assert result["samples"] == NAMES and result["genes"] == N and not result["qc_warnings"]
    spec = dict(question="Software fixture T vs C", backend="rnaseq-templates", claim_class="exploratory",
                task="deg", input_scale="raw-counts", experimental_unit="sample",
                design=dict(formula="~ pair_id + condition", pairing=True, contrast=["T", "C"]),
                inputs={"handoff": "upstream/handoff/manifest.json"},
                workflow=dict(requested_modules=["qc", "deg"], comparison_names=["T_vs_C"],
                              threshold_names=["standard"], display_label="symbol", feature_id_type="other",
                              entry_interface="general-shared-stages", require_native_bundle=True))
    (project / "spec.json").write_text(json.dumps(spec))
    run(sys.executable, ds / "preflight.py", "check", "--spec", "spec.json", "--mode", "audit",
        log="preflight.log", cwd=project)
    record = json.loads((project / "spec.readiness.json").read_text())
    assert record["verdict"]["verdict"] == "plan-only" and not record["verdict"]["execution_ready"]
    assert record["input_hashes"]["handoff"] == result["manifest_sha256"]
    assert record["input_hashes"]["handoff_files"] == result["files"]
    assert "bulk-rnaseq-handoff/v1" in record["verdict"]["required_contracts"]
    run(sys.executable, ds / "preflight.py", "verify", "--spec", "spec.json",
        "--readiness", "spec.readiness.json", log="verify.log", cwd=project)
    # Exercise a development checkout directly, without manufacturing a backend lock.
    config = project / "general.R"
    config.write_text('SPECIES <- "mouse"\nHANDOFF_FILE <- "../../../upstream/handoff/manifest.json"\n'
                      'GROUP_LEVELS <- c("C", "T")\nCOMPARISONS <- list(c("T_vs_C", "T", "C"))\n'
                      'RUN_ORA <- RUN_GSEA <- RUN_GSVA <- RUN_TME <- RUN_TF_ANALYSIS <- FALSE\n'
                      'GENERATE_HTML_REPORT <- FALSE\nKEY_GENES <- character()\n'
                      'THRESHOLD_GRID <- subset(THRESHOLD_GRID, name == "standard")\n')
    native = Path("analysis/runs/bulk-rnaseq__handoff")
    (project / native).mkdir(parents=True)
    run("Rscript", ROOT / "templates/General/run_analysis.R", config, native, log="general.log", cwd=project)
    run(sys.executable, ds / "audit_native_run.py", "--spec", "spec.json", "--run", native,
        log="audit.json", cwd=project)
    assert json.loads((project / "audit.json").read_text())["complete"]
    run(sys.executable, ds / "build_run_registration.py", project, "--run", native,
        "--entry-point", "backend:rnaseq-templates/templates/General/run_analysis.R",
        "--analysis-id", "bulk-rnaseq", "--output", "registration.json", log="register.log", cwd=project)
    artifacts = json.loads((project / "registration.json").read_text())["artifacts"]
    registered = {row["path"]: row["sha256"] for row in artifacts if row["direction"] == "input"}
    expected_files = {**result["files"], "manifest.json": result["manifest_sha256"]}
    for name, sha in expected_files.items():
        assert registered.get("upstream/handoff/" + name) == sha, f"missing or stale input: {name}"
    with (project / native / "1-DEG/all_genes/DESeq2_all_genes_T_vs_C.csv").open() as f:
        genes = {row["feature_id"]: row for row in csv.DictReader(f)}
    assert len(genes) == N
    for i in range(60):
        row = genes[f"G{i:04d}"]
        assert row["gene_symbol"] == f"Label{i}"
        assert float(row["log2FoldChange_raw"]) * (1 if i < 30 else -1) > 0
    with (project / native / "1-DEG/colData.csv").open() as f:
        observed = [(r["sample"], r["condition"], r["pair_id"]) for r in csv.DictReader(f)]
    assert observed == [(s, s[0], "P" + s[1]) for s in NAMES]
    with (project / native / "0-Config/design_matrix.csv").open() as f:
        assert any("pair_id" in column for column in next(csv.reader(f)))
    print(f"PASS: {len(genes)} genes, 60 direction checks, native audit and "
          f"{len(expected_files)} registered inputs. Synthetic data only.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--upstream", type=Path, required=True, help="Upstream-Pipelines checkout")
    parser.add_argument("--skills", type=Path, required=True, help="Directory containing both skills")
    parser.add_argument("--project", type=Path)
    args = parser.parse_args()
    project = (args.project or Path(tempfile.mkdtemp(prefix="bulk handoff "))).resolve()
    project.mkdir(parents=True, exist_ok=True)
    if any(project.iterdir()):
        raise SystemExit("Use a fresh, empty test directory")
    print(project, flush=True)
    upstream = args.upstream.resolve() / "bulk-rnaseq/hisat2-featurecounts/scripts"
    us = args.skills.resolve() / "bulk-rnaseq-upstream/scripts"
    ds = args.skills.resolve() / "bulk-rnaseq-analysis/scripts"
    for copy in (ds, us, ROOT / "tools"):
        assert (upstream / "bulk_handoff.py").read_bytes() == (copy / "bulk_handoff.py").read_bytes()
    assert (upstream / "build_bulk_handoff.py").read_bytes() == (us / "build_bulk_handoff.py").read_bytes()
    assert (upstream / "hisat2_paths.py").read_bytes() == (us / "hisat2_paths.py").read_bytes()
    schema = "bulk-rnaseq-handoff-v1.schema.json"
    assert (ROOT / "references" / schema).read_bytes() == (upstream.parent / "references" / schema).read_bytes()
    for scripts in (ds, us):
        assert (scripts.parent / "assets/schemas" / schema).read_bytes() == (ROOT / "references" / schema).read_bytes()
    run(sys.executable, ds / "backend_router.py", "route", "--source", "fastq", "--input-type", "fastq",
        "--analyses", "deg", "--json", log="route.json", cwd=project)
    route = json.loads((project / "route.json").read_text())
    assert route["backends"] == ["upstream-pipelines", "rnaseq-templates"] and not route["blocked"]
    assert route["first_skill"] == "bulk-rnaseq-upstream" and not route["execution_ready"]
    assert route["handoff"] == "bulk-rnaseq-handoff/v1"
    assert route["next_route"] == {"source": "local", "input_type": "raw-counts",
                                   "analyses": ["deg"], "skill": "bulk-rnaseq-analysis"}
    expected = fixture(project)
    pipeline(project, upstream, "upstream", expected)
    pipeline(project, us, "distribution", expected)
    downstream(project, ds)


if __name__ == "__main__":
    main()
