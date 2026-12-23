#!/usr/bin/env python3
"""Portable bulk-rnaseq-handoff/v1 reader. Source: Upstream-Pipelines bulk workflow.

Distribute this file unchanged with each independent consumer. No imports
from sibling packages, no execution of configuration from a bundle.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import sys

VERSION = "bulk-rnaseq-handoff/v1"
FILES = ("counts.tsv", "samples.tsv", "features.tsv", "sample_qc.tsv",
         "fastq_sha256.tsv", "sample_manifest.tsv", "run_manifest.tsv", "tool_versions.tsv",
         "reference.meta.tsv", "strandedness_evidence", "multiqc_report.html")
FIELDS = {
    "schema": [VERSION], "status": ["completed"], "run_id": [], "species": ["human", "mouse"],
    "reference_id": [], "annotation_id": [], "feature_id_type": ["ensembl", "symbol", "entrez", "other"],
    "experimental_unit": ["sample", "patient"], "input_scale": ["raw-counts"],
    "normalization": ["none"], "count_semantics": ["featureCounts-paired-fragments"],
    "model_mode": ["single_species", "same_species_mixture", "cross_species_component",
                   "custom_combined", "spike_in"],
    "hisat2_strandness": ["none", "FR", "RF"], "featurecounts_strand": ["0", "1", "2"],
    "strandedness_source": ["library_protocol", "rseqc"],
}
HEX = r"^[0-9a-f]{64}$"
QC = ["sample", "alignment_percent", "assignment_percent", "assigned_fragments",
      "rrna_percent", "duplication_percent", "duplication_source", "status"]


def schema():
    """JSON Schema for transport. The reader additionally checks the actual files."""
    fields = {k: {"type": "string", **({"enum": v} if v else {"pattern": r"\S"})}
              for k, v in FIELDS.items()}
    fields["files"] = {"type": "object", "additionalProperties": False, "required": list(FILES),
                       "properties": {k: {"type": "string", "pattern": HEX} for k in FILES}}
    fields["failed_steps"] = {"type": "array", "maxItems": 0}
    return {"$schema": "https://json-schema.org/draft/2020-12/schema", "title": VERSION,
            "type": "object", "additionalProperties": False, "required": list(fields),
            "properties": fields}


def require(value, message):
    if not value:
        raise ValueError(message)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def unique(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, f"duplicate key: {key}")
        result[key] = value
    return result


def rows(path, header=None):
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f, delimiter="\t", strict=True)
        fields = next(reader, [])
        require(fields and len(set(fields)) == len(fields) and all(fields)
                and (header is None or fields == header), f"invalid header: {path.name}")
        for n, row in enumerate(reader, 2):
            require(len(row) == len(fields) and all(not re.search(r"[\t\r\n\x00]", x) for x in row),
                    f"malformed row {n}: {path.name}")
            yield dict(zip(fields, row))


def key_values(path, header=("key", "value")):
    return unique((row[header[0]], row[header[1]]) for row in rows(path, list(header)))


def valid_id(value):
    return value and value == value.strip() and value != "NA"


def samples(path, unit):
    table = list(rows(path))
    require(table and {"sample", "condition"} <= table[0].keys(), "samples require sample and condition")
    for row in table:
        require(valid_id(row["sample"]) and row["sample"] not in {"feature_id", "gene_symbol", "Length"}
                and valid_id(row["condition"]), "invalid sample or condition")
        if unit == "patient":
            require(valid_id(row.get("patient_id")), "patient unit requires patient_id")
        for field in ("pair_id", "batch"):
            if field in row:
                require(valid_id(row[field]), f"missing {field} for sample {row['sample']}")
    return unique((r["sample"], r) for r in table)


def percent(value):
    x = float(value)
    require(math.isfinite(x) and 0 <= x <= 100, "invalid QC percentage")
    return x


def qc_status(alignment, assignment):
    if alignment < 50 or assignment < 30:
        return "FAIL"
    return "WARN" if alignment < 70 or assignment < 50 else "PASS"


def validate_matrices(root, m):
    metadata = samples(root / "samples.tsv", m["experimental_unit"])
    ids = list(metadata)
    manifest = list(rows(root / "sample_manifest.tsv", ["sample", "r1", "r2", "bam"]))
    require([r["sample"] for r in manifest] == ids and
            all(all(r.values()) and Path(r["bam"]).name == r["sample"] + ".sorted.bam" for r in manifest),
            "sample manifest mismatch")
    fastq = list(rows(root / "fastq_sha256.tsv", ["sample", "r1_sha256", "r2_sha256"]))
    require([r["sample"] for r in fastq] == ids and all(re.fullmatch(HEX, r[k])
            for r in fastq for k in ("r1_sha256", "r2_sha256")), "FASTQ provenance mismatch")

    totals = dict.fromkeys(ids, 0)
    seen = set()
    annotation = rows(root / "features.tsv", ["feature_id", "gene_symbol", "Length"])
    for row in rows(root / "counts.tsv", ["feature_id", *ids]):
        gene = row["feature_id"]
        require(valid_id(gene) and gene not in seen, f"invalid or duplicate feature_id: {gene}")
        seen.add(gene)
        feature = next(annotation, None)
        require(feature and feature["feature_id"] == gene and re.fullmatch(r"[1-9][0-9]*", feature["Length"]),
                f"feature annotation mismatch: {gene}")
        for name in ids:
            value = row[name]
            require(re.fullmatch(r"[0-9]+", value) and int(value) <= 2147483647,
                    f"invalid integer count: {gene}/{name}")
            totals[name] += int(value)
    require(seen and next(annotation, None) is None, "empty matrix or extra annotation rows")
    qc = list(rows(root / "sample_qc.tsv", QC))
    require([r["sample"] for r in qc] == ids, "sample QC identity/order mismatch")
    warnings = []
    for row in qc:
        name = row["sample"]
        status = qc_status(percent(row["alignment_percent"]), percent(row["assignment_percent"]))
        require(row["status"] == status, f"inconsistent QC status: {name}")
        require(status != "FAIL" and totals[name] > 0, f"QC FAIL or empty library: {name}")
        require(str(totals[name]) == row["assigned_fragments"], f"assigned fragments mismatch: {name}")
        for field in ("rrna_percent", "duplication_percent"):
            if row[field] != "NA":
                percent(row[field])
        source = row["duplication_source"]
        require(source in {"NA", "sample_table", "fastqc_raw_mate_mean"} and
                (source == "NA") == (row["duplication_percent"] == "NA"), "invalid duplication source")
        if status == "WARN" or (row["rrna_percent"] != "NA" and percent(row["rrna_percent"]) > 30):
            warnings.append(name)
    return ids, len(seen), warnings


def validate(path):
    path = Path(path)
    require(path.is_file() and not path.is_symlink(), "missing or symlinked manifest")
    root = path.parent
    m = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique)
    require(isinstance(m, dict) and m.get("schema") == VERSION, f"expected {VERSION}")
    require(set(m) == set(FIELDS) | {"files", "failed_steps"} and m["failed_steps"] == [],
            "missing/unexpected fields or failed steps")
    for k, allowed in FIELDS.items():
        v = m[k]
        require(isinstance(v, str) and valid_id(v) and (not allowed or v in allowed), f"invalid {k}")
    require({"none": "0", "FR": "1", "RF": "2"}[m["hisat2_strandness"]] == m["featurecounts_strand"],
            "inconsistent strandedness")
    require(isinstance(m["files"], dict) and set(m["files"]) == set(FILES), "invalid handoff file set")
    for name in FILES:
        obj = root / name
        require(not obj.is_symlink() and obj.is_file() and obj.stat().st_size, f"missing or unsafe file: {name}")
        require(sha256(obj) == m["files"][name], f"SHA-256 mismatch: {name}")

    run = key_values(root / "run_manifest.tsv")
    ref = key_values(root / "reference.meta.tsv")
    tools = key_values(root / "tool_versions.tsv", ("tool", "version"))
    require(all(tools.get(k, "").strip() for k in ("hisat2", "samtools", "featureCounts", "multiqc")),
            "missing tool version")
    require(ref.get("bundle_schema_version") == "2" and
            all(ref.get(k) == m[k] for k in ("reference_id", "annotation_id")), "reference identity mismatch")
    require(all(re.fullmatch(HEX, ref.get(f"{k}_sha256", "")) for k in
                ["fasta", "gtf", "bed12", "fai", *(f"index_{i}" for i in range(1, 9))]),
            "missing reference fingerprints")
    for key in ("reference_id", "annotation_id", "model_mode", "hisat2_strandness",
                "featurecounts_strand", "strandedness_source", "run_id", "species",
                "experimental_unit", "feature_id_type"):
        require(run.get(key) == m[key], f"run manifest mismatch: {key}")
    require(run.get("reference_meta_sha256") == m["files"]["reference.meta.tsv"] and
            run.get("fastq_manifest_sha256") == m["files"]["fastq_sha256.tsv"] and
            run.get("sample_manifest_sha256") == m["files"]["sample_manifest.tsv"] and
            re.fullmatch(HEX, run.get("raw_samples_sha256", "")) and
            run.get("strandedness_evidence_sha256") == m["files"]["strandedness_evidence"] and
            run.get("samples_sha256") == m["files"]["samples.tsv"] and
            re.fullmatch(HEX, run.get("config_sha256", "")) and run.get("command"),
            "inconsistent provenance")
    ids, genes, warnings = validate_matrices(root, m)
    require(str(len(ids)) == run.get("sample_count"), "invalid sample count")
    return {**m, "samples": ids, "genes": genes, "qc_warnings": warnings,
            "manifest_sha256": sha256(path), "execution_ready": False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--schema", action="store_true")
    mode.add_argument("--manifest", type=Path)
    args = parser.parse_args()
    try:
        print(json.dumps(schema() if args.schema else validate(args.manifest), indent=2))
    except (OSError, ValueError, csv.Error) as error:
        print(f"Invalid bulk handoff: {error}", file=sys.stderr)
        return 3
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
