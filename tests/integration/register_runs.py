#!/usr/bin/env python3
"""Compose the two independently installed skill CLIs against the generated fixture."""
import argparse, csv, hashlib, subprocess, uuid
from pathlib import Path
p=argparse.ArgumentParser()
p.add_argument('--project',type=Path,required=True)
p.add_argument('--skills-root',type=Path,required=True,help='Repository containing skills/bulk-rnaseq-analysis and skills/manage-research-project')
a=p.parse_args(); project=a.project.resolve(); skills=a.skills_root.resolve()/'skills'
mapper=skills/'bulk-rnaseq-analysis/scripts/build_run_registration.py'
registrar=skills/'manage-research-project/scripts/register_run.py'
python='python3'
def call(*args): subprocess.run([python,*map(str,args)],check=True)

def register(name,entry,delivery=None,parent=None):
    metadata='provenance/'+name+'-registration-'+uuid.uuid4().hex[:8]+'.json'
    command=[mapper,project,'--run','analysis/runs/bulk-rnaseq__'+name,'--entry-point',entry,
             '--analysis-id','bulk-rnaseq-integration','--output',metadata]
    if delivery: command+=['--delivery',delivery]
    if parent: command+=['--parent-run-dir','analysis/runs/bulk-rnaseq__'+parent]
    call(*command)
    call(registrar,project,'--metadata',metadata,'--apply')
    paths=[project/'provenance/RUNS.tsv',project/'provenance/ARTIFACTS.tsv']
    before=[hashlib.sha256(x.read_bytes()).hexdigest() for x in paths]
    call(registrar,project,'--metadata',metadata,'--apply')
    assert before==[hashlib.sha256(x.read_bytes()).hexdigest() for x in paths], 'Registration is not idempotent'

register('cli','backend:rnaseq-templates/templates/General/run_analysis.R','results')
register('notebook','workflows/bulk-rnaseq/RNAseq_General.executed.ipynb')
register('derivative','backend:rnaseq-templates/tests/integration/general_verify.R','relocated-delivery','cli')
with (project/'provenance/RUNS.tsv').open() as f: runs=list(csv.DictReader(f,delimiter='\t'))
with (project/'provenance/ARTIFACTS.tsv').open() as f: artifacts=list(csv.DictReader(f,delimiter='\t'))
runs=[x for x in runs if x['run_id'].startswith('bulk-rnaseq__')]
artifacts=[x for x in artifacts if x['analysis_id']=='bulk-rnaseq-integration']
assert len(runs)==3 and len({x['artifact_id'] for x in artifacts})==len(artifacts)
assert all(not x['readiness_id'] and not x['readiness_report_path'] for x in runs)
assert all(x['technical_validation_status']=='not_assessed' for x in runs)
assert any(x.get('parent_artifact_ids') for x in artifacts if x['path'].startswith('relocated-delivery/'))
print('PASS: 3 runs registered,',len(artifacts),'unique artifacts, parent delivery links, idempotent imports, no inferred scientific assessment.')
