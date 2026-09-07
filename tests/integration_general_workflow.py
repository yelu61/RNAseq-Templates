#!/usr/bin/env python3
"""Offline General CLI/notebook/derivative/export integration (R + IRkernel + nbclient).
Run with an empty --project directory, or a newly generated manager scaffold.
Uses only generated counts and local frozen references; never production data.
"""
import argparse, concurrent.futures, os, subprocess, tempfile
from pathlib import Path
import nbformat
from nbclient import NotebookClient

parser=argparse.ArgumentParser()
parser.add_argument('--project',type=Path,default=None)
args=parser.parse_args()
root=Path(__file__).resolve().parents[1]
project=(args.project or Path(tempfile.mkdtemp(prefix='rnaseq-general-integration-'))).resolve()
project.mkdir(parents=True,exist_ok=True)
for path in ('data/raw/counts.tsv','analysis/runs/bulk-rnaseq__cli','analysis/runs/bulk-rnaseq__notebook'):
    if (project/path).exists(): raise SystemExit('Refusing existing fixture/run: '+str(project/path))

def run_r(script,*arguments,log):
    with (project/log).open('w') as output:
        subprocess.run(['Rscript',str(script),*map(str,arguments)],check=True,cwd=root,
                       env={**os.environ,'RNASEQ_LIB_DIR':str(root/'RNAseq_lib')},stdout=output,stderr=subprocess.STDOUT)
run_r(root/'tests/integration/general_fixture.R',project,log='fixture.log')
config=project/'workflows/bulk-rnaseq/config.R'

def cli():
    run_r(root/'templates/General/run_analysis.R',config,project/'analysis/runs/bulk-rnaseq__cli',log='cli.log')

def notebook():
    nb=nbformat.read(root/'notebooks/RNAseq_General.ipynb',as_version=4)
    env={**os.environ,'RNASEQ_LIB_DIR':str(root/'RNAseq_lib'),'RNASEQ_CONFIG_FILE':str(config),
         'RNASEQ_RUN_DIR':str(project/'analysis/runs/bulk-rnaseq__notebook')}
    client=NotebookClient(nb,timeout=300,kernel_name='ir',resources={'metadata':{'path':str(project)}})
    try: client.execute(env=env)
    finally: nbformat.write(nb,project/'workflows/bulk-rnaseq/RNAseq_General.executed.ipynb')
    assert not any(o.get('output_type')=='error' for c in nb.cells if c.cell_type=='code' for o in c.outputs)
    assert any('image/png' in o.get('data',{}) for c in nb.cells if c.cell_type=='code' for o in c.outputs), 'No saved-figure notebook previews'
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
    pending=[pool.submit(cli),pool.submit(notebook)]
    for task in pending: task.result()
run_r(root/'tests/integration/general_verify.R',root,project,log='verify.log')
print((project/'verify.log').read_text())
print('Integration project:',project)
