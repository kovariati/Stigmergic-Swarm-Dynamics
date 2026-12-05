import argparse, ast, hashlib, json, re
from pathlib import Path
R=Path(__file__).resolve().parents[1]
def require(ok,message):
    if not ok: raise SystemExit('FAIL: '+message)
def load(p): return json.loads((R/p).read_text(encoding='utf-8'))
def check_manifest(name):
    m=load(name)
    for p,h in m.items():
        f=R/p
        require(f.is_file(),'missing '+p)
        require(hashlib.sha256(f.read_bytes()).hexdigest()==h,'hash mismatch '+p)
    print(f'{name}: {len(m)} files verified')
p=argparse.ArgumentParser(); p.add_argument('--results',action='store_true'); a=p.parse_args()
check_manifest('REPOSITORY_SHA256.json')
m=load('PROJECT_METADATA.json'); c=load('codemeta.json'); art=load('ARTICLE_METADATA.json')
require(m['title']==art['name']==c['referencePublication']['name'],'article identity mismatch')
require(m['version']==c['version'],'version mismatch')
require(m['name']==c['name'],'software identity mismatch')
if not m['authors']:
    require(not (R/'CITATION.cff').exists(),'anonymous CFF should be deferred')
    require('author' not in c and 'author' not in art,'unexpected named author metadata')
require(len(m['topics'])<=20 and all(re.fullmatch('[a-z0-9-]+',s) for s in m['topics']),'invalid topics')
for f in R.rglob('*.py'):
    if not any(x in ('.git','.venv','__pycache__','out') for x in f.relative_to(R).parts): ast.parse(f.read_text(encoding='utf-8'),filename=str(f))
r=load('analysis_data/retained_audit.json'); s=load('radial_and_step_runs/step_results/metadata.json'); t=load('extended_studies/step_results/metadata.json')
require(r['combined']['trajectories']+s['runs']+t['runs']==837,'run count')
require(r['combined']['states']+s['stored_states']+t['stored_states']==652317,'state count')
require(r['combined']['updates']+s['updates']+t['updates']==651480,'update count')
w=load('extended_studies/results/capability_counts.json'); require(sum(x['search_command_calls'] for x in w)==82895,'search calls'); require(sum(x['objective_specific_count'] for x in w)==84419,'objective counts'); require(sum(x['recheck_calls'] for x in w)==36,'fresh rechecks')
if a.results:
    require((R/'RESULTS_SHA256.json').is_file(),'extract the results archive first')
    check_manifest('RESULTS_SHA256.json')
print('PASS: repository'+(' and shipped results' if a.results else ' (source only)'))
