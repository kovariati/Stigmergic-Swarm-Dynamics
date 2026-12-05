"""Build the AC summary inputs and the configuration index from the stored campaign tables.
No physical solves.
"""
from pathlib import Path
import csv, json
root=Path(__file__).resolve().parents[1]
SOURCES={'synthetic_ac.csv':'campaigns/affine_and_synthetic_ac/extension/ac_summary.csv',
         'tuned.csv':'campaigns/retuning/results/tuned_summary.csv',
         'oracle.csv':'campaigns/retuning/results/oracle_summary.csv',
         'followup_all_runs_audited.csv':'campaigns/followup/all_runs_audited.csv'}
def rows(name):
    with (root/SOURCES[name]).open() as f:return list(csv.DictReader(f))
def count(rows,key):return sum(r[key]=='True' for r in rows)
with (root/'record_audit'/'baseline_configuration_audit.csv').open() as f: base=list(csv.DictReader(f))
assert len(base)==48
baseline=[count(base,k) for k in ('settled','monitor_ok_tail','all_ok_tail')]
synth=rows('synthetic_ac.csv'); oracle=rows('oracle.csv'); tuned=rows('tuned.csv'); assert len(synth)==54
uni=[];norm=[];viol=[]
for fac in [.5,1.3,4.]:
    ss=[r for r in synth if float(r['factor'])==fac]; assert len(ss)==18
    u=[r for r in ss if r['gains']=='uniform'];n=[r for r in ss if r['gains']!='uniform']; assert len(u)==len(n)==9
    uni.append(count(u,'settled'));norm.append(count(n,'settled'));viol.append(sum(float(r['tail_violation'])>1e-8 for r in ss))
alloc=[]
for lay in ['IEEE123','large30']:
    r=[r for r in oracle if r['layout']==lay and r['target']=='monitors']; assert len(r)==1
    tt=[float(x['monitor']) for x in tuned if x['layout']==lay]; assert len(tt)==3
    alloc.append([float(r[0]['baseline_monitor']),max(tt),float(r[0]['oracle_monitor'])])
result={'baseline':baseline,'synthetic_uniform':uni,'synthetic_normalized':norm,'synthetic_violating':viol,'allocation':alloc}
(root/'analysis_data'/'ac_summary_inputs.json').write_text(json.dumps(result,indent=2)+'\n');print(result)
# Machine-readable configuration index (individual settings preserved in the source CSVs).
with (root/'analysis_data'/'configuration_index.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['campaign','source','row','configuration','starts','steps'])
    for i,r in enumerate(base,2):w.writerow(['baseline','record_audit/baseline_configuration_audit.csv',i,'/'.join(r[k] for k in ('feeder','scenario','gain','factor')),r['initials'],r['steps']])
    for i,r in enumerate(synth,2):w.writerow(['synthetic extension',SOURCES['synthetic_ac.csv'],i,'/'.join(r[k] for k in ('n','scenario','gains','factor')),r['runs'],r['steps']])
    for i,r in enumerate(tuned,2):w.writerow(['retuned',SOURCES['tuned.csv'],i,'/'.join(r[k] for k in ('layout','start')),1,r['steps']])

    for i,r in enumerate(rows('followup_all_runs_audited.csv'),2):w.writerow(['follow-up trajectory',SOURCES['followup_all_runs_audited.csv'],i,'/'.join(r[k] for k in ('group','feeder','scenario','config','initial')),1,r['steps']])
