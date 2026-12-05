"""Feeder-node voltage compliance for the stored baseline and targeted runs.

Baseline (288 runs): the stored commands of the final 50 updates are re-solved
with a freshly compiled feeder (tolerance 1e-10) and evaluated on all energized
nodes and on feeder nodes (substation nodes excluded, see node_sets.py).
Targeted primary runs (60): node voltages of the final ten stored states are
evaluated directly. Usage: python extended_studies/reclassify.py --out DIR
"""
from pathlib import Path
import sys, json, csv, argparse, collections
import numpy as np
import pandas as pd
root = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(root / 'campaigns/plant_model'), str(root / 'campaigns/plant_model/src'), str(Path(__file__).resolve().parent)]
from feeder_env import FeederBench, scenario_profile  # noqa: E402
from node_sets import feeder_mask  # noqa: E402

p = argparse.ArgumentParser(); p.add_argument('--out', type=Path, required=True); a = p.parse_args(); a.out = a.out.resolve(); a.out.mkdir(parents=True, exist_ok=True)
TOL = 1e-8


def viol(v):
    return float(np.max(np.maximum(0, np.maximum(.95 - v, v - 1.05))))


com = json.loads((root / 'campaigns/plant_model/settings/commissioning.json').read_text())
audit = pd.read_csv(root / 'record_audit/baseline_configuration_audit.csv')
rows = []; maxdiff = 0.0; solves = 0
for d in sorted((root / 'campaigns/baseline/results').iterdir()):
    tr = d / 'traces.jsonl'
    if not tr.exists() or tr.stat().st_size == 0:
        continue
    recs = collections.defaultdict(list); meta = None
    with tr.open() as fh:
        for line in fh:
            r = json.loads(line); meta = (r['feeder'], r['scenario'], r['gain']); recs[(r['factor'], r['initial'])].append(r)
    f, sc, gn = meta
    ratings = np.array(com[f]['kva'], float); lm, src, pvf = scenario_profile(15, 30, sc); pk = .82 * ratings * pvf
    b = FeederBench(f); b.set_exogenous(lm, src); b.dss.command('Set tolerance=1e-10 maxiterations=100')
    fm = np.array(feeder_mask(f, b.nodes))
    agg = collections.defaultdict(lambda: dict(all=0.0, feeder=0.0, stored_all=0.0, runs=0))
    for (fac, init), rs in recs.items():
        rs = sorted(rs, key=lambda r: r['t'])[-50:]; g = agg[fac]; g['runs'] += 1
        for r in rs:
            v = np.asarray(b.apply(pk, np.array(r['q']))[0]); solves += 1
            va = viol(v); g['all'] = max(g['all'], va); g['feeder'] = max(g['feeder'], viol(v[fm]))
            g['stored_all'] = max(g['stored_all'], r['all_peak_violation']); maxdiff = max(maxdiff, abs(va - r['all_peak_violation']))
    for fac, g in agg.items():
        ar = audit[(audit.feeder == f) & (audit.scenario == sc) & (audit.gain == gn) & np.isclose(audit.factor, fac)]
        assert len(ar) == 1; ar = ar.iloc[0]
        mon_ok = bool(ar.monitor_ok_tail); all_ok = bool(ar.all_ok_tail); feeder_ok = g['feeder'] <= TOL
        comp_all = 'All nodes comply' if all_ok else ('Monitor-only' if mon_ok else 'Monitor noncompliant')
        comp_feeder = 'Feeder nodes comply' if (feeder_ok and mon_ok) else ('Monitor-only' if mon_ok else 'Monitor noncompliant')
        rows.append(dict(feeder=f, scenario=sc, gain=gn, factor=fac, runs=g['runs'], settled=bool(ar.settled),
                         monitor_tail_violation=float(ar.monitor_tail_peak_violation), stored_all_tail_violation=g['stored_all'],
                         resolved_all_tail_violation=g['all'], resolved_feeder_tail_violation=g['feeder'],
                         compliance_all_nodes=comp_all, compliance_feeder_nodes=comp_feeder))
bl = pd.DataFrame(rows).sort_values(['feeder', 'scenario', 'gain', 'factor']); bl.to_csv(a.out / 'baseline_feeder_node_audit.csv', index=False)
tabs = {}
for col in ['compliance_all_nodes', 'compliance_feeder_nodes']:
    t = pd.crosstab(bl.settled.map({True: 'Settled', False: 'Not settled'}), bl[col]); tabs[col] = t.to_dict(); print(t)
# targeted primary runs
runs = pd.read_csv(root / 'targeted_ac/data/runs.csv'); trow = []
for _, r in runs.iterrows():
    z = np.load(root / 'targeted_ac/data' / r['trace']); fm = np.array(feeder_mask(r['feeder'], z['nodes']))
    V = z['y_all_pu'][-10:]
    trow.append(dict(feeder=r['feeder'], variant=r['variant'], start=r['start'], all_tail=viol(V), feeder_tail=viol(V[:, fm])))
tp = pd.DataFrame(trow); tp.to_csv(a.out / 'targeted_feeder_node_audit.csv', index=False)
tt = tp.groupby('feeder').agg(runs=('all_tail', 'size'), all_ok=('all_tail', lambda s: int((s <= TOL).sum())),
                              feeder_ok=('feeder_tail', lambda s: int((s <= TOL).sum())))
print(tt)
(a.out / 'reclassification_summary.json').write_text(json.dumps(dict(
    baseline_configurations=len(bl), baseline_runs=int(bl.runs.sum()), resolved_states=solves,
    max_abs_resolve_minus_stored_all_violation=maxdiff, crosstab=tabs,
    targeted=tt.reset_index().to_dict(orient='records')), indent=2, default=str))
print('solves', solves, 'max |re-solved - stored| all-node violation', maxdiff)
