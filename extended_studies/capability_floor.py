"""Lowest maximum voltage violation found over the fixed capability box.

For each step-study configuration and each baseline feeder/scenario, a global
search (differential evolution, seed 20261202, plus all 64 capability corners)
seeks to minimize the peak violation of [0.95, 1.05] pu over three node sets: monitored
channels, all energized nodes and feeder nodes. The values are the lowest
violations found, i.e. upper bounds on the true minima. The commands never feed
the agents. The search counts each physical solve once; the reported objective counts reuse corners. An accompanying JSON output stores each selected command and its fresh-feeder voltage recheck. Usage: python extended_studies/capability_floor.py --out FILE.csv
"""
from pathlib import Path
import sys, json, csv, argparse, itertools
import numpy as np
from scipy.optimize import differential_evolution
root = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(root / 'campaigns/plant_model'), str(root / 'campaigns/plant_model/src'), str(Path(__file__).resolve().parent)]
from feeder_env import FeederBench, scenario_profile, FEEDERS  # noqa: E402
from node_sets import feeder_mask  # noqa: E402

p = argparse.ArgumentParser(); p.add_argument('--out', type=Path, required=True); p.add_argument('--case', type=int, default=None, help='optional zero-based case index'); a = p.parse_args(); a.out = a.out.resolve(); a.out.parent.mkdir(parents=True, exist_ok=True)
if any(p.exists() for p in (a.out, a.out.with_suffix('.witnesses.json'), a.out.with_suffix('.counts.json'))):
    raise FileExistsError('Use a new output file name')
configs = json.loads((root / 'targeted_ac/data/configurations.json').read_text())
com = json.loads((root / 'campaigns/plant_model/settings/commissioning.json').read_text())
cases = []
for c in configs:
    if c['variant'] == 'standard_nominal':
        cases.append(dict(study='step', feeder=c['feeder'], scenario=c['scenario'], lm=c['load_multiplier'], src=c['source_pu'],
                          p=np.asarray(c['p_kw']), cap=np.asarray(c['c']) * np.asarray(c['ratings']), monitors=c['monitor_names']))
for f in ['IEEE13', 'IEEE33Bw', 'IEEE123']:
    kva = np.asarray(FEEDERS[f]['kva'], float)
    for sc in ['normal', 'high_load', 'high_pv']:
        lm, src, pvf = scenario_profile(15, 30, sc); pk = .82 * kva * pvf
        cases.append(dict(study='baseline', feeder=f, scenario=sc, lm=lm, src=src, p=pk, cap=np.sqrt(np.maximum(kva ** 2 - pk ** 2, 0)),
                          monitors=com[f]['monitors']['local']))
rows = []; witnesses = []; calls = []
for case_index, cs in enumerate(cases):
    if a.case is not None and case_index != a.case:
        continue
    b = FeederBench(cs['feeder']); b.set_exogenous(cs['lm'], cs['src']); b.dss.command('Set tolerance=1e-10 maxiterations=100')
    nodes = list(b.nodes); idx = [b.node_index[k] for k in cs['monitors']]; fm = np.array(feeder_mask(cs['feeder'], nodes))
    sets = {'monitored': np.isin(np.arange(len(nodes)), idx), 'all_nodes': np.ones(len(nodes), bool), 'feeder_nodes': fm}
    n = len(cs['cap'])

    def volt(u):
        return np.asarray(b.apply(cs['p'], np.asarray(u) * cs['cap'])[0])
    v0 = volt(np.zeros(n))
    corners = [np.array(s, float) for s in itertools.product([-1, 1], repeat=n)]
    Vc = [volt(u) for u in corners]
    row = dict(study=cs['study'], feeder=cs['feeder'], scenario=cs['scenario'], channels=n, feeder_node_count=int(fm.sum()), all_node_count=len(nodes))
    for name, m in sets.items():
        def obj(u):
            v = volt(u)[m]
            return float(np.max(np.maximum(0, np.maximum(.95 - v, v - 1.05))))
        corner_values = [float(np.max(np.maximum(0, np.maximum(.95 - V[m], V[m] - 1.05)))) for V in Vc]
        ci = int(np.argmin(corner_values)); best_c = corner_values[ci]
        r = differential_evolution(obj, [(-1, 1)] * n, seed=20261202, maxiter=40, popsize=15, tol=1e-12, polish=True)
        row[f'zero_command_{name}'] = float(np.max(np.maximum(0, np.maximum(.95 - v0[m], v0[m] - 1.05))))
        row[f'floor_{name}'] = min(best_c, float(r.fun)); row[f'evals_{name}'] = int(r.nfev) + len(corners)
        u = corners[ci] if best_c <= float(r.fun) else np.asarray(r.x)
        witnesses.append(dict(case_index=case_index, study=cs['study'], feeder=cs['feeder'], scenario=cs['scenario'], objective=name, source='corner' if best_c <= float(r.fun) else 'differential_evolution', search_value=row[f'floor_{name}'], normalized_command=u.tolist(), q_kvar=(u*cs['cap']).tolist(), p_kw=cs['p'].tolist(), capability_kvar=cs['cap'].tolist(), load_multiplier=cs['lm'], source_pu=cs['src'], nodes=nodes, objective_mask=m.tolist(), monitor_names=cs['monitors']))
    # inverter leverage on the substation nodes over the capability corners
    dv = np.max(np.abs(np.asarray(Vc) - v0), axis=0)
    row['max_substation_leverage'] = float(dv[~fm].max()); row['min_feeder_leverage'] = float(dv[fm].min())
    calls.append(dict(case_index=case_index, objective_specific_count=sum(row[f'evals_{k}'] for k in sets), search_command_calls=1+len(corners)+sum(row[f'evals_{k}']-len(corners) for k in sets), recheck_calls=len(sets)))
    rows.append(row); print(row, flush=True)
    for w in witnesses[-3:]:
        fresh = FeederBench(cs['feeder']); fresh.set_exogenous(cs['lm'], cs['src']); fresh.dss.command('Set tolerance=1e-10 maxiterations=100')
        v = np.asarray(fresh.apply(w['p_kw'], w['q_kvar'])[0]); assert list(fresh.nodes) == w['nodes']
        w['rechecked_voltage_pu'] = v.tolist(); w['rechecked_value'] = float(np.max(np.maximum(0, np.maximum(.95-v[np.asarray(w['objective_mask'])], v[np.asarray(w['objective_mask'])]-1.05))))
        w['recheck_abs_error'] = abs(w['rechecked_value']-w['search_value'])
with a.out.open('w', newline='') as fo:
    w = csv.DictWriter(fo, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

a.out.with_suffix('.witnesses.json').write_text(json.dumps(witnesses,indent=2))

a.out.with_suffix('.counts.json').write_text(json.dumps(calls,indent=2))
