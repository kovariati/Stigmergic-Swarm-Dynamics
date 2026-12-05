"""Configuration summary of the extended step study and prefix comparison with the
recorded 300-update step runs and the 120-update comparator runs of targeted_ac."""
from pathlib import Path
import csv, json
import numpy as np
import pandas as pd
base = Path(__file__).resolve().parent; root = base.parent
d = pd.read_csv(base / 'step_results/runs.csv'); assert len(d) == 72
out = []; pre300 = []; pre120 = []
for (f, h), g in d.groupby(['feeder', 'h'], sort=False):
    X = [np.load(base / 'step_results' / t)['x'] for t in g.trace]
    for t, x in zip(g.trace, X):
        old = root / 'radial_and_step_runs/step_results' / t
        if old.exists():
            z = np.load(old)['x']; pre300.append(float(np.max(abs(x[:len(z)] - z))))
        if h == .8:
            z = np.load(root / 'targeted_ac/data' / t.replace(f'_h0.8_', '_standard_nominal_'))['x']; pre120.append(float(np.max(abs(x[:len(z)] - z))))
    per = g.period.values; ends = np.array([x[-1] for x in X])
    out.append(dict(feeder=f, h=h, h_over_h0=float(g.h_over_h0.iloc[0]), alpha=float(g.alpha.iloc[0]), sigma=float(g.sigma.iloc[0]), tau=float(g.tau.iloc[0]),
                    fixed=int((per == 1).sum()), periodic=int((per > 1).sum()), periods=' '.join(str(int(p)) for p in per if p > 1),
                    unresolved=int((per == 0).sum()), monitor_compliant=int((g.tail_monitor_violation == 0).sum()),
                    all_node_compliant=int((g.tail_all_violation == 0).sum()), feeder_node_compliant=int((g.tail_feeder_violation == 0).sum()),
                    max_monitor_violation=float(g.tail_monitor_violation.max()), max_all_violation=float(g.tail_all_violation.max()),
                    max_feeder_violation=float(g.tail_feeder_violation.max()),
                    endpoint_diameter=float(np.max(np.ptp(ends, axis=0))), max_lag1=float(g.lag1.max())))
s = pd.DataFrame(out); s.to_csv(base / 'step_results/configuration_summary.csv', index=False)
(base / 'step_results/prefix_audit.json').write_text(json.dumps(dict(
    runs=len(d), compared_300_update_prefixes=len(pre300), max_prefix_error_300=max(pre300),
    compared_120_update_prefixes=len(pre120), max_prefix_error_120=max(pre120),
    max_command_replay_error=float(d.command_replay_error.max()), max_trail_replay_error=float(d.trail_replay_error.max())), indent=2))
print(s.to_string()); print(json.loads((base / 'step_results/prefix_audit.json').read_text()))
