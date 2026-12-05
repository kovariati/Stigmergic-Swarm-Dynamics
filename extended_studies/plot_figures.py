"""Figures for the extended step study and the baseline configuration outcomes.
Writes standard_step and configuration_outcomes (PNG at 600 dpi, PDF, SVG) to --outdir."""
from pathlib import Path
import argparse, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
base = Path(__file__).resolve().parent; root = base.parent
p = argparse.ArgumentParser(); p.add_argument('--outdir', type=Path, required=True); a = p.parse_args(); a.outdir.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 10, 'legend.fontsize': 8, 'axes.spines.top': False,
                     'axes.spines.right': False, 'savefig.bbox': 'tight', 'savefig.pad_inches': .06})
BLUE, ORANGE, AQUA, VIOLET, GRAY, INK, GRID = '#257de0', '#f47230', '#00a888', '#6a4ce2', '#b3b3b3', '#2b2b2b', '#e6e6e6'

# --- extended step study -------------------------------------------------------
d = pd.read_csv(base / 'step_results/runs.csv'); fl = pd.read_csv(base / 'results/capability_floor.csv'); fl = fl[fl.study == 'step']
hs = [.8, .4, .2, .1, .05, .02]; X = np.arange(len(hs))
fig, ax = plt.subplots(2, 3, figsize=(10, 5.0), sharex='col', layout='constrained')
for i, (f, label) in enumerate([('IEEE13', 'IEEE 13'), ('IEEE33Bw', '33-bus'), ('IEEE123', 'IEEE 123')]):
    t = d[d.feeder == f]; g = [t[np.isclose(t.h, h)] for h in hs]; ratio = [float(z.h_over_h0.iloc[0]) for z in g]
    fx = np.array([(z.period == 1).sum() for z in g]); pe = np.array([(z.period > 1).sum() for z in g]); un = 4 - fx - pe
    kw = dict(width=.72, edgecolor='white', linewidth=1.0)
    ax[0, i].bar(X, fx, color=BLUE, label='Fixed', **kw); ax[0, i].bar(X, pe, bottom=fx, color=ORANGE, label='Periodic', **kw)
    ax[0, i].bar(X, un, bottom=fx + pe, color=GRAY, label='Unresolved', **kw)
    ax[0, i].set(title=label, ylim=(0, 4.6), yticks=range(5))
    below = [k for k, r in enumerate(ratio) if r < 1]
    for k in below:
        ax[0, i].text(k, 4.15, 'h < h$_0$', ha='center', va='bottom', fontsize=7, color=INK)
    mon = [z.tail_monitor_violation.max() for z in g]; fe = [z.tail_feeder_violation.max() for z in g]; al = [z.tail_all_violation.max() for z in g]
    ax[1, i].plot(X, al, color=GRAY, lw=2, ls='--', marker='^', ms=6, label='All nodes')
    ax[1, i].plot(X, fe, color=AQUA, lw=2, marker='s', ms=7, mec='white', mew=1, label='Feeder nodes')
    ax[1, i].plot(X, mon, color=VIOLET, lw=1.6, marker='o', ms=4.5, mec='white', mew=.8, label='Monitored channels')
    floor = float(fl[fl.feeder == f].floor_feeder_nodes.iloc[0])
    ax[1, i].axhline(floor, color=INK, lw=1, ls=':', label='Lowest feeder-node violation\nfound over the capability box')
    ax[1, i].set(ylim=(-.002, .046), xticks=X, xticklabels=[f'{h:g}\n({r:.2g})' for h, r in zip(hs, ratio)])
    ax[1, i].set_xlabel('Step h  (h/h$_0$)')
    for r in ax[:, i]:
        r.grid(axis='y', color=GRID, lw=.6); r.set_axisbelow(True)
ax[0, 0].set_ylabel('Starts (of 4)'); ax[1, 0].set_ylabel('Peak tail violation (pu)')
h1, l1 = ax[0, 0].get_legend_handles_labels(); h2, l2 = ax[1, 2].get_legend_handles_labels()
ax[0, 1].legend(h1, l1, loc='upper center', bbox_to_anchor=(.5, 1.38), ncol=3, frameon=False)
ax[1, 1].legend(h2, l2, loc='upper center', fontsize=7, frameon=False, ncol=1)
for ext in ('png', 'pdf', 'svg'):
    fig.savefig(a.outdir / f'standard_step.{ext}', dpi=600, facecolor='white')
plt.close(fig)

# --- baseline configuration outcomes ---------------------------------------------
ac = json.loads((root / 'analysis_data/ac_summary_inputs.json').read_text())
rc = json.loads((base / 'results/reclassification_summary.json').read_text())
feeder_ok = sum(v for k, v in rc['crosstab']['compliance_feeder_nodes']['Feeder nodes comply'].items())
counts = [ac['baseline'][0], ac['baseline'][1], feeder_ok, ac['baseline'][2]]
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9), layout='constrained')
b0 = axs[0].bar(range(4), counts, color=BLUE, width=.66)
axs[0].bar_label(b0, fontsize=8, padding=2)
axs[0].set(xticks=range(4), xticklabels=['Settled', 'Monitor\ncompliant', 'Feeder-node\ncompliant', 'All-node\ncompliant'], ylim=(0, 48),
           ylabel='Configurations', title='(a) OpenDSS baseline / 48')
xx = np.arange(3); kw = dict(width=.22, edgecolor='white', linewidth=1.0)
for off, key, col, lab in [(-.23, 'synthetic_uniform', BLUE, 'Uniform settled'), (0, 'synthetic_normalized', AQUA, 'Normalized settled'),
                           (.23, 'synthetic_violating', ORANGE, 'Violating (both)')]:
    bb = axs[1].bar(xx + off, ac[key], color=col, label=lab, **kw); axs[1].bar_label(bb, fontsize=7, padding=1)
axs[1].set(xticks=xx, xticklabels=['0.5', '1.3', '4'], ylim=(0, 18), yticks=range(0, 19, 3), xlabel='Nominal step factor', title='(b) Synthetic AC / step')
axs[1].legend(fontsize=7, frameon=False, loc='upper left')
axs[1].text(.02, .62, '9 per gain;\n18 for violation', transform=axs[1].transAxes, fontsize=7, va='top')
for x_ in axs:
    x_.grid(axis='y', color=GRID, lw=.6); x_.set_axisbelow(True); x_.tick_params(axis='x', labelsize=7)
for ext in ('png', 'pdf', 'svg'):
    fig.savefig(a.outdir / f'configuration_outcomes.{ext}', dpi=600, facecolor='white')
plt.close(fig)
print('counts', counts)
