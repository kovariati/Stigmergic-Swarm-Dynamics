# Radial AC witness and 300-update step runs

## Radial witness (Section 4.6.1, Appendix E.3; Supplement S11.1)

`radial_witness.py --out DIR` checks the phase witness on the lossless radial AC branch with constant reactive injections; it is neither OpenDSS nor an interval simulation. The script first checks the analytic constants in rational arithmetic, then tests all ternary phase assignments for 2, 4, …, 16 agents and their perturbed starts. The stored outputs are in `radial_results/` (`analytic_bounds.json`, `phase_summary.csv` and the phase arrays).

## Step runs, 300 updates (Supplement S11.2)

`step_study.py --out DIR` runs the standard-band OpenDSS comparator configurations of `targeted_ac/data/` at five steps (0.8 to 0.05) for 300 updates (60 runs). It writes to an empty output directory. `step_results/` holds the recorded execution: one NPZ per run, `runs.csv`, `metadata.json`, and the audit outputs `configuration_summary.csv` and `prefix_audit.json` of `audit_step_study.py`, which checks the repeated prefixes and groups the outcomes. `plot_step_study.py --out FILE` draws the step-run figure (stored: `figures/step_runs_300.png`). The article reports the 3000-update extension of this study (`extended_studies/`).

```bash
python radial_and_step_runs/reproduce.py --out out/radial               # radial witness, audit (in place), figure; about 5 s
python radial_and_step_runs/reproduce.py --out out/radial --fresh-ac    # additionally reruns the 60 OpenDSS step runs into out/radial/fresh_ac; about 20 s
```

`requirements.txt` lists the packages used by these scripts; the root `requirements.txt` covers the whole package.
