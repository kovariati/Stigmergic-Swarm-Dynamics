# Targeted OpenDSS tests

Closed-loop OpenDSS tests of heterogeneous saturated capture, zero reset and the standard-band comparator on three six-channel feeder layouts (Section 5.4 of the article; Supplement S9). All recorded primary and follow-up trajectories are retained, including the unexpected and unresolved outcomes. No field validation or global nonlinear Jacobian enclosure is claimed.

## Reproduction

Run from the package root:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python targeted_ac/run_targeted.py --source campaigns/plant_model --out out/targeted                                 # 60 runs, about 5 s
python targeted_ac/followup.py --source campaigns/plant_model --data out/targeted --out out/targeted_followup          # six replays, about 6 s
python targeted_ac/local_cycle_audit.py --source campaigns/plant_model    # in place: local_cycle_audit.json
python targeted_ac/summarize.py                                           # in place: configuration_summary.csv, representative_trajectories.png
python targeted_ac/plot_local_cycles.py                                   # figures/targeted_local_cycles.pdf
```

`summarize.py`, `local_cycle_audit.py` and `plot_local_cycles.py` read the stored `data/` and `followup/` directories; to process new results, substitute their directories in a separate copy.

Solver: DSS C-API 0.14.5, OpenDSSDirect.py 0.9.4, DSS-Python 0.15.7. Seed 20261129. Solver tolerance 1e-10, maximum 100 iterations, automatic controls disabled (feeder configuration in `campaigns/plant_model/dss_backend/`), exogenous settings frozen per trajectory. Each run starts with a freshly compiled feeder, and each stored state is paired with an actual nonlinear AC solve. Normalized command and trail clipping follow the article, with no binding ramp. The algebraic replay is a consistency check, not an independent AC simulator.

## Stored data

- `data/configurations.json`: all parameters and candidate phase states; `data/runs.csv`: the 60 primary outcomes; one NPZ per run with every state, dispatch, monitor and all-node voltage and loss; `data/metadata.json`: solver, seed and counts.
- `followup/`: six independent longer replays from the same initial conditions; the stored states of the primary runs are reproduced exactly as prefixes.
- `configuration_summary.csv`: primary configuration counts; `representative_trajectories.png` is generated from the stored data.
- `run.log` and `followup.log`: console output of the two recorded executions. `pilot.log` records a preliminary execution that stopped at an assertion requiring the entire sampled near-zero radius to lie in the local basin; the final script removes that assumption and retains the outcome. The pilot repeats a prefix of the main run and is not counted. The absolute path of the execution directory in its traceback is shortened to the script name.

## Interpretation

The narrow, monitor-specific stress bands are calibrated from three nonlinear dispatch evaluations: at zero and at the two command corners. Gains and command caps are heterogeneous; the stored commissioned sensitivity matrix is perturbed entrywise and independently (up to ±12% relative per entry). A second fixed parameter perturbation (up to ±10% per nonzero entry of H, ±2.5% gain, ±2.5% of the local voltage gap at the centre, ±5% band) is applied for each mechanism and feeder. These constructed witnesses are not random samples of operating conditions or proposed operational settings. The standard-band comparator restores the tightened band 0.97–1.03 pu and keeps the tuning of the heterogeneous-cycle configuration; it is not an optimized control baseline. Physical compliance is evaluated against 0.95–1.05 pu throughout. The tests illustrate Corollary 2 and the qualitative zero-reset condition; they do not verify a global Lipschitz bound or the uniform perturbation hypothesis of Proposition 5 for nonlinear AC.
