# Reproduction material

*Collective Stability, Oscillations and Exponential Multistability in Stigmergic Swarms with Bounded Evaporating Trails*

Section, table and figure numbers refer to the article (unprefixed) and its supplementary material (S-prefixed).

## Layout

| Path | Content |
|---|---|
| `campaigns/plant_model/` | Quasi-static OpenDSS bench and controller used by every OpenDSS script (see below) |
| `campaigns/baseline/` | 288 baseline trajectories (`results/`, 48 configurations), 12 longer repeats (`long/`), runners, power-flow check and record audit |
| `campaigns/followup/` | 333 follow-up trajectories (`results/`, `extended/`, `tight/`) with their protocols, audit and figures |
| `campaigns/retuning/` | Six retuned trajectories, offline dispatch diagnostic, equilibrium grid (`results/`) |
| `campaigns/affine_and_synthetic_ac/` | Affine studies (`results/`), random check and envelope values of the directional condition and synthetic AC trajectories (`extension/`), two-bus AC pilot (`ac_pilot/`), sensitivity arrays (`data/`) |
| `targeted_ac/` | 15 targeted configurations, 60 primary runs, six longer replays, local phase audit (see its README) |
| `radial_and_step_runs/` | Lossless radial AC witness (analytic constants and 2–16-agent phase checks) and the 300-update step runs (see its README) |
| `extended_studies/` | 3000-update step study, feeder-node reclassification, capability references and witness rechecks, IEEE 123 model-version and arithmetic-order audit, negative-retention check, figures `standard_step` and `configuration_outcomes` (see its README) |
| `analysis_data/` | Fixed-metric evaluation of the seven sensitivity envelopes (Supplement Tables S4–S6), exact constructions, affine sweeps, retained-trajectory audit, AC summary inputs and plots |
| `sensitivity_inputs/` | Seven full-precision sensitivity envelopes (see its README) |
| `record_audit/` | Independent replay audit of the stored baseline, follow-up and retuned records, and console logs of the audit scripts (see below) |
| `figures/`, `results/`, `extension/` | Figures of the article and its supplementary material (PNG 600 dpi, with PDF and SVG sources where available) |

### Plant model

| Path | Content |
|---|---|
| `src/swarm_controller.py` | Paired-trail monitors, closed-form actuators, physical command box |
| `feeder_env.py` | `FeederBench`: feeder compilation, phase-specific inverter injectors, frozen exogenous inputs, node voltages |
| `feeder_profiles.py` | Inverter sites, kVA ratings and the three operating scenarios |
| `dss_backend/` | OpenDSS backend wrapper and feeder configuration (regulator taps, disabled automatic controls) |
| `models/feeder_monitor.py` | Node-voltage snapshot of the solved feeder |
| `network_assets/` | IEEE 13, IEEE 123 and 33-bus feeder models (see `FEEDER_PROVENANCE.md` and `THIRD_PARTY_NOTICES.md`) |
| `settings/` | Commissioning data of the three feeders and of the PV-rich layout (sites, ratings, monitored nodes, sensitivity estimates) and the 30-channel IEEE 123 envelope |

OpenDSS scripts take the plant-model directory as an argument (`campaigns/plant_model`) or locate it from the package root.

### Design identifiers

File and table keys are file-system identifiers of the stored data. The sensitivity envelopes map to the design names of the article as follows:

| Identifier | Design |
|---|---|
| `IEEE13` | IEEE 13 A |
| `IEEE13_DENSE` | IEEE 13 B |
| `IEEE33Bw` | 33-bus |
| `IEEE123` | IEEE 123 |
| `PVRICH` | PV-rich |
| `IEEE123_10SITES` | 30 channels |
| `IEEE123_10SITES_COVER` | 30 channels, cover |

## Environment

- CPython 3.13 on Linux x86_64; `requirements.txt` pins the computational packages and records the SHA-256 of the DSS-Extensions wheels; optional rendering dependencies are separate. Solver binaries are not redistributed.
- Set `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1` for reproducible linear algebra.

```bash
python -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
```

All commands run from the package root. Scripts marked *in place* rewrite their stored outputs; run them in a copy of the package to compare with the stored files. The other scripts write to the directory given on the command line.

## Reproduction

### Analytical conditions, exact constructions and affine studies (Sections 4 and 5.1, Appendices B–E; Supplement S1, S2, S6, S8, S10)

| Command | Output | Time |
|---|---|---|
| `python analysis_data/evaluate_fixed_metric.py` (in place) | `analysis_data/fixed_metric_results.csv`: nominal ceilings, small-error ratios, directional and direct vertex ceilings (Tables S4–S6) | 10 s |
| `python analysis_data/verify_analytic_examples.py` (in place) | `analysis_data/analytic_examples.json`, `figures/two_agent_capture.*` | 5 s |
| `python analysis_data/verify_multistability_pairs.py` (in place) | `analysis_data/multistability_pairs.json`, `figures/multistability_pairs.pdf` | 1 s |
| `python analysis_data/verify_signed_mismatch.py` (in place) | `analysis_data/signed_mismatch.json`, `signed_mismatch_draws.csv`, `signed_mismatch_arrays.npz`, `figures/multistability_signed.pdf` | 1 s |
| `python analysis_data/verify_extensions.py` | console (stored: `analysis_data/verify_extensions.log`) | 1 s |
| `python analysis_data/generate_results.py` (in place) | affine grid and initial-state slices (`analysis_data/affine_*`, `initial_*`), `figures/affine_regime_sweep.*`, `affine_initial_slices.*`, `analytical_tradeoffs.*`; then runs `plot_ac_summaries.py`, which runs `build_ac_summary_inputs.py` | 10 s |
| `python analysis_data/plot_ac_summaries.py` (in place) | `analysis_data/ac_summary_inputs.json`, `configuration_index.csv`, `configuration_outcomes.csv`, `allocation_gap.csv`; `figures/allocation_gap.*` and an all-node outcome chart `configuration_outcomes_all_node.*` (the article uses `configuration_outcomes` of `extended_studies`) | 1 s |
| `python analysis_data/plot_extensions.py` (in place) | `figures/certified_basins.*`, `figures/coordination_architecture.*` | 2 s |
| `python campaigns/affine_and_synthetic_ac/run_affine_studies.py` (in place) | `campaigns/affine_and_synthetic_ac/results/` | 3 s |
| `python campaigns/affine_and_synthetic_ac/run_directional_and_synthetic_ac.py` (in place) | `campaigns/affine_and_synthetic_ac/extension/` (random check of Proposition S1, `directional_envelopes.csv`, synthetic AC) | 10 s |
| `python campaigns/affine_and_synthetic_ac/ac_pilot/run_ac_pilot.py` (in place) | `campaigns/affine_and_synthetic_ac/ac_pilot/` | 25 s |
| `python radial_and_step_runs/reproduce.py --out out/radial` | radial witness and step-run figure in `out/radial`; audit of the 300-update step runs in place | 5 s |
| `python extended_studies/verify_negative_retention.py [FILE]` | console, or `FILE` (stored: `extended_studies/results/negative_retention.json`) | 1 s |

`figures/multistability_signed.png` and the other PNGs are rendered from the PDFs by `analysis_data/convert_figures_to_png.py` (requires optional rendering dependencies; see `requirements-render.txt`). The figures `results/coupling_regions.*`, `results/two_agent_traces.pdf` and `extension/ac_high_pv.*` are the article's copies of figures written by the two `affine_and_synthetic_ac` scripts into their own directories.

### OpenDSS campaigns (Sections 5.2–5.7; Supplement S3–S5, S7, S9, S11–S12)

| Command | Output | Time |
|---|---|---|
| `python campaigns/baseline/run_opendss_partitioned.py campaigns/plant_model --output out/baseline [--feeder F --scenario S --gain G]` | baseline trajectories (`traces.jsonl`, `summary.json`, `excluded.json`) | 6–30 s per feeder/scenario/gain |
| `python campaigns/baseline/run_opendss_long.py campaigns/plant_model --output out/long ...` | longer repeats | — |
| `python campaigns/baseline/check_powerflow.py campaigns/plant_model` (in place) | `campaigns/baseline/powerflow_audit.json` | 10 s |
| `python campaigns/baseline/audit_results.py` (in place) | `campaigns/baseline/audit.json`, `summary_audited.csv` | 3 s |
| `python campaigns/followup/run_followup.py --root campaigns/plant_model --previous campaigns/baseline --group G --out out/followup_G` | follow-up group `G` | — |
| `python campaigns/followup/run_extended.py ...` (same arguments, with `--factor`, `--scenario`) | extended follow-up runs | — |
| `python campaigns/followup/reset_witness.py campaigns/plant_model` (in place) | `campaigns/followup/reset_witness.json` | 1 s |
| `python campaigns/followup/verify_coexistence.py --root campaigns/plant_model --data campaigns/followup` (in place; needs an empty `tight/`) | `campaigns/followup/tight/` | 12 s |
| `python campaigns/followup/audit_followup.py`, `make_figures.py` (in place) | `audit.json`, `all_runs_audited.csv`, `figures/` | 2 s |
| `python campaigns/retuning/diagnose.py --previous campaigns --followup campaigns/followup --output DIR` | offline dispatch diagnostic: `oracle_summary.csv`, `oracle_attempts.csv`, node-set data `*_monitors.npz`, `*_all.npz` | 60 s |
| `python campaigns/retuning/parameters.py --previous campaigns --followup campaigns/followup --output DIR` (same `DIR`, after `diagnose.py`) | equilibrium grid: `fixed_points.csv`, `fixed_point_attempts.csv`, `reachability.csv`, `scaling_audit.json`, `fp_*.npz` | 12 s |
| `python campaigns/retuning/validate_tuning.py --previous campaigns --followup campaigns/followup --output DIR --layout IEEE123 --steps 2000`, and `--layout large30` with the default 3000 updates | retuned trajectories `tuned_*.npz`, `tuned_*.csv` | 12 s (IEEE 123) |
| `python analysis_data/audit_retained.py` (in place) | `analysis_data/retained_audit.json` (run, state and update totals) | 4 s |
| targeted runs, step studies, reclassification and capability search | see `targeted_ac/README.md`, `radial_and_step_runs/README.md`, `extended_studies/README.md` | — |

The additional sensitivity and witness-audit commands are documented in `extended_studies/README.md`. The numerical trajectory checks do not certify nonperiodicity or infeasibility.

### Record audit

`record_audit/` holds an independent replay audit of the stored records: `record_audit.json` (totals and maximum command, trail and prefix errors of the baseline, longer, follow-up and retuned trajectories; selected power-flow re-solves), the configuration-level baseline table `baseline_configuration_audit.csv` (the 48 rows of `campaigns/baseline/summary_audited.csv`, agreeing to 4×10⁻¹⁴ relative, with a compliance column) and the joint counts `baseline_joint_counts.csv` derived from it. The logs are the console output of `campaigns/baseline/audit_results.py` (`baseline_replay.log`), `campaigns/followup/audit_followup.py` (`followup_replay.log`), `campaigns/baseline/check_powerflow.py` (`selected_powerflow.log`), `run_directional_and_synthetic_ac.py` (`synthetic_extension.log`) and `ac_pilot/run_ac_pilot.py` (`synthetic_pilot.log`).

## Run counts

| Study | Runs | Stored states | Updates |
|---|---:|---:|---:|
| Baseline, longer repeats, follow-up, retuned | 639 | 411,639 | 411,000 |
| Targeted primary runs and longer replays | 66 | 6,546 | 6,480 |
| Step runs, 300 updates | 60 | 18,060 | 18,000 |
| Step study, 3000 updates | 72 | 216,072 | 216,000 |
| **Total recorded OpenDSS runs** | **837** | **652,317** | **651,480** |

Separate categories: 14,400 re-solved baseline commands (feeder-node reclassification), 82,895 command-level power-flow evaluations of the original capability search (84,419 objective-specific counts, with reused corners and separate zero-command calls; excluding initialization). The repeat search uses another 82,895 calls and 36 fresh command rechecks; the seven IEEE 123 sensitivity runs add 21,000 updates/21,007 command solves, separate from the 837 main runs, 2,022 local phase and perturbation AC evaluations, 468 synthetic AC trajectories, the analytic radial-branch phase checks and the affine experiments. Repeated starts and extended horizons are dependent samples.

## Expected agreement

The supplied source documentation reports earlier re-execution with pinned packages on a second machine: every script except the complete baseline, longer-repeat and follow-up campaigns, of which two feeder/scenario/gain combinations of the baseline and one follow-up group were rerun. The curated plant model reproduces the results of the original simulation environment bit for bit. Every classification, count and table entry covered by these reruns agrees with the article and its supplementary material. Floating-point results agree with the stored files to rounding level, with these specific effects:

- the archived 3000-update step study and feeder-node reclassification previously reproduced bit for bit; the present capability search rerun reproduces the evaluation counts exactly and the reference values within 6.15×10⁻¹³ pu, with 36 fresh witness rechecks within 9.43×10⁻¹² pu;
- other OpenDSS trajectories agree to about 10⁻¹² relative; residual and error metrics of order 10⁻¹³ can differ by their own size;
- the IEEE 123 standard-band trajectories that stay unresolved within the horizon amplify rounding: the 300-update step run from the zero start at h = 0.8 differs by up to 1.5×10⁻⁹, and in the 600-update replay from the zero start the late-time lag statistics and the peak tail violation move by up to 1% (0.012843 stored, 0.012720 on another machine); the classifications are unchanged in those checks; in the additional seven targeted IEEE 123 audits, the sign change and an alternative arithmetic order preserve the numerical labels but produce large trajectory differences at h=0.8 (see `extended_studies/model_sensitivity/summary.csv`);
- the offline dispatch diagnostic is a local search from several starts: for the 30-channel layout another start can win, with a monitored witness of 0.0069312 instead of the stored 0.0069301 pu; the reported reduction of 58.4% is unchanged;
- in the equilibrium grid, several starts can reach the same fixed point with zero residual; `selected_start` then names whichever was taken first, with identical outcomes;
- `run_affine_studies.py` writes a `source_sha256` column (SHA-256 of the supplied `data/*.npz` inputs) to `envelope_comparison.csv`; design-step comparison columns are omitted.

## Licence and provenance

Project-specific licence and authorship metadata are withheld in this review package; see `REUSE_POLICY.md`. The three feeder models in `campaigns/plant_model/network_assets/` are included so that the OpenDSS simulations can be run; they derive from OpenDSS and pandapower sources and remain subject to the terms reproduced in `THIRD_PARTY_NOTICES.md`. `FEEDER_PROVENANCE.md` identifies the feeder models by SHA-256 and lists their differences from the sources. A persistent repository identifier will be added when assigned. No identifier has yet been assigned.

The versioned results and full reproduction archives accompany this package.
