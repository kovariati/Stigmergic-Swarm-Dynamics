# Extended studies: step size, feeder-node metric, capability references

Scripts and results behind Sections 3.6.5–3.6.6, 4.2, 5.2, 5.4 and 5.5 of the article and Supplement S11.2 and S12. All OpenDSS runs use OpenDSSDirect.py 0.9.4, DSS-Python 0.15.7 and DSS-Python-backend 0.14.5 (DSS C-API 0.14.5), the plant model in `campaigns/plant_model` and the configurations in `targeted_ac/data/configurations.json`.

| Script | Purpose | Output |
|---|---|---|
| `node_sets.py` | Definition of the feeder-node set (substation nodes excluded: sourcebus/650/rg60 in IEEE 13, 150/150r/149 in IEEE 123, bus 0 in the 33-bus model). | — |
| `step_extended.py --out DIR` | Step study: three comparator configurations, four recorded starts, h ∈ {0.8, 0.4, 0.2, 0.1, 0.05, 0.02}, 3000 updates (72 runs). Stores trails, commands and monitored voltages per update, all-node and feeder-node extrema per update, full node voltages for the final 50 updates; checks command and trail replay. | `step_results/` (`runs.csv`, `metadata.json`, one NPZ per run) |
| `audit_step_extended.py` | Configuration summary and prefix comparison with the 300-update runs (`radial_and_step_runs/step_results`) and the 120-update comparator runs (`targeted_ac/data`). | `step_results/configuration_summary.csv`, `step_results/prefix_audit.json` |
| `capability_floor.py --out FILE` | Lowest peak violation found over the capability box (64 corners plus differential evolution, seed 20261202) for monitored channels, all nodes and feeder nodes; 3 step configurations and 9 baseline feeder/scenario cases. Upper bounds on the true minima. | `results/capability_floor.csv` (original), `results/capability_floor_rerun.csv` and `results/capability_witnesses.json` (repeat and rechecks) |
| `reclassify.py --out DIR` | Re-solves the stored commands of the final 50 updates of the 288 baseline runs (14,400 solves) and evaluates all-node and feeder-node compliance; evaluates the 60 targeted primary runs from their stored node voltages. | `results/baseline_feeder_node_audit.csv`, `results/targeted_feeder_node_audit.csv`, `results/reclassification_summary.json` |
| `verify_model_sensitivity.py --out DIR` | Six sign-only IEEE 123 reruns and one arithmetic-order rerun, 3000 updates each; original feeder unchanged. | `model_sensitivity/` (seven NPZ traces, summary and metadata) |
| `audit_capability_witnesses.py` | Audit the archived counts, commands and objective values. | `results/capability_witness_audit.json` |
| `verify_negative_retention.py [FILE]` | Exact rational check of Propositions 2–3 with negative retention a₀ = 1 − hε < 0. | `results/negative_retention.json` |
| `plot_figures.py --outdir DIR` | Article figures `standard_step` and `configuration_outcomes` (PNG 600 dpi, PDF, SVG). | figure files |

Run from the package root, for example:

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python extended_studies/step_extended.py --out out/step_check          # about 4 min
python extended_studies/reclassify.py --out out/reclass_check          # about 20 s
python extended_studies/capability_floor.py --out out/floor_check.csv  # about 2 min
python extended_studies/verify_model_sensitivity.py --out out/model_sensitivity
python extended_studies/audit_capability_witnesses.py
python extended_studies/verify_negative_retention.py
python extended_studies/audit_step_extended.py                         # in place: step_results/configuration_summary.csv, prefix_audit.json
python extended_studies/plot_figures.py --outdir out/figs
```

`step_extended.py` and `capability_floor.py` refuse to overwrite a non-empty output directory or need a new file name. Earlier independent reruns of these computations reproduced the stored 72 step runs bit for bit. The repeat capability search uses the same inputs and seed, retaining the best command for every objective and rechecking it after fresh initialization. The objective-specific count 84,419 includes corners three times; actual command-level search calls are 84,419 − 12×2×64 + 12 = 82,895 (excluding initialization). The repeat search has the same counts plus 36 separate fresh command rechecks. A new run writes `FILE.csv`, `FILE.witnesses.json` and `FILE.counts.json`; the corresponding archived files are `capability_floor_rerun.csv`, `capability_witnesses.json` and `capability_counts.json`. The earlier IEEE 123 high-load dispatch is stored in `campaigns/retuning/results/IEEE123_monitors.npz` and `oracle_summary.csv`. The witness file has 36 records, 18 zero violations confirmed, and all positive values are upper-bound references, not infeasibility certificates. The seven targeted sensitivity runs add 21,007 power-flow command evaluations and preserve the original finite-window classifications while demonstrating trajectory sensitivity at large steps. They do not prove chaos or global invariance.
