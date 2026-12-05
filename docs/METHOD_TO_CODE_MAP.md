# Method to code map

| Method / output | Implementation | Stored evidence |
|---|---|---|
| Paired-trail actuator and monitor | `campaigns/plant_model/src/swarm_controller.py` | campaign summaries and traces |
| Exact and signed constructions | `analysis_data/verify_analytic_examples.py`, `verify_multistability_pairs.py`, `verify_signed_mismatch.py`, `verify_extensions.py` | corresponding JSON, CSV, figures |
| Fixed metric and affine sweeps | `analysis_data/evaluate_fixed_metric.py`, `generate_results.py`, `campaigns/affine_and_synthetic_ac/run_affine_studies.py` | `analysis_data/`, campaign results |
| Baseline / follow-up / retuning | campaign runners in `campaigns/` | same campaign result directories |
| Targeted phase checks | `targeted_ac/` | data and followup |
| Radial branch and step studies | `radial_and_step_runs/`, `extended_studies/` | radial, step and model-sensitivity records |
| Capability diagnostic | `extended_studies/capability_floor.py`, `audit_capability_witnesses.py` | `extended_studies/results/` |
| Main run totals | `analysis_data/audit_retained.py` and step metadata | retained audit and step metadata |

See `README_RUNNING.md` for the supplied article section/table mapping, retained as provided. The manuscript itself was not supplied, so the mapping is not independently checked against manuscript text.
