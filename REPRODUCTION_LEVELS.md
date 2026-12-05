# Reproduction levels

| Level | Command / procedure | Interpretation |
|---|---|---|
| 1 — Source + smoke | `python tools/validate_repository.py`; `python -m unittest discover -s tests -v` | Checks Python syntax, metadata, exact examples and negative-retention construction. No solver required for these checks. |
| 2 — Shipped artefacts | Extract the results asset at root; `python tools/validate_repository.py --results` | Checks selected artefact presence and archived v032 numerical summary identities; no file hashes or power-flow solves. |
| 2b — Stored-record replay | In a disposable complete copy, `python analysis_data/audit_retained.py`, `python extended_studies/audit_capability_witnesses.py`, `python extended_studies/audit_step_extended.py` | Replays stored command/trail records; not fresh AC simulation. These scripts can rewrite results. |
| 3 — Cold regeneration | Follow `README_RUNNING.md` and campaign READMEs with pinned solver and an isolated output directory. | Fresh simulations, independent of stored trajectories where the individual runner permits. No one-command complete cold runner is supplied. |
| 4 — Model sensitivity | `python extended_studies/verify_model_sensitivity.py --out out/model_sensitivity` | Additional seven finite-window tests; not a general guarantee. |

The default repository check does not enforce a fixed file snapshot. The optional archived-results check is not a full integrity verification or numerical regeneration. Some scripts require archived inputs and other campaigns' outputs; follow the documented dependency order. A fresh clone lacks the selected large artefacts required by `--results`; extract the results archive first. The original source reports earlier partial reruns and sensitivity to IEEE 123 arithmetic; these are not new execution claims.
