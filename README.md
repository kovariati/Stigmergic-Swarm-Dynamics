# Collective Stability, Oscillations and Exponential Multistability in Stigmergic Swarms with Bounded Evaporating Trails

![Software version](https://img.shields.io/badge/software-v1.0.0-5865a6)

**Code, results and reproducibility materials for an unpublished manuscript.**

**Project:** Stigmergic-Swarm-Dynamics · **Version:** `v1.0.0` · **Status:** anonymous review package. No article or software DOI has been assigned in this package. The software version v1.0.0 identifies the supplied v032 scientific result set; the associated manuscript is not yet published.

## What is this project?

Bounded, evaporating paired trails allow stigmergic agents to coordinate without a central per-step allocator in the studied controller. The material examines collective stability, loss of stability, period-two oscillations and multistability of the discrete-time trail map. Analytical constructions, affine numerical experiments, synthetic AC witnesses and quasi-static OpenDSS voltage-control studies are supplied in their original scientific directory structure.

## Key reusable findings

- Exact paired constructions enumerate 1, 3, 7, …, 255 distinct nonzero period-two cycles for 1–8 pairs (2–16 agents) under the construction assumptions; this is not a generic count for arbitrary networks. See `analysis_data/multistability_pairs.json`.
- The archived matched affine grid contains 86,592 trajectories, of which 46,857 are classified as period two; the mismatch grid contains 55,104 trajectories, of which 33,885 are classified as period two. These are designed sweep counts, not independent samples or population frequencies (`analysis_data/affine_summary.json`).
- Among 48 baseline configurations, 38 are classified as settled, 24 as monitor-compliant and 14 as all-node-compliant; these are different properties (`analysis_data/configuration_outcomes.csv`).
- The main recorded OpenDSS campaign comprises 837 runs, 652,317 stored states and 651,480 updates. Repeated starts and horizons are dependent. Separate capability searches and model-sensitivity runs are not counted in these totals.
- The capability search uses 82,895 command-level search evaluations (84,419 objective-specific counts), with 36 fresh command rechecks in the repeat search. A positive attained violation is an upper bound on the minimum, not a proof of physical infeasibility.

## Why researchers may cite or use this material

The material provides reference implementations for bounded stigmergic feedback, exact rational examples of periodic orbits, comparative affine/synthetic AC experiments, step-size and initialization sensitivity, and an evaluation protocol distinguishing voltage compliance from finite-window dynamical classifications. Any reuse must respect the applicable terms in `REUSE_POLICY.md` and the third-party notices.

**Related research areas:** stigmergy, swarm intelligence, collective stability, multistability, bounded evaporating trails, discrete-time dynamics, period-two oscillations, Volt/VAR control, distribution networks; collective oscillations; finite-window lag diagnostics; contraction certificates; decentralized reactive-power coordination; swarm feedback; IEEE distribution feeder simulations.

## Repository contents

| Path | Purpose |
|---|---|
| `campaigns/plant_model/` | Controller, feeder assets and frozen-input simulation model |
| `campaigns/` | Baseline, follow-up, retuning, affine and synthetic AC runners |
| `analysis_data/` | Analytical verifiers, compact result summaries, figure scripts |
| `sensitivity_inputs/` | Seven full-precision sensitivity envelopes |
| `targeted_ac/` | Targeted configurations and run scripts |
| `radial_and_step_runs/`, `extended_studies/` | Radial witness, step studies, capability and sensitivity audits |
| `tools/`, `tests/` | Metadata and syntax validation tools, smoke tests |
| `PROJECT_METADATA.json` | Canonical anonymous metadata |

## Quick start

```bash
python tools/validate_repository.py
python -m venv .venv
# Linux/macOS shell; OpenDSS reference platform is Linux x86_64
source .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python -m unittest discover -s tests -v
```

For full archived results, obtain `Stigmergic-Swarm-Dynamics-v1.0.0-RESULTS.zip` from the accompanying release. Extract its contents into the repository root, preserving paths. Alternatively extract `Stigmergic-Swarm-Dynamics-v1.0.0-REPRODUCIBILITY.zip` into a separate directory for a self-contained source + result layout.

```bash
python tools/validate_repository.py --results
```

The default repository check does not compare file hashes or enforce archived numerical totals. The optional `--results` check tests selected artefact presence and the v032 summary identities; it does not verify every archived file.

Run in-place scientific audits only in a disposable copy: `python analysis_data/audit_retained.py`, `python extended_studies/audit_capability_witnesses.py`. See [execution instructions](README_RUNNING.md) and [reproduction levels](REPRODUCTION_LEVELS.md) for all campaigns and caveats.

## Scope and limitations

Analytical guarantees apply to their stipulated frozen-input, bounded-trail and sensitivity assumptions, not an arbitrary time-varying power network. Finite-horizon lag tests cannot prove nonperiodicity or chaos. Weak node influence is not identically zero. Model and arithmetic sensitivity in the IEEE 123 cases limits trajectory-level portability. The archived feeder inputs are modified benchmark instances; see `FEEDER_PROVENANCE.md`. The release preserves archived numerical results, not a new independent full OpenDSS execution.

## Citation, data and licence

This version intentionally omits all project author names and personal identifiers. Anonymous citation exports are provided in `CITATION.bib` and `CITATION.ris`; `CITATION.cff` is deferred until a real author can be supplied. The project-owned source code is designated MIT by its rights holder; third-party terms remain separate. Article and software DOIs and final named citation metadata will be added only when confirmed. See [data availability](DATA_AVAILABILITY.md), [reuse policy](REUSE_POLICY.md), and [third-party notices](THIRD_PARTY_NOTICES.md). Use [CONTRIBUTING.md](CONTRIBUTING.md) for reproducibility reports.
