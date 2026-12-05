"""Thin, explicit OpenDSS test-bench wrapper used by all OpenDSS experiments.

Uses the feeder assets in network_assets/, the site placement and kVA ratings of
feeder_profiles.FEEDERS and feeder_profiles.scenario_profile().
"""
from __future__ import annotations
import os, sys
from pathlib import Path
import numpy as np

BASE = Path(__file__).resolve().parent
for p in (BASE, BASE/'models'):
    if str(p) not in sys.path:
        sys.path.append(str(p))
from feeder_profiles import FEEDERS, scenario_profile    # noqa: E402
from dss_backend.backend_adapter import create_backend   # noqa: E402
from dss_backend.feeder_configs import FEEDER_CONFIGS, resolve_dss_path  # noqa: E402
from feeder_monitor import snapshot_opendss               # noqa: E402

VMIN, VMAX = 0.95, 1.05


class FeederBench:
    """One compiled feeder with single-phase P/Q injectors at chosen bus-phases."""

    def __init__(self, feeder: str, sites=None, kva=None):
        self.feeder = feeder
        self.cfg = FEEDER_CONFIGS[feeder]
        self.sites = tuple(sites if sites is not None else FEEDERS[feeder]['buses'])
        self.kva = np.asarray(kva if kva is not None else FEEDERS[feeder]['kva'], float)
        if self.kva.shape != (3*len(self.sites),):
            raise ValueError('kva must have 3 entries per site')
        self.dss = create_backend(preferred='opendssdirect')
        self.dss.compile(resolve_dss_path(feeder))
        for cmd in self.cfg.post_compile_commands:
            self.dss.command(cmd)
        self.dss.solve()
        for b in self.sites:
            self.dss.ensure_generators(b, self.dss.get_bus_kvbase_ln(b))
        self.dss.solve()
        self.channels = tuple((b, ph) for b in self.sites for ph in (1, 2, 3))
        self.nodes = snapshot_opendss(self.dss).nodes
        self.node_index = {n: i for i, n in enumerate(self.nodes)}

    # ---- exogenous state -------------------------------------------------
    def set_exogenous(self, load_mult: float, source_pu: float):
        self.dss.set_load_mult(float(load_mult))
        self.dss.set_source_pu(self.cfg.source_element_name, float(source_pu))

    def apply(self, p, q):
        p = np.asarray(p, float); q = np.asarray(q, float)
        for i, (b, ph) in enumerate(self.channels):
            self.dss.set_generator_pq(b, ph, float(p[i]), float(q[i]))
        self.dss.solve()
        if not self.dss.dss.Solution.Converged():
            raise RuntimeError('OpenDSS did not converge')
        snap = snapshot_opendss(self.dss)
        if snap.nodes != self.nodes:
            raise RuntimeError('node set changed')
        return snap.voltage_pu.copy(), snap.loss_kw

    def jacobian(self, p, q, delta=None):
        """Central finite-difference dV/dQ of ALL energized phases [pu/kvar]."""
        q = np.asarray(q, float)
        J = np.empty((len(self.nodes), len(q)))
        for k in range(len(q)):
            d = 1.0 if delta is None else float(delta)
            e = np.zeros_like(q); e[k] = d
            vp, _ = self.apply(p, q+e); vm, _ = self.apply(p, q-e)
            J[:, k] = (vp-vm)/(2*d)
        self.apply(p, q)
        return J


def violation(v, vmin=VMIN, vmax=VMAX):
    return np.maximum(vmin-v, 0.) + np.maximum(v-vmax, 0.)


def jv(v):
    h = violation(v)
    return float(h.sum()), float(h.max()), int(np.count_nonzero(h > 1e-9))


def operating_point(feeder, scenario, step=15, steps=30, kva=None):
    lm, src, pvf = scenario_profile(step, steps, scenario)
    kva = np.asarray(kva if kva is not None else FEEDERS[feeder]['kva'], float)
    p = .82*kva*pvf
    cap = np.sqrt(np.maximum(kva*kva-p*p, 0.))
    return lm, src, p, cap
