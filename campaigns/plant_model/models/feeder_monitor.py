"""Phase-resolved, *feeder-wide* meter for a solved OpenDSS circuit.

Each energized physical phase node is included once. This intentionally does
not infer a three-phase voltage by duplicating a single-phase node. Nodes 0
(neutral/ground) and zero-voltage disconnected placeholders are not used in
voltage indices. Their number is logged for audit.

OpenDSS Circuit.Losses returns [W, var], so real loss in kW = W / 1000.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np

@dataclass(frozen=True)
class FeederSnapshot:
    nodes: tuple[str, ...]
    voltage_pu: np.ndarray
    loss_kw: float
    skipped_nodes: int

    def metrics(self, vmin: float = 0.95, vmax: float = 1.05) -> dict[str, float]:
        if not 0 < vmin < vmax:
            raise ValueError('invalid voltage band')
        v = self.voltage_pu
        if len(v) == 0 or not np.all(np.isfinite(v)):
            raise ValueError('no finite energized phases')
        err = v - np.clip(v, vmin, vmax)
        return {
            'min_voltage_pu': float(np.min(v)),
            'max_voltage_pu': float(np.max(v)),
            'max_violation_pu': float(np.max(np.abs(err))),
            'violation_l1_pu': float(np.sum(np.abs(err))),
            'violation_l2_pu2': float(np.sum(err**2)),
            'violating_phases': int(np.count_nonzero(err)),
            'energized_phases': len(v),
            'skipped_nodes': self.skipped_nodes,
            'loss_kw': self.loss_kw,
        }


def snapshot_opendss(dss) -> FeederSnapshot:
    """Read *all* existing bus phases; only the observer sees these values.

    Controller inputs are independently acquired through get_bus_voltages()
    for controlled buses. Feeder-wide metrics are never sent to a controller.
    """
    raw = dss.dss if hasattr(dss, 'dss') else None
    if raw is None or not hasattr(raw, 'Circuit'):
        raise TypeError('OpenDSSDirect-backed observer required')
    names, values, skipped = [], [], 0
    for bus_name in raw.Circuit.AllBusNames():
        raw.Circuit.SetActiveBus(bus_name)
        nodes = list(raw.Bus.Nodes())
        ph = list(raw.Bus.Voltages())
        base = float(raw.Bus.kVBase()) * 1000.
        if len(ph) != 2*len(nodes):
            raise RuntimeError(f'voltage/node inconsistency at bus {bus_name}')
        for j, node in enumerate(nodes):
            node = int(node)
            if node not in (1,2,3):
                continue
            vv = complex(ph[2*j],ph[2*j+1])
            if base <= 0 or not np.isfinite(vv.real) or not np.isfinite(vv.imag):
                raise RuntimeError(f'bad measurement/base at {bus_name}.{node}')
            if abs(vv) < 1.0:
                skipped += 1  # de-energized stub, not counted as a service voltage
                continue
            names.append(f'{bus_name}.{node}')
            values.append(abs(vv)/base)
    if not names:
        raise RuntimeError('No energized phase nodes found')
    # Circuit.Losses() returns two real floats in watts/var, not kW/kvar.
    losses = list(raw.Circuit.Losses())
    if len(losses) < 1 or not np.isfinite(losses[0]):
        raise RuntimeError('Unreliable circuit loss')
    return FeederSnapshot(tuple(names), np.asarray(values,dtype=float),
                          float(losses[0])/1000., skipped)
