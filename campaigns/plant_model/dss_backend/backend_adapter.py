from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional, Protocol

import numpy as np


class OpenDSSBackend(Protocol):
    def compile(self, dss_path: Path) -> None: ...
    def command(self, text: str) -> None: ...
    def solve(self) -> None: ...
    def set_load_mult(self, value: float) -> None: ...
    def set_source_pu(self, source_element_name: str, pu: float) -> None: ...
    def get_bus_voltages(self, bus_name: str) -> np.ndarray: ...
    def get_bus_kvbase_ln(self, bus_name: str) -> float: ...
    def ensure_generators(self, target_bus: str, kv_ln: float) -> None: ...
    def set_generator_pq(self, target_bus: str, phase_number: int, p_kw: float, q_kvar: float) -> None: ...


@dataclass
class _ComWrapper:
    dss_obj: object

    def __post_init__(self) -> None:
        self.text = self.dss_obj.Text
        self.circuit = self.dss_obj.ActiveCircuit
        self.solution = self.circuit.Solution

    def compile(self, dss_path: Path) -> None:
        self.command(f'Compile "{str(dss_path)}"')

    def command(self, text: str) -> None:
        self.text.Command = str(text)

    def solve(self) -> None:
        self.solution.Solve()
        converged = getattr(self.solution, 'Converged', True)
        if not converged:
            raise RuntimeError('OpenDSS solve did not converge.')

    def set_load_mult(self, value: float) -> None:
        self.command(f'Set LoadMult={float(value):.12g}')

    def set_source_pu(self, source_element_name: str, pu: float) -> None:
        self.command(f'Edit {source_element_name} pu={float(pu):.12g}')

    def get_bus_voltages(self, bus_name: str) -> np.ndarray:
        if hasattr(self.circuit, 'SetActiveBus'):
            self.circuit.SetActiveBus(str(bus_name))
        else:
            self.circuit.set_active_bus(str(bus_name))
        bus = self.circuit.ActiveBus
        raw = list(bus.Voltages)
        nodes = list(bus.Nodes)
        out = np.full(3, np.nan + 1j * np.nan, dtype=complex)
        for idx, node in enumerate(nodes):
            if 1 <= int(node) <= 3:
                out[int(node) - 1] = complex(raw[2 * idx], raw[2 * idx + 1])
        return out

    def get_bus_kvbase_ln(self, bus_name: str) -> float:
        if hasattr(self.circuit, 'SetActiveBus'):
            self.circuit.SetActiveBus(str(bus_name))
        else:
            self.circuit.set_active_bus(str(bus_name))
        bus = self.circuit.ActiveBus
        kv_ln = float(bus.kVBase)
        if kv_ln <= 0.0:
            raise RuntimeError(f'ActiveBus.kVBase returned non-positive value for bus {bus_name}: {kv_ln}')
        return kv_ln

    def ensure_generators(self, target_bus: str, kv_ln: float) -> None:
        for ph in (1, 2, 3):
            name = f'Generator.__inj_{target_bus}_{ph}'
            self.command(
                f'New {name} phases=1 bus1={target_bus}.{ph} conn=wye model=1 '
                f'kV={float(kv_ln):.12g} kW=0 kvar=0 Vminpu=0.0 Vmaxpu=2.0 enabled=yes'
            )
        self.solve()

    def set_generator_pq(self, target_bus: str, phase_number: int, p_kw: float, q_kvar: float) -> None:
        name = f'Generator.__inj_{target_bus}_{int(phase_number)}'
        self.command(f'Edit {name} kW={float(p_kw):.12g} kvar={float(q_kvar):.12g}')


@dataclass
class _PyDssInterfaceWrapper:
    dss: object

    def compile(self, dss_path: Path) -> None:
        self.command(f'Compile "{str(dss_path)}"')

    def command(self, text: str) -> None:
        self.dss.text(text)

    def solve(self) -> None:
        self.dss.solution.solve()
        if hasattr(self.dss.solution, 'converged') and not bool(self.dss.solution.converged()):
            raise RuntimeError('OpenDSS solve did not converge.')

    def set_load_mult(self, value: float) -> None:
        self.command(f'Set LoadMult={float(value):.12g}')

    def set_source_pu(self, source_element_name: str, pu: float) -> None:
        self.command(f'Edit {source_element_name} pu={float(pu):.12g}')

    def get_bus_voltages(self, bus_name: str) -> np.ndarray:
        self.dss.circuit.set_active_bus(str(bus_name))
        raw = list(self.dss.bus.voltages())
        nodes = list(self.dss.bus.nodes())
        out = np.full(3, np.nan + 1j * np.nan, dtype=complex)
        for idx, node in enumerate(nodes):
            if 1 <= int(node) <= 3:
                out[int(node) - 1] = complex(raw[2 * idx], raw[2 * idx + 1])
        return out

    def get_bus_kvbase_ln(self, bus_name: str) -> float:
        self.dss.circuit.set_active_bus(str(bus_name))
        kv_ln = float(self.dss.bus.kv_base())
        if kv_ln <= 0.0:
            raise RuntimeError(f'bus.kv_base() returned non-positive value for bus {bus_name}: {kv_ln}')
        return kv_ln

    def ensure_generators(self, target_bus: str, kv_ln: float) -> None:
        for ph in (1, 2, 3):
            self.command(
                f'New Generator.__inj_{target_bus}_{ph} phases=1 bus1={target_bus}.{ph} conn=wye model=1 '
                f'kV={float(kv_ln):.12g} kW=0 kvar=0 Vminpu=0.0 Vmaxpu=2.0 enabled=yes'
            )
        self.solve()

    def set_generator_pq(self, target_bus: str, phase_number: int, p_kw: float, q_kvar: float) -> None:
        self.command(f'Edit Generator.__inj_{target_bus}_{int(phase_number)} kW={float(p_kw):.12g} kvar={float(q_kvar):.12g}')



@dataclass
class _OpenDSSDirectWrapper:
    dss: object

    def compile(self, dss_path: Path) -> None:
        self.command(f'Compile "{str(dss_path)}"')

    def command(self, text: str) -> None:
        self.dss.Text.Command(text)

    def solve(self) -> None:
        self.dss.Solution.Solve()
        if not bool(self.dss.Solution.Converged()):
            raise RuntimeError('OpenDSS solve did not converge.')

    def set_load_mult(self, value: float) -> None:
        self.command(f'Set LoadMult={float(value):.12g}')

    def set_source_pu(self, source_element_name: str, pu: float) -> None:
        self.command(f'Edit {source_element_name} pu={float(pu):.12g}')

    def get_bus_voltages(self, bus_name: str) -> np.ndarray:
        self.dss.Circuit.SetActiveBus(str(bus_name))
        raw = list(self.dss.Bus.Voltages())
        nodes = list(self.dss.Bus.Nodes())
        out = np.full(3, np.nan + 1j * np.nan, dtype=complex)
        for idx, node in enumerate(nodes):
            if 1 <= int(node) <= 3:
                out[int(node) - 1] = complex(raw[2 * idx], raw[2 * idx + 1])
        return out

    def get_bus_kvbase_ln(self, bus_name: str) -> float:
        self.dss.Circuit.SetActiveBus(str(bus_name))
        kv_ln = float(self.dss.Bus.kVBase())
        if kv_ln <= 0.0:
            raise RuntimeError(f'Bus.kVBase() returned non-positive value for bus {bus_name}: {kv_ln}')
        return kv_ln

    def ensure_generators(self, target_bus: str, kv_ln: float) -> None:
        for ph in (1, 2, 3):
            self.command(
                f'New Generator.__inj_{target_bus}_{ph} phases=1 bus1={target_bus}.{ph} conn=wye model=1 '
                f'kV={float(kv_ln):.12g} kW=0 kvar=0 Vminpu=0.0 Vmaxpu=2.0 enabled=yes'
            )
        self.solve()

    def set_generator_pq(self, target_bus: str, phase_number: int, p_kw: float, q_kvar: float) -> None:
        self.command(f'Edit Generator.__inj_{target_bus}_{int(phase_number)} kW={float(p_kw):.12g} kvar={float(q_kvar):.12g}')


def create_backend(preferred: Optional[str] = None) -> OpenDSSBackend:
    errors: List[str] = []

    order: List[str]
    if preferred is not None:
        order = [preferred]
    else:
        order = ['py_dss_interface', 'win32com', 'opendssdirect']

    for key in order:
        if key == 'opendssdirect':
            try:
                import opendssdirect as odd  # type: ignore
                return _OpenDSSDirectWrapper(odd)
            except Exception as exc:  # pragma: no cover - backend-specific
                errors.append(f'opendssdirect: {exc!r}')
        elif key == 'py_dss_interface':
            try:
                import py_dss_interface  # type: ignore
                return _PyDssInterfaceWrapper(py_dss_interface.DSS())
            except Exception as exc:  # pragma: no cover - backend-specific
                errors.append(f'py_dss_interface: {exc!r}')
        elif key == 'win32com':
            try:
                import win32com.client  # type: ignore
                dss_obj = win32com.client.Dispatch('OpenDSSEngine.DSS')
                started = bool(dss_obj.Start(0))
                if not started:
                    raise RuntimeError('OpenDSSEngine.DSS.Start(0) returned False')
                return _ComWrapper(dss_obj)
            except Exception as exc:  # pragma: no cover - backend-specific
                errors.append(f'win32com: {exc!r}')
        else:
            errors.append(f'Unknown backend key: {key}')

    raise ImportError(
        'Unable to initialize an OpenDSS backend. '
        'Tried: ' + '; '.join(errors) + '. '
        'Install opendssdirect.py, or py-dss-interface, or pywin32 with a '
        'registered OpenDSS COM engine.'
    )
