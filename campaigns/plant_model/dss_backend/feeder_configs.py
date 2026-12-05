from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List


@dataclass(frozen=True)
class FeederConfig:
    feeder_id: str
    dss_filename: str
    target_buses: List[str]
    post_compile_commands: List[str] = field(default_factory=list)
    topology_disable_command: str = ''
    topology_enable_command: str = ''
    source_element_name: str = 'Vsource.Source'
    # Feeder-head bus.
    substation_bus: str = ''


def package_root() -> Path:
    return Path(__file__).resolve().parents[1]


def network_assets_dir() -> Path:
    return package_root() / 'network_assets'


FEEDER_CONFIGS: Dict[str, FeederConfig] = {
    'IEEE13': FeederConfig(
        feeder_id='IEEE13',
        dss_filename='IEEE13Nodeckt.dss',
        target_buses=['671', '675'],
        post_compile_commands=[
            'Transformer.Reg1.Taps=[1.0 1.0625]',
            'Transformer.Reg2.Taps=[1.0 1.0500]',
            'Transformer.Reg3.Taps=[1.0 1.06875]',
            'Set Controlmode=OFF',
        ],
        topology_disable_command='Disable Line.684652',
        topology_enable_command='Enable Line.684652',
        substation_bus='650',
    ),
    'IEEE123': FeederConfig(
        feeder_id='IEEE123',
        dss_filename='IEEE123.dss',
        target_buses=['83', '48'],
        post_compile_commands=['Set Controlmode=OFF'],
        # Network-change event: switching of the 600 kvar three-phase shunt
        # capacitor bank at bus 83 (the normally-open tie switches of this
        # test case terminate at dummy *_OPEN buses, so they cannot create a
        # loop; the capacitor bank is the standard impedance-changing event).
        topology_disable_command='Disable Capacitor.C83',
        topology_enable_command='Enable Capacitor.C83',
        substation_bus='150',
    ),
    'IEEE33Bw': FeederConfig(
        feeder_id='IEEE33Bw',
        dss_filename='IEEE33Bw.dss',
        target_buses=['17', '24'],
        post_compile_commands=['Set Controlmode=OFF'],
        topology_disable_command='Disable Line.b30_b31',
        topology_enable_command='Enable Line.b30_b31',
        substation_bus='0',
    ),
}


def resolve_dss_path(feeder_id: str) -> Path:
    cfg = FEEDER_CONFIGS[feeder_id]
    path = network_assets_dir() / cfg.dss_filename
    if not path.exists():
        raise FileNotFoundError(path)
    return path
