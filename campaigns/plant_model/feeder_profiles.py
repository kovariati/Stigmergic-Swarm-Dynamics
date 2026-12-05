"""Inverter sites, ratings and operating scenarios of the three feeders.

The definitions are copied verbatim from the simulation engine used to generate the
stored results; only these two objects are needed by FeederBench.
"""
from __future__ import annotations
import numpy as np

FEEDERS = {
    'IEEE13': {'buses':('671','675'), 'kva': (250,210,190,240,210,180)},
    'IEEE33Bw': {'buses':('17','24'), 'kva': (90,85,80,110,100,95)},
    'IEEE123': {'buses':('83','48'), 'kva': (80,75,70,100,95,90)},
}

def scenario_profile(step: int, steps: int, scenario: str):
    s=step/max(1,steps-1)
    pv_factor=0.65+0.30*np.sin(np.pi*s)**2
    if scenario=='normal':return 1.0,1.0,0.70
    if scenario=='high_pv':return 0.70,1.04,float(pv_factor)
    if scenario=='high_load':return 1.32,0.98,0.32
    raise ValueError(scenario)
