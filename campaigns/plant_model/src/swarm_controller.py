"""Paired-trail stigmergic swarm controller for three-phase Volt/Var.

Monitor agents (one per monitored bus-phase) integrate their own constraint stress
    mu+ <- clip(mu+ + gamma (g+ - eps mu+), 0, mu_max),
    g+ = (v - (vmax - delta)) / Delta,   g- = ((vmin + delta) - v) / Delta,
with per-monitor gains gamma_m = gain_m * gamma, and publish the net trail mu+ - mu-.
Actuator agents (one per inverter phase k) compute the closed-form best response
    rho_k = Pi_[lo_k, hi_k]( -(1/r) sum_m Ghat_mk (mu+_m - mu-_m) ),
with Ghat_mk = (dV_m/dQ_k) * s_k / Delta from offline commissioning and rho = q / s the
rating-normalized reactive power. Physical command constraints |q| <= c_t and
|q - q_prev| <= ramp * c_t are enforced when simultaneously satisfiable.
The contraction certificates of the article concern the trail map with frozen inputs,
inactive ramp and sensitivities in the sampled hull.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from itertools import product
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import os as _os
import numpy as np


# --------------------------------------------------------------------------
# configuration
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class SwarmConfig:
    """Controller parameters. The defaults below are generic values; no reported experiment uses them.
    Every runner sets its design (leak, step, trail bound, tightening, gains) explicitly from the
    commissioning data in settings/ and its own protocol."""
    vmin: float = 0.95
    vmax: float = 1.05
    delta_pu: float = 0.002          # constraint tightening [pu]
    stress_scale_pu: float = 0.01    # Delta: 1 unit of stress = 0.01 pu excess
    r: float = 1.0                   # utilisation regulariser (sets price units)
    gamma: float = 0.02              # dual (stress-integration) step
    eps: float = 0.05                # dual leakage (regularisation)
    mu_max: float = 4.0              # price bound; saturation = unresolved-stress alarm (not an infeasibility proof)
    ramp_fraction: float = 0.10      # |dq| <= ramp_fraction * c_t per step
    publish_tol: float = 1e-3        # event trigger on |pi - last_sent|
    heartbeat: int = 3               # nonzero prices are re-sent at least this often
    lease: int = 6                   # receivers expire nonzero prices older than this

    def validate(self) -> None:
        if not (0 < self.vmin < self.vmax):
            raise ValueError('invalid voltage band')
        if not (0 <= self.delta_pu < 0.5*(self.vmax-self.vmin)):
            raise ValueError('invalid tightening')
        for name in ('stress_scale_pu', 'r', 'gamma', 'eps', 'mu_max', 'ramp_fraction'):
            val = getattr(self, name)
            if not (np.isfinite(val) and val > 0):
                raise ValueError(f'{name} must be positive and finite')
        if self.ramp_fraction > 1:
            raise ValueError('ramp_fraction must be <= 1')
        if self.heartbeat < 1 or self.lease < self.heartbeat:
            raise ValueError('lease must be >= heartbeat >= 1')

    def steady_state_margin_ok(self) -> bool:
        """delta >= Delta*eps*mu_max  =>  unsaturated fixed point is feasible."""
        return self.delta_pu + 1e-15 >= self.stress_scale_pu*self.eps*self.mu_max


def lease_rule(heartbeat: int, max_delay: int, n_loss: int = 2) -> int:
    """Lease rule. A settled nonzero value is re-sent every `heartbeat` steps and arrives
    within `max_delay` steps. With up to `n_loss` consecutive lost heartbeats the age of the newest
    received copy is at most (n_loss+1)*heartbeat + max_delay, so a lease of that length never
    expires a live monitor's value. A shorter lease (e.g. 6 with heartbeat 3, delay 3) lets ONE
    lost heartbeat drop a value to zero and back: a gamma-independent limit cycle."""
    if heartbeat < 1 or max_delay < 0 or n_loss < 0:
        raise ValueError('invalid protocol parameters')
    return int((n_loss+1)*heartbeat+max_delay)


# --------------------------------------------------------------------------
# monitor agent: integrates its own stress, publishes a signed price
# --------------------------------------------------------------------------
@dataclass
class MonitorAgent:
    name: str
    cfg: SwarmConfig
    mu_plus: float = 0.0
    mu_minus: float = 0.0
    last_sent: float = 0.0
    last_sent_step: int = -10**9
    saturated: bool = False
    gain: float = 1.0                 # per-monitor multiplier of cfg.gamma
    last_g_plus: float = -np.inf      # last stresses (published as 1-bit alarm flags)
    last_g_minus: float = -np.inf

    @property
    def price(self) -> float:
        return self.mu_plus - self.mu_minus

    def stress(self, v: float) -> Tuple[float, float]:
        c = self.cfg
        g_plus = (v - (c.vmax - c.delta_pu))/c.stress_scale_pu
        g_minus = ((c.vmin + c.delta_pu) - v)/c.stress_scale_pu
        return g_plus, g_minus

    def update(self, v_measured: float) -> float:
        if not np.isfinite(v_measured):
            raise ValueError(f'non-finite voltage at monitor {self.name}')
        c = self.cfg
        gp, gm = self.stress(float(v_measured))
        self.last_g_plus, self.last_g_minus = gp, gm
        g = c.gamma*self.gain
        self.mu_plus = float(np.clip(self.mu_plus + g*(gp - c.eps*self.mu_plus), 0., c.mu_max))
        self.mu_minus = float(np.clip(self.mu_minus + g*(gm - c.eps*self.mu_minus), 0., c.mu_max))
        self.saturated = bool(self.mu_plus >= c.mu_max - 1e-12 or self.mu_minus >= c.mu_max - 1e-12)
        return self.price

    def should_publish(self, step: int) -> bool:
        """Event trigger: change, or heartbeat while nonzero. Silent at rest, AFTER the final zero-price
        reset message: a price that has just become 0 is sent once more (last_sent != 0) so that the
        receivers reset it; from then on the monitor sends nothing."""
        pi = self.price
        if abs(pi - self.last_sent) > self.cfg.publish_tol:
            return True
        if pi != 0.0 and step - self.last_sent_step >= self.cfg.heartbeat:
            return True
        if pi == 0.0 and self.last_sent != 0.0:
            return True
        return False

    def mark_sent(self, step: int) -> None:
        self.last_sent = self.price
        self.last_sent_step = int(step)


# --------------------------------------------------------------------------
# price board kept by each actuator site (received, possibly stale prices)
# --------------------------------------------------------------------------
@dataclass
class PriceBoard:
    cfg: SwarmConfig
    prices: Dict[str, Tuple[float, int]] = field(default_factory=dict)  # name -> (price, source_step)

    def receive(self, name: str, price: float, source_step: int) -> None:
        if not np.isfinite(price):
            raise ValueError('non-finite price')
        old = self.prices.get(name)
        if old is None or source_step >= old[1]:      # drop out-of-order duplicates
            self.prices[name] = (float(price), int(source_step))

    def vector(self, names: Sequence[str], step: int) -> np.ndarray:
        out = np.zeros(len(names))
        for i, n in enumerate(names):
            item = self.prices.get(n)
            if item is None:
                continue
            price, src = item
            if step - src > self.cfg.lease:           # expired lease -> neutral
                continue
            out[i] = price
        return out


# --------------------------------------------------------------------------
# actuator agent: closed-form best response + physical projection
# --------------------------------------------------------------------------
def physical_box(q_prev, cap, ramp_fraction):
    """Intersection of capability and ramp; capability wins if they conflict."""
    q_prev = np.asarray(q_prev, float); cap = np.asarray(cap, float)
    lo = np.maximum(-cap, q_prev - ramp_fraction*cap)
    hi = np.minimum(cap, q_prev + ramp_fraction*cap)
    conflict = lo > hi + 1e-12
    if np.any(conflict):           # capability dropped faster than the ramp allows
        qc = np.clip(q_prev, -cap, cap)
        lo = np.where(conflict, qc, lo); hi = np.where(conflict, qc, hi)
    return lo, hi, bool(np.any(conflict))


def actuator_step(price_vec, G_cols, q_prev, cap, rating, cfg: SwarmConfig):
    """One actuator-site step. G_cols: (n_monitors, n_local) scaled sensitivities.

    Returns (q_new, diagnostics). The unconstrained target is the best response
    to the received prices; the applied command is its projection onto the
    capability box and then onto the ramp interval.
    """
    price_vec = np.asarray(price_vec, float)
    G_cols = np.asarray(G_cols, float)
    q_prev = np.asarray(q_prev, float); cap = np.asarray(cap, float)
    rating = np.asarray(rating, float)
    if G_cols.shape != (price_vec.size, q_prev.size):
        raise ValueError('G_cols shape mismatch')
    if np.any(cap < 0) or np.any(rating <= 0) or not np.all(np.isfinite(price_vec)):
        raise ValueError('invalid actuator data')
    rho_target = -(G_cols.T @ price_vec)/cfg.r
    q_target = np.clip(rho_target*rating, -cap, cap)
    lo, hi, conflict = physical_box(q_prev, cap, cfg.ramp_fraction)
    q_new = np.clip(q_target, lo, hi)
    ramp_bound = bool(np.any(np.abs(q_new - q_target) > 1e-9))
    if np.any(np.abs(q_new) > cap + 1e-9):
        raise RuntimeError('capability violated')
    if not conflict and np.any(np.abs(q_new - q_prev) > cfg.ramp_fraction*cap + 1e-9):
        raise RuntimeError('avoidable ramp violation')
    return q_new, dict(ramp_binding=ramp_bound, capability_ramp_conflict=conflict,
                       q_target=q_target)


# --------------------------------------------------------------------------
# design / certification
# --------------------------------------------------------------------------
def scale_sensitivity(J_pu_per_kvar, rating_kva, cfg: SwarmConfig):
    """Ghat = J * diag(s) / Delta  (stress units per unit of normalised Q).

    Local monitors: with PV_MONITORS=local, the monitor set is restricted to the inverter phases,
    i.e. to the first n rows (every monitor list starts with the n inverter phases; n = number of columns)."""
    J = np.asarray(J_pu_per_kvar, float)
    if _os.environ.get('PV_MONITORS') == 'local' and J.ndim >= 2 and J.shape[-2] > J.shape[-1]:
        J = J[..., :J.shape[-1], :]
    return J*np.asarray(rating_kva, float)[None, :]/cfg.stress_scale_pu


def _iteration_matrix(G_true, G_hat, P_diag, cfg: SwarmConfig, gamma, gains=None):
    """Linear part of the dual map on (mu+, mu-) in the Gamma^-1-weighted norm:

        I - Gamma^1/2 M Gamma^1/2,  Gamma = gamma*diag(gains,gains),
        M = S^T G_true diag(P) G_hat^T S / r + eps I,   S = [I, -I].
    With gains = 1 this is exactly I - gamma*M.
    """
    m = G_true.shape[0]
    core = (G_true*P_diag[None, :]) @ G_hat.T / cfg.r
    S = np.hstack([np.eye(m), -np.eye(m)])
    M = S.T @ core @ S + cfg.eps*np.eye(2*m)
    if gains is None:
        return np.eye(2*m) - gamma*M
    g = np.sqrt(gamma*np.r_[gains, gains])
    return np.eye(2*m) - g[:, None]*M*g[None, :]


def certify_contraction(G_samples: Iterable[np.ndarray], G_hat: np.ndarray,
                        cfg: SwarmConfig, gamma: Optional[float] = None,
                        max_vertices: int = 4096, gains=None) -> dict:
    """Worst-case 2-norm of the dual iteration map over the sampled envelope.

    The map is bi-affine in (G_true, P); its norm is convex in each, so the
    supremum over conv(samples) x [0,1]^n is attained at sample x vertex.
    kappa < 1  =>  contraction (given: quasi-static AC, ramp not binding,
    the samples contain the extreme Jacobians of the operating envelope).
    """
    gamma = cfg.gamma if gamma is None else float(gamma)
    G_hat = np.asarray(G_hat, float)
    n = G_hat.shape[1]
    if 2**n > max_vertices:
        raise ValueError('too many actuators for exhaustive vertex enumeration')
    worst = (-np.inf, None, None)
    sym_min = np.inf
    samples = [np.asarray(G, float) for G in G_samples]
    if not samples:
        raise ValueError('no Jacobian samples')
    for j, G in enumerate(samples):
        if G.shape != G_hat.shape:
            raise ValueError('sample shape mismatch')
        for verts in product((0., 1.), repeat=n):
            P = np.asarray(verts)
            A = _iteration_matrix(G, G_hat, P, cfg, gamma, gains)
            k = float(np.linalg.norm(A, 2))
            if k > worst[0]:
                worst = (k, j, verts)
            core = (G*P[None, :]) @ G_hat.T/cfg.r
            sym_min = min(sym_min, float(np.linalg.eigvalsh(.5*(core+core.T)).min()))
    model_error = max(float(np.linalg.norm(G - G_hat, 2)) for G in samples)
    return dict(kappa=worst[0], contraction=bool(worst[0] < 1.0), worst_sample=worst[1],
                worst_vertex=worst[2], sym_min_eig=sym_min,
                sign_condition=bool(sym_min > -cfg.r*cfg.eps/2.0),
                max_model_error_2norm=model_error, gamma=gamma)


def row_normalised_gains(G_hat):
    """gain_m = mean_m ||Ghat_m||^2 / ||Ghat_m||^2 : equal single-monitor loop gain
    (Jacobi preconditioning of the dual; each monitor needs only its own row norm)."""
    rn = (np.asarray(G_hat, float)**2).sum(axis=1)
    rn = np.where(rn > 0, rn, rn[rn > 0].mean() if np.any(rn > 0) else 1.)
    return rn.mean()/rn


def recommend_gamma(G_samples, G_hat, cfg: SwarmConfig, grid=None) -> dict:
    """Pick the gamma that minimises the certified contraction factor."""
    if grid is None:
        grid = np.geomspace(1e-4, 1.0, 41)
    best = None
    for g in grid:
        cert = certify_contraction(G_samples, G_hat, cfg, gamma=float(g))
        if best is None or cert['kappa'] < best['kappa']:
            best = cert
    return best


def gamma_upper_bound_exact_model(G_hat, cfg: SwarmConfig) -> float:
    """Exact-model necessary/sufficient bound: gamma < 2 / lambda_max(M)."""
    m = G_hat.shape[0]
    core = G_hat @ G_hat.T/cfg.r
    S = np.hstack([np.eye(m), -np.eye(m)])
    M = S.T @ core @ S + cfg.eps*np.eye(2*m)
    return float(2.0/np.linalg.eigvalsh(.5*(M+M.T)).max())


# --------------------------------------------------------------------------
# convenience: a whole swarm fleet (used by the simulators; agents stay local)
# --------------------------------------------------------------------------
class SwarmFleet:
    """Bookkeeping container. Each site only reads its own G columns and the
    prices it has received; monitors only read their own voltage."""

    def __init__(self, monitor_names: Sequence[str], G_hat: np.ndarray,
                 site_channels: Sequence[Sequence[int]], local_monitors: Sequence[Sequence[int]],
                 rating: np.ndarray, cfg: SwarmConfig, local_only: bool = False,
                 monitor_gains=None):
        cfg.validate()
        self.cfg = cfg
        self.names = list(monitor_names)
        self.G_hat = np.asarray(G_hat, float)
        if self.G_hat.shape[0] != len(self.names):
            raise ValueError('G_hat rows must match monitors')
        self.site_channels = [list(s) for s in site_channels]
        self.local_monitors = [list(m) for m in local_monitors]
        self.rating = np.asarray(rating, float)
        self.local_only = bool(local_only)
        gains = np.ones(len(self.names)) if monitor_gains is None else np.asarray(monitor_gains, float)
        if gains.shape != (len(self.names),) or np.any(gains <= 0) or not np.all(np.isfinite(gains)):
            raise ValueError('monitor_gains must be positive, one per monitor')
        self.monitors = [MonitorAgent(n, cfg, gain=float(gk)) for n, gk in zip(self.names, gains)]
        self.boards = [PriceBoard(cfg) for _ in self.site_channels]
        self.messages_sent = 0
        self.ramp_binding_steps = 0

    def observe(self, v_monitored: np.ndarray) -> np.ndarray:
        v_monitored = np.asarray(v_monitored, float)
        if v_monitored.shape != (len(self.monitors),):
            raise ValueError('monitor vector shape')
        return np.array([m.update(float(v)) for m, v in zip(self.monitors, v_monitored)])

    def outgoing(self, step: int) -> List[Tuple[int, str, float, int]]:
        """(monitor_idx, name, price, step) for every monitor that publishes.

        Prices of a site's own monitors are delivered locally (no network)."""
        out = []
        for i, m in enumerate(self.monitors):
            if m.should_publish(step):
                out.append((i, m.name, m.price, step))
                m.mark_sent(step)
        return out

    def deliver_local(self, step: int) -> None:
        for s, mons in enumerate(self.local_monitors):
            for i in mons:
                self.boards[s].receive(self.names[i], self.monitors[i].price, step)

    def commands(self, q_prev, cap, step: int):
        q_prev = np.asarray(q_prev, float); cap = np.asarray(cap, float)
        q_new = q_prev.copy(); diags = []
        for s, ch in enumerate(self.site_channels):
            names = ([self.names[i] for i in self.local_monitors[s]] if self.local_only else self.names)
            rows = (self.local_monitors[s] if self.local_only else list(range(len(self.names))))
            pv = self.boards[s].vector(names, step)
            G_cols = self.G_hat[np.ix_(rows, ch)]
            q_new[ch], d = actuator_step(pv, G_cols, q_prev[ch], cap[ch], self.rating[ch], self.cfg)
            diags.append(d)
        if any(d['ramp_binding'] for d in diags):
            self.ramp_binding_steps += 1
        return q_new, diags

    def alarms(self) -> List[str]:
        return [m.name for m in self.monitors if m.saturated]

    def active_alarms(self) -> List[str]:
        """Saturated price AND unresolved stress: the price-saturation alarm (Proposition 3)."""
        mx = self.cfg.mu_max-1e-12
        return [m.name for m in self.monitors
                if (m.mu_plus >= mx and m.last_g_plus > 0) or (m.mu_minus >= mx and m.last_g_minus > 0)]
