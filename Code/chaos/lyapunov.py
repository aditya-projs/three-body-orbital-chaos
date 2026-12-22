"""Benettin shadow-orbit Finite-Time Lyapunov Exponent (FTLE) and REBOUND MEGNO wrapper."""

from __future__ import annotations

import math
from typing import Callable
import numpy as np
import rebound


def _get_state_vector(sim: rebound.Simulation, n_real: int) -> np.ndarray:
    arr = np.empty(6 * n_real, dtype=float)
    for i in range(n_real):
        p = sim.particles[i]
        arr[6 * i : 6 * i + 6] = [p.x, p.y, p.z, p.vx, p.vy, p.vz]
    return arr


def _set_state_vector(sim: rebound.Simulation, state: np.ndarray, n_real: int) -> None:
    for i in range(n_real):
        p = sim.particles[i]
        p.x, p.y, p.z, p.vx, p.vy, p.vz = state[6 * i : 6 * i + 6]


def compute_shadow_ftle(
    sim_factory: Callable[[], rebound.Simulation],
    t_max: float,
    renorm_dt: float,
    d0: float = 1e-9,
    seed: int = 12345,
    escape_dist: float | None = None,
) -> dict:
    """Compute Finite-Time Lyapunov Exponent via Benettin periodic renormalization.

    Returns dict with final ftle, time history, and early-stop metadata if escaped.
    """
    sim_ref = sim_factory()
    sim_sh = sim_factory()
    n_real = sim_ref.N_real if hasattr(sim_ref, "N_real") and sim_ref.N_real > 0 else sim_ref.N

    rng = np.random.default_rng(seed)
    delta0 = rng.normal(0.0, 1.0, size=6 * n_real)
    # Perturb only planets/non-central bodies if desired? Full 6N tangent vector is standard.
    delta0 = delta0 / np.linalg.norm(delta0) * d0

    x_ref = _get_state_vector(sim_ref, n_real)
    _set_state_vector(sim_sh, x_ref + delta0, n_real)

    sum_log = 0.0
    t_curr = 0.0
    times = []
    ftle_hist = []
    escaped = False

    n_steps = max(1, int(math.ceil(t_max / renorm_dt)))
    dt_chunk = t_max / n_steps

    for k in range(1, n_steps + 1):
        t_target = k * dt_chunk
        sim_ref.integrate(t_target)
        sim_sh.integrate(t_target)
        t_curr = sim_ref.t

        x_r = _get_state_vector(sim_ref, n_real)
        x_s = _get_state_vector(sim_sh, n_real)
        dx = x_s - x_r
        dist = float(np.linalg.norm(dx))

        if not np.isfinite(dist) or dist == 0.0:
            break

        sum_log += math.log(dist / d0)
        times.append(t_curr)
        ftle_hist.append(sum_log / t_curr)

        # Renormalize shadow trajectory onto sphere of radius d0 around x_r
        _set_state_vector(sim_sh, x_r + (d0 / dist) * dx, n_real)

        if escape_dist is not None:
            pos_r = x_r.reshape(n_real, 6)[:, :3]
            if np.max(np.linalg.norm(pos_r, axis=1)) > escape_dist:
                escaped = True
                break

    return {
        "ftle": ftle_hist[-1] if ftle_hist else math.nan,
        "t_end": t_curr,
        "escaped": escaped,
        "times": np.array(times),
        "ftle_hist": np.array(ftle_hist),
    }


def compute_variational_megno(
    sim_factory: Callable[[], rebound.Simulation],
    t_max: float,
    n_samples: int = 100,
    seed: int = 12345,
) -> dict:
    """Compute REBOUND first-order variational MEGNO <Y(t)> and MLE."""
    sim = sim_factory()
    # REBOUND's init_megno works cleanly when initialized with seed; note WHFast requires synchronized steps
    sim.init_megno(seed=seed)
    ts = np.linspace(0.0, t_max, n_samples + 1)[1:]
    megno_hist = np.empty(len(ts), dtype=float)
    lyap_hist = np.empty(len(ts), dtype=float)
    for idx, t in enumerate(ts):
        sim.integrate(t)
        megno_hist[idx] = sim.megno()
        lyap_hist[idx] = sim.lyapunov()
    return {
        "megno": float(megno_hist[-1]),
        "lyapunov": float(lyap_hist[-1]),
        "times": ts,
        "megno_hist": megno_hist,
        "lyap_hist": lyap_hist,
    }
