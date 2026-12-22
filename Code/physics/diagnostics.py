"""Exact N-body conserved-quantity diagnostics and analytical 2-body Kepler solver."""

from __future__ import annotations

import math
from dataclasses import dataclass
import numpy as np


@dataclass
class SystemState:
    masses: np.ndarray  # shape (N,)
    pos: np.ndarray     # shape (N, 3)
    vel: np.ndarray     # shape (N, 3)
    G: float = 1.0


def extract_state_from_rebound(sim) -> SystemState:
    n = sim.N_real if hasattr(sim, "N_real") and sim.N_real > 0 else sim.N
    masses = np.array([sim.particles[i].m for i in range(n)], dtype=float)
    pos = np.array([[sim.particles[i].x, sim.particles[i].y, sim.particles[i].z] for i in range(n)], dtype=float)
    vel = np.array([[sim.particles[i].vx, sim.particles[i].vy, sim.particles[i].vz] for i in range(n)], dtype=float)
    return SystemState(masses=masses, pos=pos, vel=vel, G=float(sim.G))


def compute_conserved_quantities(state: SystemState) -> dict[str, float | np.ndarray]:
    m = state.masses
    r = state.pos
    v = state.vel
    G = state.G
    n = len(m)

    M_tot = float(np.sum(m))
    P = np.sum(m[:, None] * v, axis=0)
    R_cm = np.sum(m[:, None] * r, axis=0) / M_tot
    V_cm = P / M_tot

    # Angular momentum about origin: sum m_i (r_i x v_i)
    L_vec = np.sum(m[:, None] * np.cross(r, v), axis=0)
    L_mag = float(np.linalg.norm(L_vec))

    # Kinetic energy T = 1/2 sum m_i |v_i|^2
    T = float(0.5 * np.sum(m * np.sum(v * v, axis=1)))

    # Potential energy U = -sum_{i<j} G m_i m_j / r_ij
    U = 0.0
    min_pair_dist = math.inf
    for i in range(n):
        for j in range(i + 1, n):
            d = float(np.linalg.norm(r[i] - r[j]))
            if d < min_pair_dist:
                min_pair_dist = d
            U -= G * float(m[i] * m[j]) / d

    E = T + U
    I_inert = float(np.sum(m * np.sum((r - R_cm) ** 2, axis=1)))
    virial_ratio = float(2.0 * T / abs(U)) if U != 0.0 else math.nan

    return {
        "M_tot": M_tot,
        "R_cm": R_cm,
        "V_cm": V_cm,
        "P": P,
        "P_mag": float(np.linalg.norm(P)),
        "L_vec": L_vec,
        "L_mag": L_mag,
        "T": T,
        "U": U,
        "E": E,
        "I": I_inert,
        "virial_2T_over_absU": virial_ratio,
        "min_pair_dist": min_pair_dist,
    }


def solve_kepler_equation(mean_anomaly: float, ecc: float, tol: float = 1e-14, max_iter: int = 50) -> float:
    """Solve M = E - e sin(E) for eccentric anomaly E via Newton-Raphson (0 <= e < 1)."""
    if not (0.0 <= ecc < 1.0):
        raise ValueError(f"Eccentricity must be in [0, 1), got {ecc}")
    M = math.fmod(mean_anomaly, 2.0 * math.pi)
    if M < 0.0:
        M += 2.0 * math.pi
    E = M if ecc < 0.8 else math.pi
    for _ in range(max_iter):
        f = E - ecc * math.sin(E) - M
        fp = 1.0 - ecc * math.cos(E)
        dE = -f / fp
        E += dE
        if abs(dE) < tol:
            return E
    raise RuntimeError(f"Kepler solver failed to converge for M={mean_anomaly}, e={ecc}")


def two_body_analytical_pos(t: float, a: float, ecc: float, m1: float, m2: float, G: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
    """Exact relative vector r(t) = r2(t) - r1(t) and barycentric positions in the xy-plane starting at periapsis."""
    mu_grav = G * (m1 + m2)
    n = math.sqrt(mu_grav / (a ** 3))
    M = n * t
    E_anom = solve_kepler_equation(M, ecc)
    cos_E = math.cos(E_anom)
    sin_E = math.sin(E_anom)
    sqrt_1_e2 = math.sqrt(1.0 - ecc * ecc)

    # Relative vector r = (x, y, 0)
    x_rel = a * (cos_E - ecc)
    y_rel = a * sqrt_1_e2 * sin_E
    r_mag = a * (1.0 - ecc * cos_E)
    vx_rel = -(a * n * sin_E) / (1.0 - ecc * cos_E)
    vy_rel = (a * n * sqrt_1_e2 * cos_E) / (1.0 - ecc * cos_E)

    r_rel = np.array([x_rel, y_rel, 0.0], dtype=float)
    v_rel = np.array([vx_rel, vy_rel, 0.0], dtype=float)
    # In CM frame: r1 = -(m2/M) r_rel, r2 = +(m1/M) r_rel
    M_tot = m1 + m2
    r1 = -(m2 / M_tot) * r_rel
    r2 = (m1 / M_tot) * r_rel
    return r1, r2


def simo_figure_eight_ic() -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Exact Simó initial conditions from Chenciner & Montgomery (2000), Annals of Mathematics 152, p. 881 (PDF p. 1)."""
    masses = np.array([1.0, 1.0, 1.0], dtype=float)
    x1_re, x1_im = 0.97000436, -0.24308753
    v3_re, v3_im = -0.93240737, -0.86473146
    pos = np.array(
        [
            [x1_re, x1_im, 0.0],
            [-x1_re, -x1_im, 0.0],
            [0.0, 0.0, 0.0],
        ],
        dtype=float,
    )
    vel = np.array(
        [
            [-0.5 * v3_re, -0.5 * v3_im, 0.0],
            [-0.5 * v3_re, -0.5 * v3_im, 0.0],
            [v3_re, v3_im, 0.0],
        ],
        dtype=float,
    )
    period = 6.32591398
    return masses, pos, vel, period
