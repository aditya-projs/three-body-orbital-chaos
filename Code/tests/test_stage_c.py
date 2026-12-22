"""Automated pytest suite verifying Stage B/C physics and numerical accuracy."""

from __future__ import annotations

import math
import numpy as np
import rebound

from scipy.integrate import solve_ivp

from Code.physics.diagnostics import (
    compute_conserved_quantities,
    extract_state_from_rebound,
    simo_figure_eight_ic,
    solve_kepler_equation,
    two_body_analytical_pos,
)


def test_kepler_solver_residual() -> None:
    for ecc in (0.0, 0.25, 0.5, 0.9):
        for M in (0.0, 0.7, 2.3, 5.1):
            E = solve_kepler_equation(M, ecc)
            assert abs((E - ecc * math.sin(E)) - M) < 1e-13


def test_twobody_ias15_matches_analytical_kepler() -> None:
    a, ecc, m1, m2 = 1.0, 0.5, 1.0, 1e-3
    T_orb = 2.0 * math.pi * math.sqrt(a**3 / (m1 + m2))
    r1_0, r2_0 = two_body_analytical_pos(0.0, a, ecc, m1, m2)
    v_peri = math.sqrt(((m1 + m2) / a) * (1.0 + ecc) / (1.0 - ecc))
    M_tot = m1 + m2

    sim = rebound.Simulation()
    sim.G = 1.0
    sim.integrator = "ias15"
    sim.add(m=m1, x=r1_0[0], y=r1_0[1], z=0.0, vx=0.0, vy=-(m2 / M_tot) * v_peri, vz=0.0)
    sim.add(m=m2, x=r2_0[0], y=r2_0[1], z=0.0, vx=0.0, vy=(m1 / M_tot) * v_peri, vz=0.0)

    cons0 = compute_conserved_quantities(extract_state_from_rebound(sim))
    sim.integrate(10.0 * T_orb)
    cons1 = compute_conserved_quantities(extract_state_from_rebound(sim))

    r_num = np.array([sim.particles[1].x - sim.particles[0].x, sim.particles[1].y - sim.particles[0].y, 0.0])
    r1_ex, r2_ex = two_body_analytical_pos(sim.t, a, ecc, m1, m2)
    assert np.linalg.norm(r_num - (r2_ex - r1_ex)) < 1e-11
    assert abs(cons1["E"] - cons0["E"]) / abs(cons0["E"]) < 1e-13
    assert abs(cons1["L_mag"] - cons0["L_mag"]) / abs(cons0["L_mag"]) < 1e-13


def test_figure_eight_periodicity_and_conservation() -> None:
    masses, pos, vel, period = simo_figure_eight_ic()
    sim = rebound.Simulation()
    sim.G = 1.0
    sim.integrator = "ias15"
    for m, r, v in zip(masses, pos, vel):
        sim.add(m=float(m), x=float(r[0]), y=float(r[1]), z=float(r[2]), vx=float(v[0]), vy=float(v[1]), vz=float(v[2]))

    x0 = np.array([[p.x, p.y, p.vx, p.vy] for p in sim.particles]).ravel()
    cons0 = compute_conserved_quantities(extract_state_from_rebound(sim))
    assert cons0["P_mag"] < 1e-14
    assert cons0["L_mag"] < 1e-14

    sim.integrate(period)
    xT = np.array([[p.x, p.y, p.vx, p.vy] for p in sim.particles]).ravel()
    consT = compute_conserved_quantities(extract_state_from_rebound(sim))

    # Note: Simo's printed IC has 8 decimal digits, so return precision is ~1e-7
    assert np.linalg.norm(xT - x0) < 1e-6
    assert abs(consT["E"] - cons0["E"]) / abs(cons0["E"]) < 1e-13
    assert consT["L_mag"] < 1e-13


def test_ias15_matches_scipy_dop853_on_figure8() -> None:
    masses, pos, vel, period = simo_figure_eight_ic()
    y0 = np.concatenate([pos.ravel(), vel.ravel()])

    def rhs(_t: float, y: np.ndarray) -> np.ndarray:
        r = y[:9].reshape(3, 3)
        v = y[9:].reshape(3, 3)
        a = np.zeros((3, 3))
        for i in range(3):
            for j in range(3):
                if i != j:
                    rij = r[i] - r[j]
                    a[i] -= masses[j] * rij / (np.linalg.norm(rij) ** 3)
        return np.concatenate([v.ravel(), a.ravel()])

    sol = solve_ivp(rhs, (0.0, period), y0, method="DOP853", rtol=1e-13, atol=1e-14)
    sim = rebound.Simulation()
    sim.G = 1.0
    sim.integrator = "ias15"
    for m, r, v in zip(masses, pos, vel):
        sim.add(m=float(m), x=float(r[0]), y=float(r[1]), z=float(r[2]), vx=float(v[0]), vy=float(v[1]), vz=float(v[2]))
    sim.integrate(period)
    y_reb = np.concatenate([
        np.array([[p.x, p.y, p.z] for p in sim.particles]).ravel(),
        np.array([[p.vx, p.vy, p.vz] for p in sim.particles]).ravel(),
    ])
    assert np.linalg.norm(sol.y[:, -1] - y_reb) < 1e-10
