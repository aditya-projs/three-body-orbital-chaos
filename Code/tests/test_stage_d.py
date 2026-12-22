"""Pytest suite for Stage D chaos indicators (FTLE and MEGNO)."""

from __future__ import annotations

import rebound

from Code.chaos.lyapunov import compute_shadow_ftle, compute_variational_megno
from Code.physics.diagnostics import simo_figure_eight_ic


def test_kepler_orbit_is_regular_in_ftle_and_megno() -> None:
    def fac() -> rebound.Simulation:
        sim = rebound.Simulation()
        sim.G = 1.0
        sim.integrator = "ias15"
        sim.add(m=1.0)
        sim.add(m=1e-3, a=1.0, e=0.2)
        sim.move_to_com()
        return sim

    sh = compute_shadow_ftle(fac, t_max=500.0, renorm_dt=5.0, d0=1e-9)
    vm = compute_variational_megno(fac, t_max=500.0, n_samples=50)
    # Regular Kepler orbit: MEGNO -> 2.0, FTLE decays as O(ln(t)/t)
    assert sh["ftle"] < 0.02
    assert abs(vm["megno"] - 2.0) < 0.25


def test_pythagorean_three_body_is_chaotic() -> None:
    def fac() -> rebound.Simulation:
        sim = rebound.Simulation()
        sim.G = 1.0
        sim.integrator = "ias15"
        sim.add(m=3.0, x=1.0, y=3.0, z=0.0, vx=0.0, vy=0.0, vz=0.0)
        sim.add(m=4.0, x=-2.0, y=-1.0, z=0.0, vx=0.0, vy=0.0, vz=0.0)
        sim.add(m=5.0, x=1.0, y=-1.0, z=0.0, vx=0.0, vy=0.0, vz=0.0)
        sim.move_to_com()
        return sim

    sh = compute_shadow_ftle(fac, t_max=60.0, renorm_dt=0.5, d0=1e-9)
    vm = compute_variational_megno(fac, t_max=60.0, n_samples=60)
    assert sh["ftle"] > 0.2
    assert vm["megno"] > 5.0
