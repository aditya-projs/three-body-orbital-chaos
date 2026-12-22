"""Pytest checks for Stage C leapfrog dt^2 convergence and Stage F common-epoch phase conversion."""

from __future__ import annotations

import math
import numpy as np
import pandas as pd
import rebound
from pathlib import Path

from Code.exoplanets.stage_f_mc_stability import (
    G_AU_YR_MSUN,
    MJ_TO_MSUN,
    DAYS_TO_YR,
    _extract_angles,
    get_system_catalog,
)


ROOT = Path(__file__).resolve().parent.parent.parent


def test_leapfrog_second_order_scaling() -> None:
    df = pd.read_csv(ROOT / "Data" / "stage_c_convergence.csv")
    lf = df[df["integrator"] == "leapfrog"].sort_values("steps_per_orbit")
    e_160 = float(lf.loc[lf["steps_per_orbit"] == 160, "rel_dE"].iloc[0])
    e_640 = float(lf.loc[lf["steps_per_orbit"] == 640, "rel_dE"].iloc[0])
    ratio = e_160 / e_640
    # 4x smaller timestep -> 16x smaller energy error for O(dt^2)
    assert 14.0 < ratio < 18.0


def test_common_epoch_phase_extraction() -> None:
    cat = get_system_catalog()
    # TOI-216: M = lambda - varpi
    e1, Om1, om1, M1 = _extract_angles(cat["TOI-216 (Dawson+21)"]["p1"], cat["TOI-216 (Dawson+21)"]["t0_bjd"])
    assert abs(M1 - ((82.5 - 291.8) % 360.0)) < 1e-12
    assert abs(om1 - 291.8) < 1e-12
    # HD 45364: at t0 == Tp_bjd (2453375 vs 2453374), M1 = 360/P * 1 day
    _, _, _, M1_hd = _extract_angles(cat["HD 45364 (Li+22 Dyn)"]["p1"], 2453375.0)
    assert abs(M1_hd - (360.0 / 225.79)) < 1e-9


def test_rv_3d_mutual_inclination_independent_of_omega_node() -> None:
    cat = get_system_catalog()
    s = cat["HD 82943 (BB14 Table 1)"]
    assert s["p1"]["inc_sky"] == 0.0
    for d_inc in (0.0, 10.0, 20.0):
        for d_Om in (0.0, 90.0, 180.0, 270.0):
            sim = rebound.Simulation()
            sim.G = G_AU_YR_MSUN
            sim.add(m=s["m_star"])
            sim.add(m=s["p1"]["m_jup"] * MJ_TO_MSUN, P=s["p1"]["P_d"] * DAYS_TO_YR, e=s["p1"]["e"], inc=0.0, Omega=0.0, omega=1.0, M=0.5)
            sim.add(m=s["p2"]["m_jup"] * MJ_TO_MSUN, P=s["p2"]["P_d"] * DAYS_TO_YR, e=s["p2"]["e"], inc=math.radians(d_inc), Omega=math.radians(d_Om), omega=2.0, M=1.5)
            h1 = np.cross([sim.particles[1].x, sim.particles[1].y, sim.particles[1].z], [sim.particles[1].vx, sim.particles[1].vy, sim.particles[1].vz])
            h2 = np.cross([sim.particles[2].x, sim.particles[2].y, sim.particles[2].z], [sim.particles[2].vx, sim.particles[2].vy, sim.particles[2].vz])
            mut_i = math.degrees(math.acos(np.clip(np.dot(h1, h2) / (np.linalg.norm(h1) * np.linalg.norm(h2)), -1.0, 1.0)))
            assert abs(mut_i - d_inc) < 0.5
