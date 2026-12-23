"""v2 Review unit tests: Gladman Hill stability, nominal RV/period checks, Wilson CI, and run-count bookkeeping."""

from __future__ import annotations

import math
import pandas as pd
import rebound
from pathlib import Path

from Code.exoplanets.stage_f_mc_stability import (
    DAYS_TO_YR,
    G_AU_YR_MSUN,
    MJ_TO_MSUN,
    _extract_angles,
    get_system_catalog,
)
from Code.v2.task3_4_hill_and_fig7 import gladman_hill_metrics, wilson_ci


ROOT = Path(__file__).resolve().parent.parent.parent
AU_PER_YR_TO_MPS = 149597870700.0 / (365.25 * 86400.0)


def test_gladman_hill_matches_circular_asymptotic() -> None:
    mu = 1e-4
    alpha = 2.0 * mu
    # Gladman (1993) circular critical delta to 2nd order: 2*3^(1/6)*alpha^(1/3) + 2*3^(1/3)*alpha^(2/3)
    delta_c = 2.0 * (3.0 ** (1.0 / 6.0)) * (alpha ** (1.0 / 3.0)) + 2.0 * (3.0 ** (1.0 / 3.0)) * (alpha ** (2.0 / 3.0))
    pr_just_below = (1.0 + 0.98 * delta_c) ** 1.5
    pr_just_above = (1.0 + 1.02 * delta_c) ** 1.5
    assert not gladman_hill_metrics(mu, mu, pr_just_below, 0.0, 0.0)["hill_stable"]
    assert gladman_hill_metrics(mu, mu, pr_just_above, 0.0, 0.0)["hill_stable"]
    # Orbit crossing q2 <= Q1 check
    assert gladman_hill_metrics(mu, mu, 1.5, 0.02, 0.25)["orbit_crossing"]
    assert not gladman_hill_metrics(mu, mu, 1.5, 0.02, 0.10)["orbit_crossing"]


def test_wilson_ci_bounds() -> None:
    lo, hi = wilson_ci(0, 150)
    assert lo == 0.0
    assert 2.4 < hi < 2.6  # ~2.5% upper bound for 0/150


def test_nominal_exoplanet_periods_and_rv_amplitudes() -> None:
    # Published primary-paper K [m/s] values (where reported in primary tables)
    expected_K = {
        "HD 45364 (Li+22 Dyn)": (7.23, 18.15, 0.6),     # Li+22 Table 2 (D Quantiles)
        "HD 82943 (BB14 Table 1)": (65.4, 41.91, 2.5),  # BB14 Table 1 (Jacobi)
        "HD 82943 (BB14 Table 2 ACR)": (53.18, 41.31, 2.5),  # BB14 Table 2 (Jacobi)
        "HD 200964 (Luhn+19 Kep)": (30.9, 21.5, 1.5),   # Luhn+19 Table 3
    }
    cat = get_system_catalog()
    for label, s in cat.items():
        sim = rebound.Simulation()
        sim.G = G_AU_YR_MSUN
        sim.integrator = "ias15"
        sim.add(m=s["m_star"])
        p1, p2 = s["p1"], s["p2"]
        e1, Om1, om1, M1 = _extract_angles(p1, s["t0_bjd"])
        e2, Om2, om2, M2 = _extract_angles(p2, s["t0_bjd"])
        inc1_rv = p1["inc_sky"] if s["has_3d_obs"] else 90.0
        inc2_rv = p2["inc_sky"] if s["has_3d_obs"] else 90.0
        kw1 = dict(m=p1["m_jup"] * MJ_TO_MSUN, P=p1["P_d"] * DAYS_TO_YR, e=e1, inc=math.radians(inc1_rv), Omega=math.radians(Om1), omega=math.radians(om1), M=math.radians(M1))
        kw2 = dict(m=p2["m_jup"] * MJ_TO_MSUN, P=p2["P_d"] * DAYS_TO_YR, e=e2, inc=math.radians(inc2_rv), Omega=math.radians(Om2), omega=math.radians(om2), M=math.radians(M2))
        if s["coords"] == "astrocentric":
            sim.add(primary=sim.particles[0], **kw1)
            sim.add(primary=sim.particles[0], **kw2)
        else:
            sim.add(**kw1)
            sim.add(**kw2)
        sim.move_to_com()
        sim.integrate(0.1 * p1["P_d"] * DAYS_TO_YR)
        o1 = sim.particles[1].orbit(primary=sim.particles[0])
        o2 = sim.particles[2].orbit(primary=sim.particles[0])
        # Osculating period ratio matches published P2/P1 within ~3% (dynamical interactions shift osculating P slightly)
        assert abs((o2.P / o1.P) - (p2["P_d"] / p1["P_d"])) < 0.05

        if label in expected_K:
            K1_pub, K2_pub, tol = expected_K[label]
            for p, e_val, k_pub in [(p1, e1, K1_pub), (p2, e2, K2_pub)]:
                mp = p["m_jup"] * MJ_TO_MSUN
                mt = s["m_star"] + mp
                P_yr = p["P_d"] * DAYS_TO_YR
                k_calc = ((mp / mt) * ((2.0 * math.pi * G_AU_YR_MSUN * mt / P_yr) ** (1.0 / 3.0)) / math.sqrt(1.0 - e_val * e_val)) * AU_PER_YR_TO_MPS
                assert abs(k_calc - k_pub) < tol, f"{label}: K_calc={k_calc:.2f} vs pub={k_pub}"


def test_stage_e_run_count_bookkeeping() -> None:
    e1 = pd.read_csv(ROOT / "Data" / "stage_e1_resonance_maps.csv")
    e2 = pd.read_csv(ROOT / "Data" / "stage_e2_cross_validation.csv")
    e3 = pd.read_csv(ROOT / "Data" / "stage_e3_inclination_apsidal.csv")
    assert len(e1) == 1890
    assert len(e2) == 45
    assert len(e3) == 1600
    assert len(e1) + len(e2) + len(e3) == 3535
