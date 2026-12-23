"""Tasks 5 & 6: Coordinate/RV validation, 4 inclination priors + 1/sin(i) mass scaling,
Wilson 95% CIs, 20k/100k P1 nominal horizon extensions, and MEGNO slope classification.
"""

from __future__ import annotations

import json
import math
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rebound

from Code.exoplanets.stage_f_mc_stability import (
    DAYS_TO_YR,
    G_AU_YR_MSUN,
    MJ_TO_MSUN,
    _extract_angles,
    _run_one,
    _sample_planet,
    get_system_catalog,
)
from Code.v2.task3_4_hill_and_fig7 import wilson_ci


ROOT = Path(__file__).resolve().parent.parent.parent
DATA_V2 = ROOT / "Data" / "v2"
FIG_V2 = ROOT / "Results" / "v2" / "figures"
TAB_V2 = ROOT / "Results" / "v2" / "tables"

# Conversion: 1 AU / yr = 4740.470463533349 m/s (exact IAU: 149597870700 / (365.25 * 86400))
AU_PER_YR_TO_MPS = 149597870700.0 / (365.25 * 86400.0)


def check_nominal_rv_and_periods() -> pd.DataFrame:
    """Task 5b: Short-time IAS15 integration verifying period ratio and Keplerian RV semi-amplitudes."""
    cat = get_system_catalog()
    rows = []
    for label, s in cat.items():
        sim = rebound.Simulation()
        sim.G = G_AU_YR_MSUN
        sim.integrator = "ias15"
        sim.add(m=s["m_star"])
        p1, p2 = s["p1"], s["p2"]
        e1, Om1, om1, M1 = _extract_angles(p1, s["t0_bjd"])
        e2, Om2, om2, M2 = _extract_angles(p2, s["t0_bjd"])

        # For RV check, evaluate edge-on sky projection (inc_sky=90 for RV, measured inc_sky for TOI-216)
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

        # Analytical Keplerian RV semi-amplitudes K = (m sin i / M_tot) * (2*pi*G*M_tot / P)^(1/3) / sqrt(1-e^2)
        def calc_K(p, e, inc_deg):
            m_p = p["m_jup"] * MJ_TO_MSUN
            m_tot = s["m_star"] + m_p
            P_yr = p["P_d"] * DAYS_TO_YR
            k_au_yr = (m_p * math.sin(math.radians(inc_deg)) / m_tot) * ((2.0 * math.pi * G_AU_YR_MSUN * m_tot / P_yr) ** (1.0 / 3.0)) / math.sqrt(1.0 - e * e)
            return k_au_yr * AU_PER_YR_TO_MPS

        K1_calc = calc_K(p1, e1, inc1_rv)
        K2_calc = calc_K(p2, e2, inc2_rv)

        # Short 2-outer-period integration checking instantaneous orbits and peak-to-peak stellar vz
        P2_yr = p2["P_d"] * DAYS_TO_YR
        ts = np.linspace(0.0, 2.0 * P2_yr, 400)
        vz_star = []
        pr_list = []
        for t in ts:
            if t > 0:
                sim.integrate(t)
            vz_star.append(sim.particles[0].vz * AU_PER_YR_TO_MPS)
            o1 = sim.particles[1].orbit(primary=sim.particles[0])
            o2 = sim.particles[2].orbit(primary=sim.particles[0])
            if o1.P > 0 and o2.P > 0:
                pr_list.append(o2.P / o1.P)

        rv_half_ptp = 0.5 * (max(vz_star) - min(vz_star))
        rows.append(
            {
                "system": label,
                "coords": s["coords"],
                "nominal_P_ratio_in": p2["P_d"] / p1["P_d"],
                "sim_mean_P_ratio": float(np.mean(pr_list)),
                "K1_analytic_mps": K1_calc,
                "K2_analytic_mps": K2_calc,
                "K_sum_analytic_mps": K1_calc + K2_calc,
                "sim_rv_half_ptp_mps": rv_half_ptp,
            }
        )
    df = pd.DataFrame(rows)
    df.to_csv(DATA_V2 / "task5b_nominal_rv_check.csv", index=False)
    return df


def _run_long_nominal(task: tuple) -> dict:
    label, n_orbits, n_samples = task
    s_info = get_system_catalog()[label]
    sim = rebound.Simulation()
    sim.G = G_AU_YR_MSUN
    sim.integrator = "ias15"
    sim.add(m=s_info["m_star"])
    p1, p2 = s_info["p1"], s_info["p2"]
    e1, Om1, om1, M1 = _extract_angles(p1, s_info["t0_bjd"])
    e2, Om2, om2, M2 = _extract_angles(p2, s_info["t0_bjd"])
    kw1 = dict(m=p1["m_jup"] * MJ_TO_MSUN, P=p1["P_d"] * DAYS_TO_YR, e=e1, inc=math.radians(p1["inc_sky"]), Omega=math.radians(Om1), omega=math.radians(om1), M=math.radians(M1))
    kw2 = dict(m=p2["m_jup"] * MJ_TO_MSUN, P=p2["P_d"] * DAYS_TO_YR, e=e2, inc=math.radians(p2["inc_sky"]), Omega=math.radians(Om2), omega=math.radians(om2), M=math.radians(M2))
    if s_info["coords"] == "astrocentric":
        sim.add(primary=sim.particles[0], **kw1)
        sim.add(primary=sim.particles[0], **kw2)
    else:
        sim.add(**kw1)
        sim.add(**kw2)
    sim.move_to_com()
    a1_0 = sim.particles[1].orbit(primary=sim.particles[0]).a
    a2_0 = sim.particles[2].orbit(primary=sim.particles[0]).a
    P1_yr = p1["P_d"] * DAYS_TO_YR

    sim.init_megno(seed=42)
    orb_grid = np.linspace(0.0, float(n_orbits), n_samples + 1)[1:]
    ts, meg_hist, lyap_hist = [], [], []
    unstable = False
    t_inst = math.nan
    for orb in orb_grid:
        try:
            sim.integrate(orb * P1_yr)
        except Exception:
            unstable = True
            t_inst = float(sim.t / P1_yr)
            break
        o1 = sim.particles[1].orbit(primary=sim.particles[0])
        o2 = sim.particles[2].orbit(primary=sim.particles[0])
        if o1.e >= 0.99 or o2.e >= 0.99 or o1.a <= 0 or o2.a <= 0 or abs(o1.a - a1_0) / a1_0 > 0.5 or abs(o2.a - a2_0) / a2_0 > 0.5:
            unstable = True
            t_inst = float(sim.t / P1_yr)
            break
        mval = float(sim.megno())
        if not math.isfinite(mval):
            unstable = True
            t_inst = float(sim.t / P1_yr)
            break
        ts.append(float(orb))
        meg_hist.append(mval)
        lyap_hist.append(float(sim.lyapunov()) * P1_yr)  # [P1^-1]

    # Second-half linear slope fit <Y(t)> = a + b*(t/P1)
    slope_b, slope_se, t_stat = math.nan, math.nan, math.nan
    if not unstable and len(ts) >= 20:
        half = len(ts) // 2
        th = np.array(ts[half:])
        yh = np.array(meg_hist[half:])
        slope_b, a_int = np.polyfit(th, yh, 1)
        resid = yh - (a_int + slope_b * th)
        s2 = float(np.sum(resid ** 2)) / (len(th) - 2)
        slope_se = math.sqrt(s2 / float(np.sum((th - np.mean(th)) ** 2)))
        t_stat = slope_b / slope_se if slope_se > 0 else math.nan

    def val_at(target_orb: float) -> float:
        if unstable or not ts:
            return math.nan
        idx = int(np.argmin(np.abs(np.array(ts) - target_orb)))
        return meg_hist[idx]

    return {
        "system": label,
        "n_orbits": n_orbits,
        "unstable": unstable,
        "t_inst_P1": t_inst,
        "megno_1k": val_at(1000.0),
        "megno_5k": val_at(5000.0),
        "megno_20k": val_at(20000.0) if n_orbits >= 20000 else math.nan,
        "megno_end": meg_hist[-1] if meg_hist else math.nan,
        "slope_b_per_P1": float(slope_b),
        "slope_se": float(slope_se),
        "slope_t_stat": float(t_stat),
        "ts": ts,
        "meg_hist": meg_hist,
    }


def run_inclination_priors_mc(n_mc: int = 150) -> pd.DataFrame:
    """Task 5d: Compare coplanar, uniform(0,20), Rayleigh(sigma=2), isotropic sin(i), and 1/sin(i_sky) mass scaling."""
    cat = get_system_catalog()
    rv_systems = [
        "HD 45364 (Li+22 Dyn)",
        "HD 82943 (BB14 Table 1)",
        "HD 82943 (BB14 Table 2 ACR)",
        "HD 200964 (Luhn+19 Kep)",
        "HD 200964 (Rosenthal+19 4:3 Dyn)",
    ]
    rng = np.random.default_rng(20261223)
    tasks = []
    priors = ("rayleigh_2deg", "isotropic_prograde", "mass_scaled_sin_i")
    for label in rv_systems:
        s = cat[label]
        for prior in priors:
            for _ in range(n_mc):
                m_star = max(0.1, float(rng.normal(s["m_star"], s["m_star_err"])))
                p1_s = _sample_planet(rng, s["p1"])
                p2_s = _sample_planet(rng, s["p2"])
                if prior == "rayleigh_2deg":
                    d_inc = float(np.clip(rng.rayleigh(2.0), 0.0, 45.0))
                elif prior == "isotropic_prograde":
                    # p(di) proportional to sin(di) on [0, 90 deg] => cos(di) ~ U(0, 1)
                    d_inc = math.degrees(math.acos(float(rng.uniform(0.0, 1.0))))
                elif prior == "mass_scaled_sin_i":
                    # Rayleigh(2 deg) mutual inclination + isotropic sky inclination i_sky in [20, 90] deg
                    d_inc = float(np.clip(rng.rayleigh(2.0), 0.0, 45.0))
                    cos_max = math.cos(math.radians(20.0))
                    sin_i_sky = math.sqrt(1.0 - float(rng.uniform(0.0, cos_max)) ** 2)
                    p1_s["m_jup"] = p1_s["m_jup"] / sin_i_sky
                    p2_s["m_jup"] = p2_s["m_jup"] / sin_i_sky
                d_Om = float(rng.uniform(0.0, 360.0))
                tasks.append((label, prior, s["coords"], s["t0_bjd"], m_star, p1_s, p2_s, d_inc, d_Om, 1000.0))

    t0 = time.perf_counter()
    with ProcessPoolExecutor(max_workers=8) as ex:
        rows = list(ex.map(_run_one, tasks, chunksize=8))
    print(f"Task 5d additional priors ({len(rows)} runs) finished in {time.perf_counter() - t0:.1f}s")
    df_new = pd.DataFrame(rows)
    df_new.to_csv(DATA_V2 / "task5d_inclination_priors_mc.csv", index=False)

    # Combine with baseline coplanar & uniform(0,20) from Data/stage_f_mc_results.csv for unified summary
    df_base = pd.read_csv(ROOT / "Data" / "stage_f_mc_results.csv")
    df_all = pd.concat([df_base, df_new], ignore_index=True)

    sum_rows = []
    for label in cat:
        sub_sys = df_all[df_all["system"] == label]
        for scen in dict.fromkeys(sub_sys["scenario"].tolist()):
            sub = sub_sys[sub_sys["scenario"] == scen]
            n = len(sub)
            disr = sub["unstable"]
            reg = (~disr) & (sub["megno"] <= 2.1)
            trans = (~disr) & (sub["megno"] > 2.1) & (sub["megno"] <= 3.0)
            chao = (~disr) & (sub["megno"] > 3.0)
            row = {"system": label, "prior_scenario": scen, "n": int(n)}
            for kname, mask in [("reg", reg), ("trans", trans), ("chao", chao), ("disr", disr)]:
                cnt = int(mask.sum())
                lo, hi = wilson_ci(cnt, n)
                row[f"{kname}_k"] = cnt
                row[f"{kname}_pct"] = 100.0 * cnt / n
                row[f"{kname}_ci95"] = f"[{lo:.1f}, {hi:.1f}]"
            sum_rows.append(row)
    sum_df = pd.DataFrame(sum_rows)
    sum_df.to_csv(TAB_V2 / "table_v2_mc_all_priors_wilson.csv", index=False)
    return sum_df


def run_task6_horizons() -> pd.DataFrame:
    cat = get_system_catalog()
    # 1. All 6 nominal solutions to 20,000 P1
    tasks_20k = [(lb, 20000, 200) for lb in cat]
    # 2. Four representative surviving systems to 100,000 P1
    rep_100k = [
        "HD 45364 (Li+22 Dyn)",
        "TOI-216 (Dawson+21)",
        "HD 82943 (BB14 Table 2 ACR)",
        "HD 200964 (Rosenthal+19 4:3 Dyn)",
    ]
    tasks_100k = [(lb, 100000, 250) for lb in rep_100k]

    t0 = time.perf_counter()
    with ProcessPoolExecutor(max_workers=8) as ex:
        res_20k = list(ex.map(_run_long_nominal, tasks_20k))
        res_100k = list(ex.map(_run_long_nominal, tasks_100k))
    print(f"Task 6 long nominal runs (20k + 100k) finished in {time.perf_counter() - t0:.1f}s")

    # Plot <Y>(t) curves
    FIG_V2.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.5))
    colors = {
        "HD 45364 (Li+22 Dyn)": "#1f77b4",
        "TOI-216 (Dawson+21)": "#2ca02c",
        "HD 82943 (BB14 Table 2 ACR)": "#9467bd",
        "HD 200964 (Rosenthal+19 4:3 Dyn)": "#ff7f0e",
    }
    for r in res_20k:
        if not r["unstable"] and r["system"] in colors:
            axes[0].plot(r["ts"], r["meg_hist"], lw=1.6, color=colors[r["system"]], label=r["system"])
    axes[0].axhline(2.0, color="gray", ls="--", lw=1.0, label="$\\langle Y \\rangle = 2.0$")
    axes[0].axhline(2.1, color="black", ls=":", lw=1.0, label="$\\langle Y \\rangle = 2.1$")
    axes[0].axhline(3.0, color="#d62728", ls=":", lw=1.2, label="Chaos cut $\\langle Y \\rangle = 3.0$")
    axes[0].set_xlabel("Inner Planet Orbits $t / P_1$")
    axes[0].set_ylabel("MEGNO $\\langle Y(t) \\rangle$")
    axes[0].set_title("Surviving Nominal Solutions ($0 \\to 20{,}000\\,P_1$)")
    axes[0].set_ylim(1.85, 3.15)
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(fontsize=7.5, loc="upper right")

    for r in res_100k:
        if not r["unstable"]:
            axes[1].plot(r["ts"], r["meg_hist"], lw=1.6, color=colors[r["system"]], label=f"{r['system']} (end={r['megno_end']:.3f})")
        else:
            axes[1].plot(r["ts"], r["meg_hist"], lw=1.6, color=colors[r["system"]], ls="--", label=f"{r['system']} (disr. {r['t_inst_P1']:.0f} P1)")
    axes[1].axhline(2.0, color="gray", ls="--", lw=1.0)
    axes[1].axhline(3.0, color="#d62728", ls=":", lw=1.2)
    axes[1].set_xlabel("Inner Planet Orbits $t / P_1$")
    axes[1].set_ylabel("MEGNO $\\langle Y(t) \\rangle$")
    axes[1].set_title("Extended $100{,}000\\,P_1$ Representative Verification")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend(fontsize=7.5, loc="upper left")

    fig.tight_layout()
    fig.savefig(FIG_V2 / "fig09_v2_nominal_horizons.png", dpi=300)
    fig.savefig(FIG_V2 / "fig09_v2_nominal_horizons.pdf")
    plt.close(fig)

    summary = []
    for r in res_20k + res_100k:
        summary.append({k: v for k, v in r.items() if k not in ("ts", "meg_hist")})
    df_sum = pd.DataFrame(summary)
    df_sum.to_csv(TAB_V2 / "table_v2_task6_horizons.csv", index=False)
    return df_sum


def main() -> None:
    DATA_V2.mkdir(parents=True, exist_ok=True)
    TAB_V2.mkdir(parents=True, exist_ok=True)

    rv_df = check_nominal_rv_and_periods()
    print("=== TASK 5b NOMINAL PERIOD & RV VERIFICATION ===")
    print(rv_df.to_string(index=False))

    mc_sum = run_inclination_priors_mc(n_mc=150)
    print("\n=== TASK 5d/5e ALL INCLINATION PRIORS + WILSON 95% CI ===")
    print(mc_sum.to_string(index=False))

    h_df = run_task6_horizons()
    print("\n=== TASK 6 LONG NOMINAL HORIZONS (20k & 100k P1) ===")
    print(h_df.to_string(index=False))


if __name__ == "__main__":
    main()
