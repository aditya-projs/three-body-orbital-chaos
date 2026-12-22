"""Stage F (Corrected): Common-epoch uncertainty-aware IAS15+MEGNO analysis using
published phases (Tp or lambda_0) from primary literature (no phase cherry-picking).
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


ROOT = Path(__file__).resolve().parent.parent.parent
DATA_DIR = ROOT / "Data"
FIG_DIR = ROOT / "Results" / "figures"
TAB_DIR = ROOT / "Results" / "tables"

G_AU_YR_MSUN = 4.0 * math.pi * math.pi
MJ_TO_MSUN = 9.547919e-4
DAYS_TO_YR = 1.0 / 365.25


def get_system_catalog() -> dict[str, dict]:
    """Exact published orbital parameters & common-epoch phases from primary papers + NASA Archive."""
    return {
        "HD 45364 (Li+22 Dyn)": {
            "ref": "Li et al. (2022) Table 2 (D Quantiles, epoch BJD 2453375.0)",
            "coords": "astrocentric",
            "t0_bjd": 2453375.0,
            "m_star": 0.82,
            "m_star_err": 0.05,
            "p1": {
                "P_d": 225.79, "P_d_err": 0.785,
                "e": 0.067, "e_err": 0.016,
                "omega_deg": 92.0, "omega_deg_err": 23.5,
                "Tp_bjd": 2453374.0, "Tp_bjd_err": 15.5,
                "m_jup": 0.1893, "m_jup_err": 0.00625,
                "inc_sky": 0.0, "inc_sky_err": 0.0, "Omega_sky": 0.0, "Omega_sky_err": 0.0,
            },
            "p2": {
                "P_d": 345.43, "P_d_err": 0.555,
                "e": 0.019, "e_err": 0.0105,
                "omega_deg": 244.0, "omega_deg_err": 61.0,
                "Tp_bjd": 2453306.0, "Tp_bjd_err": 58.5,
                "m_jup": 0.5490, "m_jup_err": 0.00745,
                "inc_sky": 0.0, "inc_sky_err": 0.0, "Omega_sky": 0.0, "Omega_sky_err": 0.0,
            },
            "has_3d_obs": False,
        },
        "TOI-216 (Dawson+21)": {
            "ref": "Dawson et al. (2021) Table 4 (epoch BJD 2458325.3279)",
            "coords": "astrocentric",
            "t0_bjd": 2458325.3279,
            "m_star": 0.77,
            "m_star_err": 0.03,
            "p1": {
                "P_d": 17.0968, "P_d_err": 0.0007,
                "e": 0.160, "e_err": 0.0025,
                "varpi_deg": 291.8, "varpi_deg_err": 0.9,
                "lambda_deg": 82.5, "lambda_deg_err": 0.25,
                "m_jup": 0.059, "m_jup_err": 0.002,
                "inc_sky": 88.60, "inc_sky_err": 0.035, "Omega_sky": 0.0, "Omega_sky_err": 0.0,
            },
            "p2": {
                "P_d": 34.5516, "P_d_err": 0.0003,
                "e": 0.0046, "e_err": 0.00195,
                "varpi_deg": 190.0, "varpi_deg_err": 40.0,
                "lambda_deg": 27.8, "lambda_deg_err": 1.6,
                "m_jup": 0.56, "m_jup_err": 0.02,
                "inc_sky": 89.84, "inc_sky_err": 0.09, "Omega_sky": -1.0, "Omega_sky_err": 2.0,
            },
            "has_3d_obs": True,
        },
        "HD 82943 (BB14 Table 1)": {
            "ref": "Baluev & Beauge (2014) Table 1 / NASA Archive (Jacobi, JD 2453500)",
            "coords": "jacobi",
            "t0_bjd": 2453500.0,
            "m_star": 1.13,
            "m_star_err": 0.05,
            "p1": {
                "P_d": 220.078, "P_d_err": 0.051,
                "e": 0.3663, "e_err": 0.0097,
                "omega_deg": 117.2, "omega_deg_err": 1.7,
                "lambda_deg": 308.7, "lambda_deg_err": 1.4,
                "m_jup": 1.959, "m_jup_err": 0.047,
                "inc_sky": 0.0, "inc_sky_err": 0.0, "Omega_sky": 0.0, "Omega_sky_err": 0.0,
            },
            "p2": {
                "P_d": 441.47, "P_d_err": 0.35,
                "e": 0.162, "e_err": 0.036,
                "omega_deg": 300.9, "omega_deg_err": 3.4,
                "lambda_deg": 216.4, "lambda_deg_err": 1.0,
                "m_jup": 1.681, "m_jup_err": 0.028,
                "inc_sky": 0.0, "inc_sky_err": 0.0, "Omega_sky": 0.0, "Omega_sky_err": 0.0,
            },
            "has_3d_obs": False,
        },
        "HD 82943 (BB14 Table 2 ACR)": {
            "ref": "Baluev & Beauge (2014) Table 2 ACR fit (Jacobi, JD 2453500)",
            "coords": "jacobi",
            "t0_bjd": 2453500.0,
            "m_star": 1.13,
            "m_star_err": 0.05,
            "p1": {
                "P_d": 220.067, "P_d_err": 0.042,
                "e": 0.432, "e_err": 0.013,
                "omega_deg": 120.9, "omega_deg_err": 1.3,
                "lambda_deg": 309.84, "lambda_deg_err": 0.57,
                "m_jup": 1.545, "m_jup_err": 0.023,
                "inc_sky": 0.0, "inc_sky_err": 0.0, "Omega_sky": 0.0, "Omega_sky_err": 0.0,
            },
            "p2": {
                "P_d": 439.611, "P_d_err": 0.094,
                "e": 0.1468, "e_err": 0.0068,
                "omega_deg": 120.9, "omega_deg_err": 1.3,
                "lambda_deg": 216.36, "lambda_deg_err": 0.82,
                "m_jup": 1.658, "m_jup_err": 0.028,
                "inc_sky": 0.0, "inc_sky_err": 0.0, "Omega_sky": 0.0, "Omega_sky_err": 0.0,
            },
            "has_3d_obs": False,
        },
        "HD 200964 (Luhn+19 Kep)": {
            "ref": "Luhn et al. (2019) Table 3 / NASA Archive Keplerian fit (epoch JD 2455350)",
            "coords": "astrocentric",
            "t0_bjd": 2455350.0,
            "m_star": 1.39,
            "m_star_err": 0.05,
            "p1": {
                "P_d": 606.3, "P_d_err": 3.8,
                "e": 0.087, "e_err": 0.035,
                "omega_deg": 133.0, "omega_deg_err": 30.0,
                "Tp_bjd": 2455350.0, "Tp_bjd_err": 49.0,
                "m_jup": 1.599, "m_jup_err": 0.067,
                "inc_sky": 0.0, "inc_sky_err": 0.0, "Omega_sky": 0.0, "Omega_sky_err": 0.0,
            },
            "p2": {
                "P_d": 852.5, "P_d_err": 7.1,
                "e": 0.243, "e_err": 0.047,
                "omega_deg": 301.0, "omega_deg_err": 13.0,
                "Tp_bjd": 2455044.0, "Tp_bjd_err": 29.0,
                "m_jup": 1.214, "m_jup_err": 0.072,
                "inc_sky": 0.0, "inc_sky_err": 0.0, "Omega_sky": 0.0, "Omega_sky_err": 0.0,
            },
            "has_3d_obs": False,
        },
        "HD 200964 (Rosenthal+19 4:3 Dyn)": {
            "ref": "arXiv:1908.04789 Table 6 (4:3 N-body posterior, astrocentric JD 2453213.895)",
            "coords": "astrocentric",
            "t0_bjd": 2453213.895,
            "m_star": 1.45,
            "m_star_err": 0.05,
            "p1": {
                "P_d": 605.85, "P_d_err": 2.505,
                "log10_e": -1.16, "log10_e_err": 0.055,
                "omega_deg": 293.97, "omega_deg_err": 14.02,
                "lambda_deg": 311.31, "lambda_deg_err": 4.475,
                "m_jup": 1.74, "m_jup_err": 0.05,
                "inc_sky": 0.0, "inc_sky_err": 0.0, "Omega_sky": 0.0, "Omega_sky_err": 0.0,
            },
            "p2": {
                "P_d": 837.51, "P_d_err": 5.37,
                "log10_e": -2.99, "log10_e_err": 1.04,
                "omega_deg": 273.05, "omega_deg_err": 107.38,
                "lambda_deg": 223.98, "lambda_deg_err": 4.805,
                "m_jup": 1.13, "m_jup_err": 0.055,
                "inc_sky": 0.0, "inc_sky_err": 0.0, "Omega_sky": 0.0, "Omega_sky_err": 0.0,
            },
            "has_3d_obs": False,
        },
    }


def _extract_angles(p: dict, t0_bjd: float) -> tuple[float, float, float, float]:
    """Return (e, Omega_deg, omega_deg, M_deg) at common epoch t0_bjd."""
    if "log10_e" in p:
        e = float(np.clip(10.0 ** p["log10_e"], 1e-6, 0.95))
    else:
        e = float(np.clip(p["e"], 0.0, 0.95))

    Omega_deg = float(p["Omega_sky"])
    if "varpi_deg" in p:
        varpi = float(p["varpi_deg"])
        omega_deg = (varpi - Omega_deg) % 360.0
    else:
        omega_deg = float(p["omega_deg"]) % 360.0
        varpi = (omega_deg + Omega_deg) % 360.0

    if "lambda_deg" in p:
        M_deg = (float(p["lambda_deg"]) - varpi) % 360.0
    else:
        M_deg = (360.0 * (t0_bjd - float(p["Tp_bjd"])) / float(p["P_d"])) % 360.0
    return e, Omega_deg, omega_deg, M_deg


def _run_one(task: tuple) -> dict:
    label, scenario, coords, t0_bjd, m_star, p1, p2, d_inc_extra, d_Omega_extra, n_orbits = task
    sim = rebound.Simulation()
    sim.G = G_AU_YR_MSUN
    sim.integrator = "ias15"

    e1, Om1, om1, M1 = _extract_angles(p1, t0_bjd)
    e2, Om2, om2, M2 = _extract_angles(p2, t0_bjd)
    inc1 = float(p1["inc_sky"])
    inc2 = float(p2["inc_sky"]) + d_inc_extra
    Om2_eff = (Om2 + d_Omega_extra) % 360.0

    P1_yr = p1["P_d"] * DAYS_TO_YR
    P2_yr = p2["P_d"] * DAYS_TO_YR

    sim.add(m=m_star)
    # In REBOUND, adding sequentially without specifying primary uses Jacobi coordinates by default;
    # passing primary=sim.particles[0] uses astrocentric coordinates.
    kwargs1 = dict(
        m=p1["m_jup"] * MJ_TO_MSUN,
        P=P1_yr, e=e1,
        inc=math.radians(inc1), Omega=math.radians(Om1),
        omega=math.radians(om1), M=math.radians(M1),
    )
    kwargs2 = dict(
        m=p2["m_jup"] * MJ_TO_MSUN,
        P=P2_yr, e=e2,
        inc=math.radians(inc2), Omega=math.radians(Om2_eff),
        omega=math.radians(om2), M=math.radians(M2),
    )
    if coords == "astrocentric":
        sim.add(primary=sim.particles[0], **kwargs1)
        sim.add(primary=sim.particles[0], **kwargs2)
    else:
        sim.add(**kwargs1)
        sim.add(**kwargs2)

    sim.move_to_com()
    E0 = sim.energy()
    a1_0 = sim.particles[1].orbit(primary=sim.particles[0]).a
    a2_0 = sim.particles[2].orbit(primary=sim.particles[0]).a

    sim.init_megno(seed=42)
    t_max = n_orbits * P1_yr
    n_checks = 20
    dt_check = t_max / n_checks
    unstable = False
    t_inst = math.nan
    max_rel_dE = 0.0

    for k in range(1, n_checks + 1):
        try:
            sim.integrate(k * dt_check)
        except Exception:
            unstable = True
            t_inst = float(sim.t / P1_yr)
            break
        o1 = sim.particles[1].orbit(primary=sim.particles[0])
        o2 = sim.particles[2].orbit(primary=sim.particles[0])
        max_rel_dE = max(max_rel_dE, abs(sim.energy() - E0) / abs(E0))
        if (
            o1.e >= 0.99 or o2.e >= 0.99
            or o1.a <= 0.0 or o2.a <= 0.0
            or abs(o1.a - a1_0) / a1_0 > 0.5
            or abs(o2.a - a2_0) / a2_0 > 0.5
        ):
            unstable = True
            t_inst = float(sim.t / P1_yr)
            break

    megno_val = float(sim.megno()) if not unstable else math.nan
    lyap_val = float(sim.lyapunov()) if not unstable else math.nan
    if not math.isfinite(megno_val):
        unstable = True
        if math.isnan(t_inst):
            t_inst = float(sim.t / P1_yr)

    return {
        "system": label,
        "scenario": scenario,
        "e1": e1,
        "e2": e2,
        "M1_deg": M1,
        "M2_deg": M2,
        "d_inc_deg": abs(inc2 - inc1),
        "unstable": unstable,
        "t_inst_orbits": t_inst,
        "megno": megno_val,
        "var_lyap_yr": lyap_val,
        "max_rel_dE": max_rel_dE,
    }


def _sample_planet(rng: np.random.Generator, p0: dict) -> dict:
    p = dict(p0)
    p["P_d"] = max(0.5, float(rng.normal(p0["P_d"], p0["P_d_err"])))
    p["m_jup"] = max(1e-4, float(rng.normal(p0["m_jup"], p0["m_jup_err"])))
    if "log10_e" in p0:
        p["log10_e"] = float(rng.normal(p0["log10_e"], p0["log10_e_err"]))
    else:
        p["e"] = float(np.clip(rng.normal(p0["e"], p0["e_err"]), 0.0, 0.95))
    if "varpi_deg" in p0:
        p["varpi_deg"] = float(rng.normal(p0["varpi_deg"], p0["varpi_deg_err"])) % 360.0
    else:
        p["omega_deg"] = float(rng.normal(p0["omega_deg"], p0["omega_deg_err"])) % 360.0
    if "lambda_deg" in p0:
        p["lambda_deg"] = float(rng.normal(p0["lambda_deg"], p0["lambda_deg_err"])) % 360.0
    else:
        p["Tp_bjd"] = float(rng.normal(p0["Tp_bjd"], p0["Tp_bjd_err"]))
    p["inc_sky"] = float(rng.normal(p0["inc_sky"], p0["inc_sky_err"])) if p0["inc_sky_err"] > 0 else p0["inc_sky"]
    p["Omega_sky"] = float(rng.normal(p0["Omega_sky"], p0["Omega_sky_err"])) if p0["Omega_sky_err"] > 0 else p0["Omega_sky"]
    return p


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    TAB_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    catalog = get_system_catalog()
    # 1. Nominal runs at exact published common-epoch parameters
    nom_tasks = []
    for label, s in catalog.items():
        nom_tasks.append((label, "nominal", s["coords"], s["t0_bjd"], s["m_star"], s["p1"], s["p2"], 0.0, 0.0, 1000.0))

    # 2. Monte Carlo ensembles (N=150 per scenario) using real published phase uncertainties
    rng = np.random.default_rng(20261222)
    mc_tasks = []
    n_mc = 150
    for label, s in catalog.items():
        for scenario in ("coplanar_epoch_unc", "inclined_epoch_unc"):
            for _ in range(n_mc):
                m_star = max(0.1, float(rng.normal(s["m_star"], s["m_star_err"])))
                p1_s = _sample_planet(rng, s["p1"])
                p2_s = _sample_planet(rng, s["p2"])
                if scenario == "coplanar_epoch_unc":
                    # For TOI-216, coplanar test sets inc2=inc1, Om2=Om1 to isolate 3D inclination effect
                    p2_cop = dict(p2_s)
                    p2_cop["inc_sky"] = p1_s["inc_sky"]
                    p2_cop["Omega_sky"] = p1_s["Omega_sky"]
                    mc_tasks.append((label, scenario, s["coords"], s["t0_bjd"], m_star, p1_s, p2_cop, 0.0, 0.0, 1000.0))
                else:
                    if s["has_3d_obs"]:
                        d_inc_extra, d_Om_extra = 0.0, 0.0  # already sampled inc_sky and Omega_sky from Dawson+21!
                    else:
                        d_inc_extra = float(rng.uniform(0.0, 20.0))
                        d_Om_extra = float(rng.uniform(0.0, 360.0))
                    mc_tasks.append((label, scenario, s["coords"], s["t0_bjd"], m_star, p1_s, p2_s, d_inc_extra, d_Om_extra, 1000.0))

    t0 = time.perf_counter()
    with ProcessPoolExecutor(max_workers=8) as ex:
        nom_df = pd.DataFrame(list(ex.map(_run_one, nom_tasks)))
        mc_df = pd.DataFrame(list(ex.map(_run_one, mc_tasks, chunksize=8)))
    print(f"Stage F common-epoch run ({len(nom_df)} nominal + {len(mc_df)} MC) finished in {time.perf_counter() - t0:.1f}s")

    nom_df.to_csv(DATA_DIR / "stage_f_nominal_common_epoch.csv", index=False)
    mc_df.to_csv(DATA_DIR / "stage_f_mc_results.csv", index=False)

    summary_rows = []
    for label in catalog:
        nom_row = nom_df[nom_df["system"] == label].iloc[0]
        for scen in ("coplanar_epoch_unc", "inclined_epoch_unc"):
            sub = mc_df[(mc_df["system"] == label) & (mc_df["scenario"] == scen)]
            disr = sub["unstable"]
            surv = sub[~disr]
            reg = (~disr) & (sub["megno"] <= 2.1)
            trans = (~disr) & (sub["megno"] > 2.1) & (sub["megno"] <= 3.0)
            chao = (~disr) & (sub["megno"] > 3.0)
            sub_c = sub.copy()
            sub_c["score"] = np.where(sub_c["unstable"], 1e3, np.clip(sub_c["megno"], 0.1, 1e3))
            summary_rows.append(
                {
                    "system": label,
                    "scenario": scen,
                    "nom_megno": float(nom_row["megno"]) if not nom_row["unstable"] else math.nan,
                    "nom_unstable": bool(nom_row["unstable"]),
                    "regular_pct": float(100.0 * reg.mean()),
                    "transitional_pct": float(100.0 * trans.mean()),
                    "chaotic_surviving_pct": float(100.0 * chao.mean()),
                    "unstable_disrupted_pct": float(100.0 * disr.mean()),
                    "median_megno_surviving": float(surv["megno"].median()) if len(surv) else math.nan,
                    "spearman_e1": float(sub_c["e1"].corr(sub_c["score"], method="spearman")),
                    "spearman_e2": float(sub_c["e2"].corr(sub_c["score"], method="spearman")),
                    "spearman_dinc": float(sub_c["d_inc_deg"].corr(sub_c["score"], method="spearman")) if scen == "inclined_epoch_unc" else 0.0,
                }
            )
    sum_df = pd.DataFrame(summary_rows)
    sum_df.to_csv(TAB_DIR / "table_f2_mc_summary.csv", index=False)
    (DATA_DIR / "stage_f_summary.json").write_text(sum_df.to_json(orient="records", indent=2), encoding="utf-8")

    # Figure 8: Common-epoch Keplerian/Archive vs Dynamical fits MC chaos/disruption fractions
    fig, ax = plt.subplots(figsize=(11.5, 4.8))
    labels = list(catalog.keys())
    x = np.arange(len(labels))
    w = 0.36
    for idx, (scen, lbl, col) in enumerate([
        ("coplanar_epoch_unc", "Coplanar ($\\Delta i=0^\\circ$)", "#1f77b4"),
        ("inclined_epoch_unc", "3D Inclined ($\\Delta i$ obs. or $\\leq 20^\\circ$)", "#ff7f0e"),
    ]):
        ch_vals, un_vals = [], []
        for lb in labels:
            r = sum_df[(sum_df["system"] == lb) & (sum_df["scenario"] == scen)].iloc[0]
            ch_vals.append(r["chaotic_surviving_pct"] + r["unstable_disrupted_pct"])
            un_vals.append(r["unstable_disrupted_pct"])
        off = (idx - 0.5) * w
        ax.bar(x + off, ch_vals, width=w, color=col, alpha=0.88, label=f"{lbl} — Chaotic/Disrupted")
        ax.bar(x + off, un_vals, width=w, color="black", alpha=0.35, hatch="//", label="Disrupted ($\\Delta a/a > 0.5$)" if idx == 0 else None)

    ax.set_xticks(x)
    ax.set_xticklabels([lb.replace(" (", "\n(") for lb in labels], fontsize=8.5)
    ax.set_ylabel("Monte Carlo Fraction [%] (Common Epoch)")
    ax.set_ylim(0, 108)
    ax.set_title("Common-Epoch Posterior Stability: Archive/Keplerian vs. Dynamical Resonant Fits")
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig08_exoplanet_mc_stability.png", dpi=300)
    fig.savefig(FIG_DIR / "fig08_exoplanet_mc_stability.pdf")
    plt.close(fig)

    print("\nNominal common-epoch integrations:")
    print(nom_df[["system", "e1", "e2", "M1_deg", "M2_deg", "unstable", "t_inst_orbits", "megno"]].to_string(index=False))
    print("\nMonte Carlo summary:")
    print(sum_df.to_string(index=False))


if __name__ == "__main__":
    main()
