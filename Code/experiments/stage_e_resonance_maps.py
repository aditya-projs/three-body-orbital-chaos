"""Stage E: Compact two-planet (3-body) resonance stability maps, FTLE vs MEGNO cross-validation,
and inclination/apsidal-alignment sensitivity.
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

from Code.chaos.lyapunov import compute_shadow_ftle


ROOT = Path(__file__).resolve().parent.parent.parent
DATA_DIR = ROOT / "Data"
FIG_DIR = ROOT / "Results" / "figures"
TAB_DIR = ROOT / "Results" / "tables"

T1 = 2.0 * math.pi


def _run_one_whfast_megno(task: tuple) -> dict:
    mu, pratio, e1, e2, inc_deg, dvarpi_deg, t_max_orbits, dt_frac = task
    t_max = t_max_orbits * T1
    sim = rebound.Simulation()
    sim.G = 1.0
    sim.integrator = "whfast"
    sim.dt = T1 * dt_frac

    a1 = 1.0
    # Kepler's 3rd law including planet mass
    a2 = a1 * (pratio ** (2.0 / 3.0))
    inc_rad = math.radians(inc_deg)
    omega2 = math.radians(dvarpi_deg)

    sim.add(m=1.0)
    sim.add(m=mu, a=a1, e=e1, inc=0.0, omega=0.0, f=0.0)
    sim.add(m=mu, a=a2, e=e2, inc=inc_rad, omega=omega2, f=0.7)
    sim.move_to_com()
    E0 = sim.energy()
    sim.init_megno(seed=42)

    n_checks = 40
    dt_check = t_max / n_checks
    unstable = False
    t_inst = math.nan
    max_rel_dE = 0.0

    for k in range(1, n_checks + 1):
        try:
            sim.integrate(k * dt_check)
        except Exception:
            unstable = True
            t_inst = float((k - 1) * dt_check / T1)
            break
        orbs = [
            sim.particles[1].orbit(primary=sim.particles[0]),
            sim.particles[2].orbit(primary=sim.particles[0]),
        ]
        rel_dE = abs(sim.energy() - E0) / abs(E0)
        max_rel_dE = max(max_rel_dE, rel_dE)
        # Check Hill/orbit crossing or ejection or large energy jump (close encounter breakdown in WHFast)
        if (
            orbs[0].e >= 0.99
            or orbs[1].e >= 0.99
            or orbs[0].a <= 0.0
            or orbs[1].a <= 0.0
            or abs(orbs[0].a - a1) / a1 > 0.5
            or abs(orbs[1].a - a2) / a2 > 0.5
            or rel_dE > 1e-2
        ):
            unstable = True
            t_inst = float(sim.t / T1)
            break

    megno_val = float(sim.megno()) if not unstable else math.nan
    lyap_val = float(sim.lyapunov()) if not unstable else math.nan
    if not math.isfinite(megno_val):
        unstable = True
        if math.isnan(t_inst):
            t_inst = float(sim.t / T1)

    return {
        "mu": mu,
        "pratio": pratio,
        "e1": e1,
        "e2": e2,
        "inc_deg": inc_deg,
        "dvarpi_deg": dvarpi_deg,
        "t_max_orbits": t_max_orbits,
        "unstable": unstable,
        "t_inst_orbits": t_inst,
        "megno": megno_val,
        "var_lyap": lyap_val,
        "max_rel_dE": max_rel_dE,
    }


def _run_one_cross_validation(task: tuple) -> dict:
    pratio, e2, mu = task
    t_orbits = 1500.0
    t_max = t_orbits * T1
    a1 = 1.0
    a2 = a1 * (pratio ** (2.0 / 3.0))

    def fac_ias():
        s = rebound.Simulation()
        s.G = 1.0
        s.integrator = "ias15"
        s.add(m=1.0)
        s.add(m=mu, a=a1, e=0.02, inc=0.0, omega=0.0, f=0.0)
        s.add(m=mu, a=a2, e=e2, inc=0.0, omega=0.0, f=0.7)
        s.move_to_com()
        return s

    # 1. IAS15 shadow-orbit FTLE
    sh = compute_shadow_ftle(fac_ias, t_max=t_max, renorm_dt=10.0 * T1, d0=1e-9, escape_dist=50.0)

    # 2. IAS15 variational MEGNO
    s_ias = fac_ias()
    s_ias.init_megno(seed=42)
    s_ias.integrate(t_max)
    megno_ias = float(s_ias.megno())
    lyap_ias = float(s_ias.lyapunov())

    # 3. WHFast variational MEGNO
    wh_res = _run_one_whfast_megno((mu, pratio, 0.02, e2, 0.0, 0.0, t_orbits, 1.0 / 40.0))

    return {
        "pratio": pratio,
        "e2": e2,
        "mu": mu,
        "shadow_ftle_ias15": float(sh["ftle"]) * T1,
        "megno_ias15": megno_ias,
        "lyap_ias15": lyap_ias * T1,
        "megno_whfast": wh_res["megno"],
        "lyap_whfast": wh_res["var_lyap"] * T1,
        "unstable_whfast": wh_res["unstable"],
        "whfast_max_rel_dE": wh_res["max_rel_dE"],
    }


def run_e1_resonance_maps() -> pd.DataFrame:
    pratios = np.linspace(1.30, 2.30, 45)
    eccs = np.linspace(0.0, 0.30, 21)
    tasks = []
    for mu in (1e-4, 1e-3):
        for pr in pratios:
            for e2 in eccs:
                tasks.append((mu, float(pr), 0.02, float(e2), 0.0, 0.0, 2000.0, 1.0 / 40.0))

    t0 = time.perf_counter()
    with ProcessPoolExecutor(max_workers=8) as ex:
        rows = list(ex.map(_run_one_whfast_megno, tasks, chunksize=16))
    print(f"E1 completed {len(rows)} simulations in {time.perf_counter() - t0:.1f}s")
    return pd.DataFrame(rows)


def run_e2_cross_validation() -> pd.DataFrame:
    pratios = np.linspace(1.35, 2.25, 45)
    tasks = [(float(pr), 0.12, 1e-3) for pr in pratios]
    t0 = time.perf_counter()
    with ProcessPoolExecutor(max_workers=8) as ex:
        rows = list(ex.map(_run_one_cross_validation, tasks, chunksize=2))
    print(f"E2 cross-validation completed {len(rows)} systems in {time.perf_counter() - t0:.1f}s")
    return pd.DataFrame(rows)


def run_e3_inclination_apsidal_maps() -> pd.DataFrame:
    incs = np.linspace(0.0, 60.0, 25)
    eccs = np.linspace(0.0, 0.30, 16)
    tasks = []
    # Test 2:1 (pr=2.006) and 3:2 (pr=1.530) with aligned (0 deg) vs anti-aligned (180 deg) apsides
    for pr_label, pr in [(1.530, 1.530), (2.006, 2.006)]:
        for dvarpi in (0.0, 180.0):
            for inc in incs:
                for e2 in eccs:
                    tasks.append((1e-3, pr, 0.05, float(e2), float(inc), dvarpi, 2000.0, 1.0 / 40.0))
    t0 = time.perf_counter()
    with ProcessPoolExecutor(max_workers=8) as ex:
        rows = list(ex.map(_run_one_whfast_megno, tasks, chunksize=16))
    print(f"E3 inclination/apsidal map completed {len(rows)} runs in {time.perf_counter() - t0:.1f}s")
    return pd.DataFrame(rows)


def make_stage_e_figures(e1_df: pd.DataFrame, e2_df: pd.DataFrame, e3_df: pd.DataFrame) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.size": 10})

    # Fig 5: 2D Chaos & Stability Maps (P2/P1 vs e2) for mu=1e-4 and mu=1e-3
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 4.8), sharey=True)
    for ax, mu, title in [
        (axes[0], 1e-4, "Sub-Neptune Regime ($\\mu = m_p/M_\\star = 10^{-4}$)"),
        (axes[1], 1e-3, "Jupiter-Mass Regime ($\\mu = m_p/M_\\star = 10^{-3}$)"),
    ]:
        sub = e1_df[e1_df["mu"] == mu].copy()
        # Map unstable runs to high sentinel value (e.g., 50) for log10(max(megno, 1.5)) visualization, or mask cleanly
        sub["vis_val"] = np.where(sub["unstable"], 2.0, np.log10(np.clip(sub["megno"], 1.5, 80.0)))
        piv = sub.pivot(index="e2", columns="pratio", values="vis_val")
        X, Y = np.meshgrid(piv.columns.values, piv.index.values)
        pcm = ax.pcolormesh(X, Y, piv.values, shading="auto", cmap="inferno", vmin=0.2, vmax=2.0)
        for pr_res, lbl in [(1.5, "3:2"), (2.0, "2:1")]:
            ax.axvline(pr_res, color="cyan", ls="--", lw=1.1, alpha=0.85)
            ax.text(pr_res + 0.012, 0.285, lbl, color="cyan", fontsize=9, fontweight="bold")
        ax.set_xlabel("Period Ratio $P_2 / P_1$")
        ax.set_title(title)
    axes[0].set_ylabel("Outer Eccentricity $e_2$ ($e_1 = 0.02$)")
    cbar = fig.colorbar(pcm, ax=axes, fraction=0.025, pad=0.02)
    cbar.set_label("$\\log_{10}\\langle Y \\rangle$ (Regular $\\approx 0.3$; Chaotic $> 0.48$; Unstable $= 2.0$)")
    fig.savefig(FIG_DIR / "fig05_resonance_stability_maps.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG_DIR / "fig05_resonance_stability_maps.pdf", bbox_inches="tight")
    plt.close(fig)

    # Fig 6: FTLE vs MEGNO & IAS15 vs WHFast Cross-Validation Transect
    fig, axes = plt.subplots(2, 1, figsize=(10.5, 6.2), sharex=True)
    ax = axes[0]
    ax.semilogy(e2_df["pratio"], np.clip(e2_df["megno_ias15"], 1.0, 200.0), "o-", ms=3.5, lw=1.5, color="#1f77b4", label="IAS15 MEGNO $\\langle Y \\rangle$")
    wh_clean = np.where(e2_df["unstable_whfast"], np.nan, np.clip(e2_df["megno_whfast"], 1.0, 200.0))
    ax.semilogy(e2_df["pratio"], wh_clean, "s--", ms=3.0, lw=1.2, color="#2ca02c", label="WHFast MEGNO $\\langle Y \\rangle$ (surviving)")
    ax.axhline(3.0, color="#d62728", ls=":", lw=1.3, label="Chaos threshold $\\langle Y \\rangle = 3$")
    ax.axvline(1.5, color="gray", ls="--", lw=0.9)
    ax.axvline(2.0, color="gray", ls="--", lw=0.9)
    ax.set_ylabel("MEGNO $\\langle Y \\rangle$")
    ax.set_title("Method Cross-Validation Across Resonances ($\\mu=10^{-3}, e_2=0.12, 1500\\,T_1$)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="upper right")

    ax = axes[1]
    ax.semilogy(e2_df["pratio"], np.maximum(e2_df["shadow_ftle_ias15"], 1e-4), "o-", ms=3.5, lw=1.5, color="#ff7f0e", label="Shadow-Orbit FTLE $\\lambda_{\\rm FTLE}$ (IAS15)")
    ax.semilogy(e2_df["pratio"], np.maximum(e2_df["lyap_ias15"], 1e-4), "d--", ms=3.0, lw=1.2, color="#9467bd", label="Variational MLE $\\lambda_{\\rm var}$ (IAS15)")
    ax.axvline(1.5, color="gray", ls="--", lw=0.9)
    ax.axvline(2.0, color="gray", ls="--", lw=0.9)
    ax.text(1.51, 0.15, "3:2", color="gray", fontsize=9)
    ax.text(2.01, 0.15, "2:1", color="gray", fontsize=9)
    ax.set_xlabel("Initial Period Ratio $P_2 / P_1$")
    ax.set_ylabel("Lyapunov Exponent $[T_1^{-1}]$")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="upper right")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig06_ftle_vs_megno_crossval.png", dpi=300)
    fig.savefig(FIG_DIR / "fig06_ftle_vs_megno_crossval.pdf")
    plt.close(fig)

    # Fig 7: Mutual Inclination & Apsidal Alignment near 3:2 and 2:1
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 7.6), sharex=True, sharey=True)
    panels = [
        (0, 0, 1.530, 0.0, "3:2 ($P_2/P_1=1.53$), Aligned ($\\Delta\\varpi=0^\\circ$)"),
        (0, 1, 1.530, 180.0, "3:2 ($P_2/P_1=1.53$), Anti-aligned ($\\Delta\\varpi=180^\\circ$)"),
        (1, 0, 2.006, 0.0, "2:1 ($P_2/P_1=2.006$), Aligned ($\\Delta\\varpi=0^\\circ$)"),
        (1, 1, 2.006, 180.0, "2:1 ($P_2/P_1=2.006$), Anti-aligned ($\\Delta\\varpi=180^\\circ$)"),
    ]
    for r_i, c_i, pr, dw, ttl in panels:
        ax = axes[r_i, c_i]
        sub = e3_df[(np.isclose(e3_df["pratio"], pr)) & (np.isclose(e3_df["dvarpi_deg"], dw))].copy()
        sub["vis_val"] = np.where(sub["unstable"], 2.0, np.log10(np.clip(sub["megno"], 1.5, 80.0)))
        piv = sub.pivot(index="e2", columns="inc_deg", values="vis_val")
        X, Y = np.meshgrid(piv.columns.values, piv.index.values)
        pcm = ax.pcolormesh(X, Y, piv.values, shading="auto", cmap="inferno", vmin=0.2, vmax=2.0)
        ax.axhline(0.15, color="white", ls=":", lw=0.8, alpha=0.5)
        ax.set_title(ttl, fontsize=10)
        if r_i == 1:
            ax.set_xlabel("Mutual Inclination $\\Delta i$ [deg]")
        if c_i == 0:
            ax.set_ylabel("Outer Eccentricity $e_2$")
    cbar = fig.colorbar(pcm, ax=axes, fraction=0.025, pad=0.02)
    cbar.set_label("$\\log_{10}\\langle Y \\rangle$ (Unstable $= 2.0$)")
    fig.savefig(FIG_DIR / "fig07_inclination_apsidal_maps.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG_DIR / "fig07_inclination_apsidal_maps.pdf", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    TAB_DIR.mkdir(parents=True, exist_ok=True)

    e1_df = run_e1_resonance_maps()
    e2_df = run_e2_cross_validation()
    e3_df = run_e3_inclination_apsidal_maps()

    e1_df.to_csv(DATA_DIR / "stage_e1_resonance_maps.csv", index=False)
    e2_df.to_csv(DATA_DIR / "stage_e2_cross_validation.csv", index=False)
    e3_df.to_csv(DATA_DIR / "stage_e3_inclination_apsidal.csv", index=False)

    # Quantitative summary statistics (consistent 4-tier MEGNO rule: <=2.1, (2.1, 3.0], >3.0, unstable)
    summary = {}
    for mu in (1e-4, 1e-3):
        sub = e1_df[e1_df["mu"] == mu]
        disr = sub["unstable"]
        reg = (~disr) & (sub["megno"] <= 2.1)
        trans = (~disr) & (sub["megno"] > 2.1) & (sub["megno"] <= 3.0)
        chao = (~disr) & (sub["megno"] > 3.0)
        summary[f"e1_mu_{mu:.0e}"] = {
            "total_runs": int(len(sub)),
            "regular_pct": float(100.0 * reg.mean()),
            "transitional_pct": float(100.0 * trans.mean()),
            "chaotic_surviving_pct": float(100.0 * chao.mean()),
            "unstable_pct": float(100.0 * disr.mean()),
            "max_whfast_rel_dE_surviving": float(sub.loc[~disr, "max_rel_dE"].max()),
        }

    # Cross-validation agreement between IAS15 MEGNO (>3) and Shadow FTLE (> 3*ln(1500)/1500 T1^-1) & WHFast
    floor_1500_T1 = math.log(1500.0) / 1500.0
    thr_1500_T1 = 3.0 * floor_1500_T1
    ias_chaotic = e2_df["megno_ias15"] > 3.0
    ftle_chaotic = e2_df["shadow_ftle_ias15"] > thr_1500_T1
    wh_surv = ~e2_df["unstable_whfast"]
    wh_chaotic = e2_df["unstable_whfast"] | (e2_df["megno_whfast"] > 3.0)
    summary["e2_cross_validation"] = {
        "n_points": int(len(e2_df)),
        "whfast_surviving_count": int(wh_surv.sum()),
        "whfast_disrupted_count": int((~wh_surv).sum()),
        "whfast_surviving_match_count": int(((e2_df.loc[wh_surv, "megno_ias15"] > 3.0) == (e2_df.loc[wh_surv, "megno_whfast"] > 3.0)).sum()),
        "ias_megno_chaotic_count": int(ias_chaotic.sum()),
        "ftle_3x_floor_thr_T1": float(thr_1500_T1),
        "ftle_chaotic_count": int(ftle_chaotic.sum()),
        "agreement_ias_megno_vs_ftle": float((ias_chaotic == ftle_chaotic).mean()),
        "agreement_ias_vs_whfast_combined": float((ias_chaotic == wh_chaotic).mean()),
        "spearman_megno_vs_ftle": float(e2_df["megno_ias15"].corr(e2_df["shadow_ftle_ias15"], method="spearman")),
    }

    for pr in (1.530, 2.006):
        for dw in (0.0, 180.0):
            sub = e3_df[(np.isclose(e3_df["pratio"], pr)) & (np.isclose(e3_df["dvarpi_deg"], dw))]
            disr = sub["unstable"]
            reg = (~disr) & (sub["megno"] <= 2.1)
            trans = (~disr) & (sub["megno"] > 2.1) & (sub["megno"] <= 3.0)
            chao = (~disr) & (sub["megno"] > 3.0)
            summary[f"e3_pr{pr:.3f}_dw{int(dw)}"] = {
                "regular_pct": float(100.0 * reg.mean()),
                "transitional_pct": float(100.0 * trans.mean()),
                "chaotic_surviving_pct": float(100.0 * chao.mean()),
                "unstable_pct": float(100.0 * disr.mean()),
            }

    (DATA_DIR / "stage_e_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    pd.DataFrame.from_dict(summary, orient="index").to_csv(TAB_DIR / "table_e1_summary.csv")
    make_stage_e_figures(e1_df, e2_df, e3_df)
    print("\nStage E Summary:")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
