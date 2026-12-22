"""Stage D experiments: Figure-eight perturbations/Poincare section & Pythagorean 3-body close encounters."""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rebound

from Code.chaos.lyapunov import compute_shadow_ftle, compute_variational_megno
from Code.physics.diagnostics import (
    compute_conserved_quantities,
    extract_state_from_rebound,
    simo_figure_eight_ic,
)


ROOT = Path(__file__).resolve().parent.parent.parent
DATA_DIR = ROOT / "Data"
FIG_DIR = ROOT / "Results" / "figures"
TAB_DIR = ROOT / "Results" / "tables"


def make_fig8_perturbed_factory(dm3: float = 0.0, dv_y3: float = 0.0):
    def factory() -> rebound.Simulation:
        masses, pos, vel, _ = simo_figure_eight_ic()
        sim = rebound.Simulation()
        sim.G = 1.0
        sim.integrator = "ias15"
        m_list = [float(masses[0]), float(masses[1]), float(masses[2]) + dm3]
        v_list = vel.copy()
        v_list[2, 1] += dv_y3
        for m, r, v in zip(m_list, pos, v_list):
            sim.add(m=m, x=float(r[0]), y=float(r[1]), z=0.0, vx=float(v[0]), vy=float(v[1]), vz=0.0)
        sim.move_to_com()
        return sim

    return factory


def run_fig8_chaos_experiment() -> tuple[pd.DataFrame, dict]:
    _, _, _, T = simo_figure_eight_ic()
    t_max = 60.0 * T
    renorm_dt = 0.5 * T

    dm_values = [0.0, 1e-6, 1e-5, 1e-4, 1e-3, 5e-3, 1e-2, 5e-2]
    rows = []
    for dm in dm_values:
        fac = make_fig8_perturbed_factory(dm3=dm)
        sh = compute_shadow_ftle(fac, t_max=t_max, renorm_dt=renorm_dt, d0=1e-9, escape_dist=20.0)
        vm = compute_variational_megno(fac, t_max=min(t_max, sh["t_end"]), n_samples=120)
        rows.append(
            {
                "dm3": dm,
                "t_end_periods": sh["t_end"] / T,
                "escaped": sh["escaped"],
                "shadow_ftle": sh["ftle"],
                "var_lyapunov": vm["lyapunov"],
                "megno": vm["megno"],
            }
        )

    # Poincare section: crossings of y3 = 0 with vy3 > 0 in (x1, vx1) plane for regular (dm=0, dv=1e-3) vs chaotic (dm=1e-2)
    poincare = {}
    for label, dm, dv in [("regular_torus_dv1e-3", 0.0, 1e-3), ("chaotic_dm1e-2", 1e-2, 0.0)]:
        sim = make_fig8_perturbed_factory(dm3=dm, dv_y3=dv)()
        pts_x1, pts_vx1 = [], []
        dt_sample = T / 120.0
        prev_y3 = sim.particles[2].y
        prev_x1 = sim.particles[0].x
        prev_vx1 = sim.particles[0].vx
        n_steps = int(120.0 * T / dt_sample)
        for k in range(1, n_steps + 1):
            sim.integrate(k * dt_sample)
            y3 = sim.particles[2].y
            vy3 = sim.particles[2].vy
            x1 = sim.particles[0].x
            vx1 = sim.particles[0].vx
            if prev_y3 < 0.0 <= y3 and vy3 > 0.0:
                frac = -prev_y3 / (y3 - prev_y3)
                pts_x1.append(prev_x1 + frac * (x1 - prev_x1))
                pts_vx1.append(prev_vx1 + frac * (vx1 - prev_vx1))
            prev_y3, prev_x1, prev_vx1 = y3, x1, vx1
        poincare[label] = {"x1": pts_x1, "vx1": pts_vx1}

    return pd.DataFrame(rows), poincare


def make_pythagorean_factory():
    def factory() -> rebound.Simulation:
        sim = rebound.Simulation()
        sim.G = 1.0
        sim.integrator = "ias15"
        sim.add(m=3.0, x=1.0, y=3.0, z=0.0, vx=0.0, vy=0.0, vz=0.0)
        sim.add(m=4.0, x=-2.0, y=-1.0, z=0.0, vx=0.0, vy=0.0, vz=0.0)
        sim.add(m=5.0, x=1.0, y=-1.0, z=0.0, vx=0.0, vy=0.0, vz=0.0)
        sim.move_to_com()
        return sim

    return factory


def run_pythagorean_experiment() -> tuple[pd.DataFrame, dict]:
    fac = make_pythagorean_factory()
    # 1. Exact internal-step integration to capture true closest encounter between output samples
    sim_exact = fac()
    E0 = sim_exact.energy()
    min_dist_exact_steps = math.inf
    t_at_min_dist = 0.0
    max_dE_exact_steps = 0.0
    n_internal_steps = 0
    while sim_exact.t < 70.0:
        sim_exact.steps(1)
        n_internal_steps += 1
        c = compute_conserved_quantities(extract_state_from_rebound(sim_exact))
        if c["min_pair_dist"] < min_dist_exact_steps:
            min_dist_exact_steps = float(c["min_pair_dist"])
            t_at_min_dist = float(sim_exact.t)
        max_dE_exact_steps = max(max_dE_exact_steps, float(abs(c["E"] - E0) / abs(E0)))

    # 2. Uniformly sampled trace for plotting & horizon comparison
    sim = fac()
    ts = np.linspace(0.0, 70.0, 1400)
    trace = []
    min_dist_sampled = math.inf
    for t in ts:
        if t > 0:
            sim.integrate(t)
        cons = compute_conserved_quantities(extract_state_from_rebound(sim))
        min_dist_sampled = min(min_dist_sampled, cons["min_pair_dist"])
        r0 = np.array([sim.particles[0].x, sim.particles[0].y])
        r1 = np.array([sim.particles[1].x, sim.particles[1].y])
        r2 = np.array([sim.particles[2].x, sim.particles[2].y])
        trace.append(
            {
                "t": sim.t,
                "x1": r0[0], "y1": r0[1],
                "x2": r1[0], "y2": r1[1],
                "x3": r2[0], "y3": r2[1],
                "r12": float(np.linalg.norm(r0 - r1)),
                "r13": float(np.linalg.norm(r0 - r2)),
                "r23": float(np.linalg.norm(r1 - r2)),
                "min_dist": cons["min_pair_dist"],
                "dt": sim.dt,
                "rel_dE": abs(cons["E"] - E0) / abs(E0),
            }
        )
    trace_df = pd.DataFrame(trace)

    # Shadow-orbit predictability horizon test without renormalization for d0 = 1e-8, 1e-10, 1e-12
    horizons = {}
    for d0 in (1e-8, 1e-10, 1e-12):
        s_ref = fac()
        s_sh = fac()
        s_sh.particles[0].x += d0
        div = []
        t_pred = math.nan
        for t in ts[1:]:
            s_ref.integrate(t)
            s_sh.integrate(t)
            vec_r = np.array([[p.x, p.y, p.vx, p.vy] for p in s_ref.particles]).ravel()
            vec_s = np.array([[p.x, p.y, p.vx, p.vy] for p in s_sh.particles]).ravel()
            err = float(np.linalg.norm(vec_s - vec_r))
            div.append(err)
            if math.isnan(t_pred) and err > 0.1:
                t_pred = float(t)
        horizons[f"d0_{d0:.0e}"] = {"t_pred_0.1": t_pred, "div": div}

    # Benettin FTLE & MEGNO
    ftle_res = compute_shadow_ftle(fac, t_max=60.0, renorm_dt=0.5, d0=1e-9)
    megno_res = compute_variational_megno(fac, t_max=60.0, n_samples=120)

    summary = {
        "min_pair_dist_exact_steps": float(min_dist_exact_steps),
        "t_at_min_dist": float(t_at_min_dist),
        "n_internal_steps": int(n_internal_steps),
        "min_pair_dist_sampled": float(min_dist_sampled),
        "max_rel_dE_exact_steps": float(max_dE_exact_steps),
        "max_rel_dE_sampled": float(trace_df["rel_dE"].max()),
        "ftle_t60": float(ftle_res["ftle"]),
        "var_lyapunov_t60": float(megno_res["lyapunov"]),
        "megno_t60": float(megno_res["megno"]),
        "predictability_horizons": {k: v["t_pred_0.1"] for k, v in horizons.items()},
        "horizons_curves": horizons,
        "ftle_curve_t": ftle_res["times"].tolist(),
        "ftle_curve_val": ftle_res["ftle_hist"].tolist(),
    }
    return trace_df, summary


def make_stage_d_figures(fig8_df: pd.DataFrame, poincare: dict, pyth_df: pd.DataFrame, pyth_sum: dict) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3})

    # Fig 3: Figure-eight mass perturbation chaos transition + Poincare section
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    ax = axes[0]
    sub = fig8_df[fig8_df["dm3"] > 0]
    ax.loglog(sub["dm3"], np.maximum(sub["megno"], 1e-2), "o-", color="#1f77b4", lw=1.8, label="MEGNO $\\langle Y(60T)\\rangle$")
    ax.axhline(2.0, color="gray", ls="--", lw=1.0, label="Quasiperiodic baseline ($\\langle Y\\rangle=2$)")
    ax.axhline(3.0, color="#d62728", ls=":", lw=1.3, label="Chaos threshold ($\\langle Y\\rangle=3$)")
    ax2 = ax.twinx()
    ax2.loglog(sub["dm3"], np.maximum(sub["shadow_ftle"], 1e-5), "s--", color="#ff7f0e", lw=1.5, label="Shadow FTLE $\\lambda$")
    ax.set_xlabel("Mass Perturbation $\\Delta m_3 / m$")
    ax.set_ylabel("MEGNO $\\langle Y \\rangle$", color="#1f77b4")
    ax2.set_ylabel("Shadow FTLE $\\lambda$", color="#ff7f0e")
    ax.set_title("Figure-Eight Stability Boundary vs. Mass Asymmetry")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7.5, loc="upper left")

    ax = axes[1]
    reg = poincare["regular_torus_dv1e-3"]
    cha = poincare["chaotic_dm1e-2"]
    ax.scatter(cha["x1"], cha["vx1"], s=10, alpha=0.65, color="#d62728", label="Chaotic ($\\Delta m_3 = 10^{-2}$)")
    ax.scatter(reg["x1"], reg["vx1"], s=14, alpha=0.85, color="#1f77b4", label="KAM Torus ($\\Delta v_{y3} = 10^{-3}$)")
    ax.set_xlabel("$x_1$ at $y_3 = 0, \\dot{y}_3 > 0$")
    ax.set_ylabel("$\\dot{x}_1$")
    ax.set_title("Poincaré Section: Regular Torus vs. Chaotic Scatter")
    ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig03_figure8_chaos_poincare.png", dpi=300)
    fig.savefig(FIG_DIR / "fig03_figure8_chaos_poincare.pdf")
    plt.close(fig)

    # Fig 4: Pythagorean 3-body close encounters, ejection & predictability horizon
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.2))
    ax = axes[0]
    ax.plot(pyth_df["x1"], pyth_df["y1"], lw=1.1, label="$m_1=3$ (escapes)")
    ax.plot(pyth_df["x2"], pyth_df["y2"], lw=1.1, label="$m_2=4$ (binary)")
    ax.plot(pyth_df["x3"], pyth_df["y3"], lw=1.1, label="$m_3=5$ (binary)")
    ax.set_xlim(-6, 6)
    ax.set_ylim(-6, 6)
    ax.set_aspect("equal")
    ax.set_xlabel("$x$")
    ax.set_ylabel("$y$")
    ax.set_title("Pythagorean 3-Body Trajectories ($t \\in [0,70]$)")
    ax.legend(fontsize=8)

    ax = axes[1]
    ax.semilogy(pyth_df["t"], pyth_df["min_dist"], color="#2ca02c", lw=1.3, label="$r_{\\min}(t)$")
    ax.semilogy(pyth_df["t"], pyth_df["dt"], color="#9467bd", lw=1.0, alpha=0.85, label="IAS15 adaptive $\\Delta t$")
    ax.semilogy(pyth_df["t"], np.maximum(pyth_df["rel_dE"], 1e-17), color="#1f77b4", lw=1.0, label="$|\\Delta E / E_0|$")
    ax.set_xlabel("Time $t$")
    ax.set_ylabel("Distance / Timestep / Error")
    ax.set_title("Close Encounters & Adaptive Step Control")
    ax.legend(fontsize=8)

    ax = axes[2]
    ts_sub = pyth_df["t"].values[1:]
    for key, col, lbl in [
        ("d0_1e-08", "#d62728", "$\\delta_0 = 10^{-8}$"),
        ("d0_1e-10", "#ff7f0e", "$\\delta_0 = 10^{-10}$"),
        ("d0_1e-12", "#1f77b4", "$\\delta_0 = 10^{-12}$"),
    ]:
        ax.semilogy(ts_sub, pyth_sum["horizons_curves"][key]["div"], color=col, lw=1.5, label=lbl)
    ax.axhline(0.1, color="black", ls="--", lw=1.0, label="Error tolerance $0.1$")
    ax.set_xlabel("Time $t$")
    ax.set_ylabel("Phase-Space Separation $\\|\\delta \\mathbf{x}(t)\\|$")
    ax.set_title("Exponential Divergence & Predictability Horizon")
    ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig04_pythagorean_close_encounters.png", dpi=300)
    fig.savefig(FIG_DIR / "fig04_pythagorean_close_encounters.pdf")
    plt.close(fig)


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    TAB_DIR.mkdir(parents=True, exist_ok=True)

    fig8_df, poincare = run_fig8_chaos_experiment()
    pyth_df, pyth_sum = run_pythagorean_experiment()

    fig8_df.to_csv(DATA_DIR / "stage_d_fig8_perturbations.csv", index=False)
    fig8_df.to_csv(TAB_DIR / "table_d1_fig8_chaos.csv", index=False)
    pyth_df.to_csv(DATA_DIR / "stage_d_pythagorean_trace.csv", index=False)

    pyth_meta = {k: v for k, v in pyth_sum.items() if k != "horizons_curves"}
    (DATA_DIR / "stage_d_pythagorean_summary.json").write_text(json.dumps(pyth_meta, indent=2), encoding="utf-8")

    make_stage_d_figures(fig8_df, poincare, pyth_df, pyth_sum)
    print("Figure-8 perturbation sweep:")
    print(fig8_df.to_string(index=False))
    print("\nPythagorean summary:")
    print(json.dumps({k: v for k, v in pyth_meta.items() if not isinstance(v, list)}, indent=2))


if __name__ == "__main__":
    main()
