"""Stage C numerical validation: 2-body Kepler orbit, figure-eight choreography, convergence & Brouwer's law."""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd
import rebound

from Code.physics.diagnostics import (
    compute_conserved_quantities,
    extract_state_from_rebound,
    simo_figure_eight_ic,
    two_body_analytical_pos,
)


ROOT = Path(__file__).resolve().parent.parent.parent
DATA_DIR = ROOT / "Data"
FIG_DIR = ROOT / "Results" / "figures"
TAB_DIR = ROOT / "Results" / "tables"


def make_twobody_sim(a: float = 1.0, ecc: float = 0.5, m1: float = 1.0, m2: float = 1e-3, integrator: str = "ias15", dt: float | None = None) -> rebound.Simulation:
    sim = rebound.Simulation()
    sim.G = 1.0
    sim.integrator = integrator
    r1_0, r2_0 = two_body_analytical_pos(0.0, a, ecc, m1, m2, G=1.0)
    # Velocity at periapsis t=0: v_rel = (0, sqrt(G(m1+m2)/a * (1+e)/(1-e)), 0)
    v_peri = math.sqrt((1.0 * (m1 + m2) / a) * (1.0 + ecc) / (1.0 - ecc))
    M_tot = m1 + m2
    sim.add(m=m1, x=r1_0[0], y=r1_0[1], z=0.0, vx=0.0, vy=-(m2 / M_tot) * v_peri, vz=0.0)
    sim.add(m=m2, x=r2_0[0], y=r2_0[1], z=0.0, vx=0.0, vy=(m1 / M_tot) * v_peri, vz=0.0)
    if dt is not None:
        sim.dt = dt
    return sim


def run_twobody_validation() -> dict:
    a, ecc, m1, m2 = 1.0, 0.5, 1.0, 1e-3
    T_orb = 2.0 * math.pi * math.sqrt(a**3 / (m1 + m2))
    t_samples = np.linspace(0.0, 100.0 * T_orb, 500)

    results = {}
    for integ, dt_frac in [("ias15", None), ("whfast", 1.0 / 50.0), ("leapfrog", 1.0 / 200.0)]:
        dt = None if dt_frac is None else dt_frac * T_orb
        sim = make_twobody_sim(a, ecc, m1, m2, integrator=integ, dt=dt)
        E0 = sim.energy()
        L0 = compute_conserved_quantities(extract_state_from_rebound(sim))["L_mag"]
        max_pos_err = 0.0
        max_dE = 0.0
        max_dL = 0.0
        t0_wall = time.perf_counter()
        for t in t_samples[1:]:
            sim.integrate(t)
            r1_ex, r2_ex = two_body_analytical_pos(sim.t, a, ecc, m1, m2, G=1.0)
            r_num = np.array([sim.particles[1].x - sim.particles[0].x, sim.particles[1].y - sim.particles[0].y, 0.0])
            r_ex = r2_ex - r1_ex
            pos_err = float(np.linalg.norm(r_num - r_ex))
            max_pos_err = max(max_pos_err, pos_err)
            cons = compute_conserved_quantities(extract_state_from_rebound(sim))
            max_dE = max(max_dE, abs(cons["E"] - E0) / abs(E0))
            max_dL = max(max_dL, abs(cons["L_mag"] - L0) / abs(L0))
        wall = time.perf_counter() - t0_wall
        results[integ] = {
            "dt_over_T": dt_frac,
            "max_pos_err": max_pos_err,
            "max_rel_dE": max_dE,
            "max_rel_dL": max_dL,
            "wall_s": wall,
        }
    return results


def make_figure8_sim(integrator: str = "ias15", dt: float | None = None) -> tuple[rebound.Simulation, float]:
    masses, pos, vel, period = simo_figure_eight_ic()
    sim = rebound.Simulation()
    sim.G = 1.0
    sim.integrator = integrator
    for m, r, v in zip(masses, pos, vel):
        sim.add(m=float(m), x=float(r[0]), y=float(r[1]), z=float(r[2]), vx=float(v[0]), vy=float(v[1]), vz=float(v[2]))
    if dt is not None:
        sim.dt = dt
    return sim, period


def run_figure8_validation() -> tuple[dict, pd.DataFrame]:
    sim, T = make_figure8_sim("ias15")
    x0 = np.array([[p.x, p.y, p.vx, p.vy] for p in sim.particles]).ravel()
    cons0 = compute_conserved_quantities(extract_state_from_rebound(sim))
    E0 = cons0["E"]

    # High-resolution trace for 1 period + long check for 100 periods
    n_pts = 400
    t_one = np.linspace(0.0, T, n_pts)
    traj_rows = []
    for t in t_one:
        if t > 0:
            sim.integrate(t)
        c = compute_conserved_quantities(extract_state_from_rebound(sim))
        traj_rows.append(
            {
                "t": sim.t,
                "x1": sim.particles[0].x, "y1": sim.particles[0].y,
                "x2": sim.particles[1].x, "y2": sim.particles[1].y,
                "x3": sim.particles[2].x, "y3": sim.particles[2].y,
                "rel_dE": abs(c["E"] - E0) / abs(E0),
                "L_mag": c["L_mag"],
                "I": c["I"],
            }
        )
    x_1T = np.array([[p.x, p.y, p.vx, p.vy] for p in sim.particles]).ravel()
    return_err_1T = float(np.linalg.norm(x_1T - x0))

    # Continue to 10T and 100T
    sim.integrate(10.0 * T)
    x_10T = np.array([[p.x, p.y, p.vx, p.vy] for p in sim.particles]).ravel()
    return_err_10T = float(np.linalg.norm(x_10T - x0))
    c_10T = compute_conserved_quantities(extract_state_from_rebound(sim))

    sim.integrate(100.0 * T)
    x_100T = np.array([[p.x, p.y, p.vx, p.vy] for p in sim.particles]).ravel()
    return_err_100T = float(np.linalg.norm(x_100T - x0))
    c_100T = compute_conserved_quantities(extract_state_from_rebound(sim))

    # Compare leapfrog at dt = T/200 and T/800
    lf_stats = {}
    for n_steps in (200, 800):
        sim_lf, _ = make_figure8_sim("leapfrog", dt=T / n_steps)
        E0_lf = compute_conserved_quantities(extract_state_from_rebound(sim_lf))["E"]
        sim_lf.integrate(10.0 * T)
        x_lf = np.array([[p.x, p.y, p.vx, p.vy] for p in sim_lf.particles]).ravel()
        c_lf = compute_conserved_quantities(extract_state_from_rebound(sim_lf))
        lf_stats[f"leapfrog_N{n_steps}"] = {
            "return_err_10T": float(np.linalg.norm(x_lf - x0)),
            "rel_dE_10T": float(abs(c_lf["E"] - E0_lf) / abs(E0_lf)),
            "L_mag_10T": float(c_lf["L_mag"]),
        }

    summary = {
        "E0": float(E0),
        "L0_mag": float(cons0["L_mag"]),
        "T_period": float(T),
        "ias15_return_err_1T": return_err_1T,
        "ias15_return_err_10T": return_err_10T,
        "ias15_rel_dE_10T": float(abs(c_10T["E"] - E0) / abs(E0)),
        "ias15_return_err_100T": return_err_100T,
        "ias15_rel_dE_100T": float(abs(c_100T["E"] - E0) / abs(E0)),
        "ias15_L_mag_100T": float(c_100T["L_mag"]),
        **lf_stats,
    }
    return summary, pd.DataFrame(traj_rows)


def run_convergence_and_brouwer() -> tuple[pd.DataFrame, pd.DataFrame]:
    # 1. Timestep convergence on e=0.5 two-body orbit (100 orbits)
    a, ecc, m1, m2 = 1.0, 0.5, 1.0, 1e-3
    T_orb = 2.0 * math.pi * math.sqrt(a**3 / (m1 + m2))
    steps_per_orb = [20, 40, 80, 160, 320, 640]
    conv_rows = []
    for integ in ("leapfrog", "whfast"):
        for n_step in steps_per_orb:
            dt = T_orb / n_step
            sim = make_twobody_sim(a, ecc, m1, m2, integrator=integ, dt=dt)
            E0 = sim.energy()
            t0 = time.perf_counter()
            # Sample max relative energy error over 1 full orbit at native fixed steps (preserving symplecticity)
            max_rel_dE = 0.0
            max_pos_err = 0.0
            if integ == "leapfrog":
                n_orb_steps = int(99 * n_step)
                sim.steps(n_orb_steps)
                for _ in range(n_step):
                    sim.steps(1)
                    max_rel_dE = max(max_rel_dE, abs(sim.energy() - E0) / abs(E0))
                    r_num = np.array([sim.particles[1].x - sim.particles[0].x, sim.particles[1].y - sim.particles[0].y, 0.0])
                    r1_ex, r2_ex = two_body_analytical_pos(sim.t, a, ecc, m1, m2, G=1.0)
                    max_pos_err = max(max_pos_err, float(np.linalg.norm(r_num - (r2_ex - r1_ex))))
            else:
                sim.integrate(99.0 * T_orb, exact_finish_time=0)
                for t_s in np.linspace(99.0 * T_orb, 100.0 * T_orb, 201)[1:]:
                    sim.integrate(t_s, exact_finish_time=0)
                    max_rel_dE = max(max_rel_dE, abs(sim.energy() - E0) / abs(E0))
                    r_num = np.array([sim.particles[1].x - sim.particles[0].x, sim.particles[1].y - sim.particles[0].y, 0.0])
                    r1_ex, r2_ex = two_body_analytical_pos(sim.t, a, ecc, m1, m2, G=1.0)
                    max_pos_err = max(max_pos_err, float(np.linalg.norm(r_num - (r2_ex - r1_ex))))
            wall = time.perf_counter() - t0
            conv_rows.append(
                {
                    "integrator": integ,
                    "steps_per_orbit": n_step,
                    "dt_over_T": 1.0 / n_step,
                    "rel_dE": max_rel_dE,
                    "pos_err": max_pos_err,
                    "wall_s": wall,
                }
            )
    # Also IAS15 point sampled across the same 100-orbit window
    sim_ias = make_twobody_sim(a, ecc, m1, m2, integrator="ias15")
    E0_ias = sim_ias.energy()
    t0 = time.perf_counter()
    max_rel_dE_ias = 0.0
    max_pos_err_ias = 0.0
    for t_s in np.linspace(0.0, 100.0 * T_orb, 500)[1:]:
        sim_ias.integrate(t_s)
        max_rel_dE_ias = max(max_rel_dE_ias, abs(sim_ias.energy() - E0_ias) / abs(E0_ias))
        r_num = np.array([sim_ias.particles[1].x - sim_ias.particles[0].x, sim_ias.particles[1].y - sim_ias.particles[0].y, 0.0])
        r1_ex, r2_ex = two_body_analytical_pos(sim_ias.t, a, ecc, m1, m2, G=1.0)
        max_pos_err_ias = max(max_pos_err_ias, float(np.linalg.norm(r_num - (r2_ex - r1_ex))))
    wall_ias = time.perf_counter() - t0
    conv_rows.append(
        {
            "integrator": "ias15",
            "steps_per_orbit": np.nan,
            "dt_over_T": np.nan,
            "rel_dE": max_rel_dE_ias,
            "pos_err": max_pos_err_ias,
            "wall_s": wall_ias,
        }
    )
    conv_df = pd.DataFrame(conv_rows)

    # 2. Long-term Brouwer's law check on stable 2-planet 3-body system (P2/P1=2.5, m=1e-3, e=0.05) over 10^4 inner orbits
    rng = np.random.default_rng(42)
    T1 = 2.0 * math.pi
    t_grid = np.geomspace(1.0 * T1, 1e4 * T1, 45)
    n_real = 10
    ias_errs = np.zeros((n_real, len(t_grid)))
    wh_errs = np.zeros((n_real, len(t_grid)))
    for k in range(n_real):
        dx = rng.normal(0.0, 1e-15)
        for integ, arr in [("ias15", ias_errs), ("whfast", wh_errs)]:
            sim = rebound.Simulation()
            sim.G = 1.0
            sim.integrator = integ
            if integ == "whfast":
                sim.dt = T1 / 40.0
            sim.add(m=1.0)
            sim.add(m=1e-3, a=1.0 + dx, e=0.05, f=0.2)
            sim.add(m=1e-3, a=(2.5 ** (2.0 / 3.0)), e=0.05, f=1.7)
            sim.move_to_com()
            E0 = sim.energy()
            for idx, tg in enumerate(t_grid):
                sim.integrate(tg)
                arr[k, idx] = abs(sim.energy() - E0) / abs(E0)

    brouwer_df = pd.DataFrame(
        {
            "orbits": t_grid / T1,
            "ias15_rms_dE": np.sqrt(np.mean(ias_errs**2, axis=0)),
            "ias15_med_dE": np.median(ias_errs, axis=0),
            "whfast_rms_dE": np.sqrt(np.mean(wh_errs**2, axis=0)),
            "whfast_med_dE": np.median(wh_errs, axis=0),
        }
    )
    return conv_df, brouwer_df


def make_stage_c_figures(fig8_df: pd.DataFrame, conv_df: pd.DataFrame, brouwer_df: pd.DataFrame) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3})

    # Fig 1: Figure-eight orbit & conserved quantities
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))
    ax = axes[0]
    ax.plot(fig8_df["x1"], fig8_df["y1"], lw=2.0, label="Body 1", color="#1f77b4")
    ax.plot(fig8_df["x2"], fig8_df["y2"], lw=1.4, ls="--", label="Body 2", color="#ff7f0e")
    ax.plot(fig8_df["x3"], fig8_df["y3"], lw=1.0, ls=":", label="Body 3", color="#2ca02c")
    ax.scatter([fig8_df["x1"].iloc[0], fig8_df["x2"].iloc[0], fig8_df["x3"].iloc[0]],
               [fig8_df["y1"].iloc[0], fig8_df["y2"].iloc[0], fig8_df["y3"].iloc[0]],
               s=45, zorder=5, color="black", label="$t=0$")
    ax.set_aspect("equal")
    ax.set_xlabel("$x$")
    ax.set_ylabel("$y$")
    ax.set_title("Figure-Eight Choreography ($1\\,T$)")
    ax.legend(fontsize=8, loc="upper right")

    ax = axes[1]
    ax.semilogy(fig8_df["t"], np.maximum(fig8_df["rel_dE"], 1e-17), color="#1f77b4", label="$|\\Delta E / E_0|$ (IAS15)")
    ax.semilogy(fig8_df["t"], np.maximum(fig8_df["L_mag"], 1e-17), color="#d62728", label="$|\\mathbf{L}(t)|$")
    ax.set_xlabel("Time $t$")
    ax.set_ylabel("Error / Magnitude")
    ax.set_title("Energy & Zero-Angular-Momentum Conservation")
    ax.legend(fontsize=8)

    ax = axes[2]
    ax.plot(fig8_df["t"], fig8_df["I"], color="#9467bd", lw=1.8)
    ax.set_xlabel("Time $t$")
    ax.set_ylabel("Moment of Inertia $I(t)$")
    ax.set_title("Nearly Constant $I(t)$ Along Choreography")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig01_figure_eight_validation.png", dpi=300)
    fig.savefig(FIG_DIR / "fig01_figure_eight_validation.pdf")
    plt.close(fig)

    # Fig 2: Convergence & Brouwer's law
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.3))
    ax = axes[0]
    for integ, marker, col in [("leapfrog", "o", "#ff7f0e"), ("whfast", "s", "#1f77b4")]:
        sub = conv_df[conv_df["integrator"] == integ]
        ax.loglog(sub["dt_over_T"], sub["rel_dE"], marker=marker, color=col, lw=1.8, label=integ.upper())
    # Reference O(dt^2) slope
    dts = np.array([1.0 / 640, 1.0 / 20])
    ax.loglog(dts, 0.2 * (dts ** 2), "k--", lw=1.0, label="$\\propto \\Delta t^2$")
    ias_row = conv_df[conv_df["integrator"] == "ias15"].iloc[0]
    ax.axhline(ias_row["rel_dE"], color="#2ca02c", ls=":", lw=1.8, label=f"IAS15 adaptive ({ias_row['rel_dE']:.1e})")
    ax.set_xlabel("Timestep $\\Delta t / T_{\\rm orb}$")
    ax.set_ylabel("Relative Energy Error $|\\Delta E / E_0|$ (100 orbits)")
    ax.set_title("Two-Body ($e=0.5$) Integrator Convergence")
    ax.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax.set_xticks([1e-3, 3e-3, 1e-2, 3e-2, 6e-2])
    ax.get_xaxis().set_major_formatter(mticker.FormatStrFormatter("%.0e"))
    ax.legend(fontsize=8)

    ax = axes[1]
    orbs = brouwer_df["orbits"].values
    ax.loglog(orbs, brouwer_df["ias15_rms_dE"], "o-", ms=3.5, color="#2ca02c", label="IAS15 RMS (10 realizations)")
    ax.loglog(orbs, brouwer_df["whfast_rms_dE"], "s-", ms=3.5, color="#1f77b4", label="WHFast ($\\Delta t = T_1/40$) RMS")
    # t^0.5 reference line anchored at 100 orbits
    idx_ref = np.argmin(np.abs(orbs - 100.0))
    ref_y = brouwer_df["ias15_rms_dE"].iloc[idx_ref]
    ax.loglog(orbs, ref_y * np.sqrt(orbs / orbs[idx_ref]), "k--", lw=1.0, label="Brouwer's Law $\\propto t^{1/2}$")
    ax.set_xlabel("Inner Planet Orbits $t / T_1$")
    ax.set_ylabel("RMS Relative Energy Error")
    ax.set_title("Long-Term Energy Error Scaling (3-Body System)")
    ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig02_integrator_convergence_brouwer.png", dpi=300)
    fig.savefig(FIG_DIR / "fig02_integrator_convergence_brouwer.pdf")
    plt.close(fig)


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    TAB_DIR.mkdir(parents=True, exist_ok=True)

    twobody = run_twobody_validation()
    fig8_summary, fig8_df = run_figure8_validation()
    conv_df, brouwer_df = run_convergence_and_brouwer()

    fig8_df.to_csv(DATA_DIR / "stage_c_figure8_trace.csv", index=False)
    conv_df.to_csv(DATA_DIR / "stage_c_convergence.csv", index=False)
    brouwer_df.to_csv(DATA_DIR / "stage_c_brouwer.csv", index=False)
    conv_df.to_csv(TAB_DIR / "table_c2_convergence.csv", index=False)

    summary = {"twobody_validation": twobody, "figure8_validation": fig8_summary}
    (DATA_DIR / "stage_c_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    make_stage_c_figures(fig8_df, conv_df, brouwer_df)
    print(json.dumps(summary, indent=2))
    print("\nConvergence table:")
    print(conv_df.to_string(index=False))


if __name__ == "__main__":
    main()
