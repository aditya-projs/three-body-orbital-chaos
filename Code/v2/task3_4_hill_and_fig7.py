"""Tasks 3 & 4: Hill-stability & orbit-crossing separation on E1 & E3 maps + reproducible Figure 5 & 7 v2."""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parent.parent.parent
DATA_DIR = ROOT / "Data"
DATA_V2 = ROOT / "Data" / "v2"
FIG_V2 = ROOT / "Results" / "v2" / "figures"
TAB_V2 = ROOT / "Results" / "v2" / "tables"


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    if n == 0:
        return (math.nan, math.nan)
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return (max(0.0, 100.0 * (center - half)), min(100.0, 100.0 * (center + half)))


def gladman_hill_metrics(mu1: float, mu2: float, pratio: float, e1: float, e2: float, inc_deg: float = 0.0) -> dict:
    """Compute mutual Hill separation, Gladman (1993) / Marchal-Bozis (1982) Hill stability, and orbit crossing.

    Uses a1 = 1.0, a2 = pratio**(2/3).
    Gladman (1993) / Marchal & Bozis (1982) criterion:
      (mu1 + mu2 * a1/a2) * (mu1*sqrt(1-e1^2) + mu2*sqrt(1-e2^2)*sqrt(a2/a1)*cos(i_mut))^2
      > (mu1+mu2)^3 + 3^(4/3) * mu1 * mu2 * (mu1+mu2)^(5/3)
    """
    a1 = 1.0
    a2 = pratio ** (2.0 / 3.0)
    alpha = mu1 + mu2
    r_h = ((alpha / 3.0) ** (1.0 / 3.0)) * 0.5 * (a1 + a2)
    delta_rh = (a2 - a1) / r_h

    g1 = math.sqrt(max(0.0, 1.0 - e1 * e1))
    g2 = math.sqrt(max(0.0, 1.0 - e2 * e2))
    cos_i = math.cos(math.radians(inc_deg))
    lhs = (mu1 + mu2 * (a1 / a2)) * ((mu1 * g1 + mu2 * g2 * math.sqrt(a2 / a1) * cos_i) ** 2)
    rhs = (alpha ** 3) + (3.0 ** (4.0 / 3.0)) * mu1 * mu2 * (alpha ** (5.0 / 3.0))
    hill_stable = bool(lhs > rhs)

    Q1 = a1 * (1.0 + e1)
    q2 = a2 * (1.0 - e2)
    orbit_crossing = bool(q2 <= Q1)
    return {
        "a2": a2,
        "delta_RH": delta_rh,
        "hill_stable": hill_stable,
        "orbit_crossing": orbit_crossing,
        "hill_and_noncrossing": bool(hill_stable and not orbit_crossing),
    }


def summarize_four_tier(df: pd.DataFrame, subset_name: str, group_name: str) -> dict:
    n = len(df)
    disr = df["unstable"].astype(bool)
    reg = (~disr) & (df["megno"] <= 2.1)
    trans = (~disr) & (df["megno"] > 2.1) & (df["megno"] <= 3.0)
    chao = (~disr) & (df["megno"] > 3.0)
    out = {"group": group_name, "subset": subset_name, "n": int(n)}
    for key, mask in [("reg", reg), ("trans", trans), ("chao", chao), ("disr", disr)]:
        k = int(mask.sum())
        lo, hi = wilson_ci(k, n)
        out[f"{key}_k"] = k
        out[f"{key}_pct"] = 100.0 * k / n if n else math.nan
        out[f"{key}_ci95"] = f"[{lo:.1f}, {hi:.1f}]"
    return out


def make_v2_figures(e1_df: pd.DataFrame, e3_df: pd.DataFrame) -> None:
    FIG_V2.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.size": 10})

    # Custom colormap with masked NaN (Disrupted) shown in distinct light-cyan/slate
    cmap = plt.get_cmap("inferno").copy()
    cmap.set_bad(color="#5bc0be")

    # Fig 5 v2: P2/P1 vs e2 with distinct Disrupted color + Gladman Hill & Orbit-Crossing boundaries
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 4.9), sharey=True)
    for ax, mu, title in [
        (axes[0], 1e-4, "Sub-Neptune Regime ($\\mu = m_p/M_\\star = 10^{-4}$)"),
        (axes[1], 1e-3, "Jupiter-Mass Regime ($\\mu = m_p/M_\\star = 10^{-3}$)"),
    ]:
        sub = e1_df[e1_df["mu"] == mu].copy()
        sub["vis_val"] = np.where(sub["unstable"], np.nan, np.log10(np.clip(sub["megno"], 1.5, 80.0)))
        piv = sub.pivot(index="e2", columns="pratio", values="vis_val")
        piv_cross = sub.pivot(index="e2", columns="pratio", values="orbit_crossing")
        piv_hill = sub.pivot(index="e2", columns="pratio", values="hill_stable")
        X, Y = np.meshgrid(piv.columns.values, piv.index.values)
        pcm = ax.pcolormesh(X, Y, piv.values, shading="auto", cmap=cmap, vmin=0.18, vmax=1.9)

        # Contour analytical boundaries
        ax.contour(X, Y, piv_hill.values.astype(float), levels=[0.5], colors=["white"], linewidths=1.7, linestyles=["-"])
        ax.contour(X, Y, piv_cross.values.astype(float), levels=[0.5], colors=["#ffd166"], linewidths=1.5, linestyles=["--"])

        for pr_res, lbl in [(1.5, "3:2"), (2.0, "2:1")]:
            ax.axvline(pr_res, color="#00f5d4", ls=":", lw=1.2, alpha=0.9)
            ax.text(
                pr_res + 0.012, 0.280, lbl, color="#00f5d4", fontsize=9, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.15", facecolor="black", alpha=0.6, edgecolor="none"),
            )
        ax.set_xlabel("Period Ratio $P_2 / P_1$")
        ax.set_title(title)

    axes[0].set_ylabel("Outer Eccentricity $e_2$ ($e_1 = 0.02$)")
    handles = [
        mpatches.Patch(color="#5bc0be", label="Disrupted ($\\Delta a/a > 0.5$ or $\\Delta E/E > 10^{-2}$)"),
        plt.Line2D([0], [0], color="white", lw=1.7, label="Gladman Hill-stable boundary"),
        plt.Line2D([0], [0], color="#ffd166", lw=1.5, ls="--", label="Orbit crossing ($q_2 = Q_1$)"),
    ]
    axes[1].legend(handles=handles, loc="lower right", fontsize=7.5, framealpha=0.85, facecolor="#222222", labelcolor="white")
    cbar = fig.colorbar(pcm, ax=axes, fraction=0.025, pad=0.02)
    cbar.set_label("$\\log_{10}\\langle Y \\rangle$ (Surviving: Regular $\\leq 0.32$; Chaotic $> 0.48$)")
    fig.savefig(FIG_V2 / "fig05_v2_resonance_hill_maps.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG_V2 / "fig05_v2_resonance_hill_maps.pdf", bbox_inches="tight")
    plt.close(fig)

    # Fig 7 v2: Mutual Inclination & Apsidal Alignment with distinct Disrupted color + Hill boundary
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 7.8), sharex=True, sharey=True)
    panels = [
        (0, 0, 1.530, 0.0, "3:2 ($P_2/P_1=1.530$), Aligned ($\\Delta\\varpi=0^\\circ$)"),
        (0, 1, 1.530, 180.0, "3:2 ($P_2/P_1=1.530$), Anti-aligned ($\\Delta\\varpi=180^\\circ$)"),
        (1, 0, 2.006, 0.0, "2:1 ($P_2/P_1=2.006$), Aligned ($\\Delta\\varpi=0^\\circ$)"),
        (1, 1, 2.006, 180.0, "2:1 ($P_2/P_1=2.006$), Anti-aligned ($\\Delta\\varpi=180^\\circ$)"),
    ]
    for r_i, c_i, pr, dw, ttl in panels:
        ax = axes[r_i, c_i]
        sub = e3_df[(np.isclose(e3_df["pratio"], pr)) & (np.isclose(e3_df["dvarpi_deg"], dw))].copy()
        sub["vis_val"] = np.where(sub["unstable"], np.nan, np.log10(np.clip(sub["megno"], 1.5, 80.0)))
        piv = sub.pivot(index="e2", columns="inc_deg", values="vis_val")
        piv_hill = sub.pivot(index="e2", columns="inc_deg", values="hill_stable")
        piv_cross = sub.pivot(index="e2", columns="inc_deg", values="orbit_crossing")
        X, Y = np.meshgrid(piv.columns.values, piv.index.values)
        pcm = ax.pcolormesh(X, Y, piv.values, shading="auto", cmap=cmap, vmin=0.18, vmax=1.9)

        if np.any(piv_hill.values) and not np.all(piv_hill.values):
            ax.contour(X, Y, piv_hill.values.astype(float), levels=[0.5], colors=["white"], linewidths=1.6)
        if np.any(piv_cross.values) and not np.all(piv_cross.values):
            ax.contour(X, Y, piv_cross.values.astype(float), levels=[0.5], colors=["#ffd166"], linewidths=1.4, linestyles=["--"])

        ax.set_title(ttl, fontsize=10)
        if r_i == 1:
            ax.set_xlabel("Mutual Inclination $\\Delta i$ [deg]")
        if c_i == 0:
            ax.set_ylabel("Outer Eccentricity $e_2$ ($e_1 = 0.05$)")

    handles = [
        mpatches.Patch(color="#5bc0be", label="Disrupted ($\\Delta a/a > 0.5$ or $\\Delta E/E > 10^{-2}$)"),
        plt.Line2D([0], [0], color="white", lw=1.6, label="Gladman 3D Hill-stable boundary"),
        plt.Line2D([0], [0], color="#ffd166", lw=1.4, ls="--", label="Orbit crossing ($q_2 = Q_1$)"),
    ]
    axes[1, 1].legend(handles=handles, loc="upper right", fontsize=7.5, framealpha=0.85, facecolor="#222222", labelcolor="white")
    cbar = fig.colorbar(pcm, ax=axes, fraction=0.025, pad=0.02)
    cbar.set_label("$\\log_{10}\\langle Y \\rangle$ (Surviving orbits only)")
    fig.savefig(FIG_V2 / "fig07_v2_inclination_hill_maps.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG_V2 / "fig07_v2_inclination_hill_maps.pdf", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    DATA_V2.mkdir(parents=True, exist_ok=True)
    TAB_V2.mkdir(parents=True, exist_ok=True)

    e1_df = pd.read_csv(DATA_DIR / "stage_e1_resonance_maps.csv")
    e3_df = pd.read_csv(DATA_DIR / "stage_e3_inclination_apsidal.csv")

    for df in (e1_df, e3_df):
        metrics = [
            gladman_hill_metrics(r.mu, r.mu, r.pratio, r.e1, r.e2, r.inc_deg)
            for r in df.itertuples(index=False)
        ]
        m_df = pd.DataFrame(metrics)
        for col in m_df.columns:
            df[col] = m_df[col].values

    e1_df.to_csv(DATA_V2 / "stage_e1_with_hill.csv", index=False)
    e3_df.to_csv(DATA_V2 / "stage_e3_with_hill.csv", index=False)

    summary_rows = []
    for mu in (1e-4, 1e-3):
        sub = e1_df[e1_df["mu"] == mu]
        summary_rows.append(summarize_four_tier(sub, "whole_grid", f"E1_mu_{mu:.0e}"))
        summary_rows.append(summarize_four_tier(sub[sub["hill_and_noncrossing"]], "hill_stable_noncrossing", f"E1_mu_{mu:.0e}"))

    for pr in (1.530, 2.006):
        for dw in (0.0, 180.0):
            sub = e3_df[(np.isclose(e3_df["pratio"], pr)) & (np.isclose(e3_df["dvarpi_deg"], dw))]
            lbl = f"E3_pr{pr:.3f}_dw{int(dw)}"
            summary_rows.append(summarize_four_tier(sub, "whole_grid", lbl))
            summary_rows.append(summarize_four_tier(sub[sub["hill_and_noncrossing"]], "hill_stable_noncrossing", lbl))

    sum_df = pd.DataFrame(summary_rows)
    sum_df.to_csv(TAB_V2 / "table_v2_hill_subset_summary.csv", index=False)
    make_v2_figures(e1_df, e3_df)
    print(sum_df[["group", "subset", "n", "reg_pct", "trans_pct", "chao_pct", "disr_pct"]].to_string(index=False))


if __name__ == "__main__":
    main()
