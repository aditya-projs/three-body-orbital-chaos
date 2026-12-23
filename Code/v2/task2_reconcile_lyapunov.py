"""Task 2: Reconcile Lyapunov times t_L across variational MLE, MEGNO slope fit, and shadow-orbit FTLE."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd
import rebound

from Code.chaos.lyapunov import compute_shadow_ftle


ROOT = Path(__file__).resolve().parent.parent.parent
DATA_V2 = ROOT / "Data" / "v2"
TAB_V2 = ROOT / "Results" / "v2" / "tables"
T1 = 2.0 * math.pi


def analyze_system(pratio: float, n_orbits: int = 25000) -> dict:
    a2 = pratio ** (2.0 / 3.0)

    def fac() -> rebound.Simulation:
        s = rebound.Simulation()
        s.G = 1.0
        s.integrator = "ias15"
        s.add(m=1.0)
        s.add(m=1e-3, a=1.0, e=0.02, f=0.0)
        s.add(m=1e-3, a=a2, e=0.12, f=0.7)
        s.move_to_com()
        return s

    t_max = n_orbits * T1
    # 1. Sample full MEGNO(t) and variational lyapunov(t)
    s = fac()
    s.init_megno(seed=42)
    n_pts = 250
    t_orbs = np.linspace(0.0, float(n_orbits), n_pts + 1)[1:]
    megno_ts = np.empty(n_pts)
    lyap_ts = np.empty(n_pts)
    for i, orb in enumerate(t_orbs):
        s.integrate(orb * T1)
        megno_ts[i] = s.megno()
        lyap_ts[i] = s.lyapunov() * T1  # in [T1^-1]

    # Second-half linear fit <Y(t)> = a + b * (t/T1): chaotic <Y> ~ (lambda/2) * t => lambda_slope = 2*b [T1^-1]
    half = n_pts // 2
    t_half = t_orbs[half:]
    y_half = megno_ts[half:]
    b_slope, a_intercept = np.polyfit(t_half, y_half, 1)
    # Standard error of slope b
    y_pred = a_intercept + b_slope * t_half
    s2 = np.sum((y_half - y_pred) ** 2) / (len(t_half) - 2)
    b_se = math.sqrt(s2 / np.sum((t_half - np.mean(t_half)) ** 2))

    lam_slope = max(0.0, 2.0 * float(b_slope))
    lam_var = float(lyap_ts[-1])

    # 2. Shadow-orbit FTLE
    sh = compute_shadow_ftle(fac, t_max=t_max, renorm_dt=20.0 * T1, d0=1e-9, escape_dist=50.0)
    lam_ftle = float(sh["ftle"]) * T1
    shear_floor = math.log(float(n_orbits)) / float(n_orbits)

    return {
        "pratio": pratio,
        "megno_end": float(megno_ts[-1]),
        "megno_slope_b_per_T1": float(b_slope),
        "megno_slope_se": float(b_se),
        "lambda_var_T1": lam_var,
        "t_L_var_T1": (1.0 / lam_var) if lam_var > 0 else math.inf,
        "lambda_slope_2b_T1": lam_slope,
        "t_L_slope_T1": (1.0 / lam_slope) if lam_slope > 0 else math.inf,
        "lambda_ftle_T1": lam_ftle,
        "naive_1_over_ftle_T1": (1.0 / lam_ftle) if lam_ftle > 0 else math.inf,
        "shear_floor_T1": shear_floor,
        "naive_1_over_floor_T1": 1.0 / shear_floor,
    }


def main() -> None:
    DATA_V2.mkdir(parents=True, exist_ok=True)
    TAB_V2.mkdir(parents=True, exist_ok=True)
    rows = [analyze_system(pr) for pr in (1.80, 1.90, 1.95, 2.00, 2.15)]
    df = pd.DataFrame(rows)
    df.to_csv(DATA_V2 / "task2_lyapunov_reconciliation.csv", index=False)
    df.to_csv(TAB_V2 / "table_v2_lyapunov_reconciliation.csv", index=False)
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
