"""Horizon sensitivity & symmetric 25,000-orbit reference (MEGNO + Shadow FTLE) in consistent T1^-1 units."""

from __future__ import annotations

import importlib.metadata as md
import json
import math
import platform
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import rebound

from Code.chaos.lyapunov import compute_shadow_ftle


ROOT = Path(__file__).resolve().parent.parent.parent
DATA_DIR = ROOT / "Data"
TAB_DIR = ROOT / "Results" / "tables"
RES_DIR = ROOT / "Results"
T1 = 2.0 * math.pi


def _eval_horizon(task: tuple) -> dict:
    pratio, n_orbits = task
    t_max = n_orbits * T1
    a2 = pratio ** (2.0 / 3.0)

    def fac():
        s = rebound.Simulation()
        s.G = 1.0
        s.integrator = "ias15"
        s.add(m=1.0)
        s.add(m=1e-3, a=1.0, e=0.02, f=0.0)
        s.add(m=1e-3, a=a2, e=0.12, f=0.7)
        s.move_to_com()
        return s

    # Use renorm_dt = 10 T1 (or 25 T1 for 25k to keep runtime compact)
    renorm = 20.0 * T1 if n_orbits >= 25000 else 10.0 * T1
    sh = compute_shadow_ftle(fac, t_max=t_max, renorm_dt=renorm, d0=1e-9, escape_dist=50.0)

    s = fac()
    s.init_megno(seed=42)
    s.integrate(t_max)
    return {
        "pratio": pratio,
        "n_orbits": n_orbits,
        "megno": float(s.megno()),
        # Convert from inverse simulation time (T1 = 2*pi) to inverse inner orbits [T1^-1]
        "var_lyap_T1": float(s.lyapunov()) * T1,
        "shadow_ftle_T1": float(sh["ftle"]) * T1,
    }


def main() -> None:
    pratios = np.linspace(1.45, 2.15, 15)
    tasks = [(float(pr), n_orb) for n_orb in (500, 1500, 5000, 25000) for pr in pratios]

    t0 = time.perf_counter()
    with ProcessPoolExecutor(max_workers=8) as ex:
        rows = list(ex.map(_eval_horizon, tasks, chunksize=2))
    df = pd.DataFrame(rows)
    df.to_csv(DATA_DIR / "stage_e_horizon_sensitivity.csv", index=False)

    ref_df = df[df["n_orbits"] == 25000].set_index("pratio")
    ref_megno_ch = ref_df["megno"] > 3.0
    # At 25,000 T1, orbital linear-shear floor ln(25000)/25000 = 4.05e-4 T1^-1 -> 3x floor = 1.22e-3 T1^-1
    floor_25k = math.log(25000.0) / 25000.0
    ref_ftle_ch = ref_df["shadow_ftle_T1"] > (3.0 * floor_25k)

    summary = []
    for n_orb in (500, 1500, 5000, 25000):
        sub = df[df["n_orbits"] == n_orb].set_index("pratio")
        # Analytical orbital linear-shear floor in [T1^-1]: ln(N_orb) / N_orb
        floor_T1 = math.log(float(n_orb)) / float(n_orb)
        ftle_thr_T1 = 3.0 * floor_T1
        meg_ch = sub["megno"] > 3.0
        ftle_ch = sub["shadow_ftle_T1"] > ftle_thr_T1
        summary.append(
            {
                "n_orbits": n_orb,
                "shear_floor_T1": floor_T1,
                "ftle_3x_floor_T1": ftle_thr_T1,
                "megno_chaotic_frac": float(meg_ch.mean()),
                "ftle_chaotic_frac": float(ftle_ch.mean()),
                "megno_vs_ftle_agree": float((meg_ch == ftle_ch).mean()),
                "megno_agree_25k_megno_ref": float((meg_ch == ref_megno_ch).mean()),
                "ftle_agree_25k_ftle_ref": float((ftle_ch == ref_ftle_ch).mean()),
            }
        )
    sum_df = pd.DataFrame(summary)
    sum_df.to_csv(TAB_DIR / "table_e2_horizon_sensitivity.csv", index=False)

    comp = pd.DataFrame({
        "pratio": pratios,
        "megno_5000": df[df["n_orbits"] == 5000].sort_values("pratio")["megno"].values,
        "ftle_5000_T1": df[df["n_orbits"] == 5000].sort_values("pratio")["shadow_ftle_T1"].values,
        "megno_25000": df[df["n_orbits"] == 25000].sort_values("pratio")["megno"].values,
        "ftle_25000_T1": df[df["n_orbits"] == 25000].sort_values("pratio")["shadow_ftle_T1"].values,
        "lyap_25000_T1": df[df["n_orbits"] == 25000].sort_values("pratio")["var_lyap_T1"].values,
    })
    comp.to_csv(DATA_DIR / "stage_e_25k_reference.csv", index=False)

    prov = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "platform": platform.platform(),
        "machine": platform.machine(),
        "python": platform.python_version(),
        "rebound_version": rebound.__version__,
        "rebound_build": rebound.__build__,
        "packages": {
            p: md.version(p)
            for p in ["rebound", "numpy", "scipy", "matplotlib", "pandas", "sympy", "astropy", "pytest"]
        },
    }
    (RES_DIR / "provenance.json").write_text(json.dumps(prov, indent=2), encoding="utf-8")
    print(f"Horizon + symmetric 25k reference finished in {time.perf_counter()-t0:.1f}s")
    print(sum_df.to_string(index=False))
    print("\n5000 vs 25000 (both MEGNO and FTLE in T1^-1):")
    print(comp.to_string(index=False))


if __name__ == "__main__":
    main()
