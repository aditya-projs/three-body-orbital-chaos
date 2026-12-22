"""Fetch confirmed 2-planet systems near 3:2 or 2:1 resonances from NASA Exoplanet Archive TAP API."""

from __future__ import annotations

import io
import json
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import requests


OUT_DIR = Path(__file__).resolve().parent.parent.parent / "Data"
TARGET_HOSTS = [
    "GJ 876",
    "HD 45364",
    "HD 82943",
    "HD 73526",
    "HD 128311",
    "Kepler-36",
    "Kepler-9",
    "TOI-216",
    "HD 200964",
]


def query_tap(sql: str) -> pd.DataFrame:
    base = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
    resp = requests.get(
        base,
        params={"query": " ".join(sql.split()), "format": "csv"},
        headers={"User-Agent": "PhysicsResearch-3Body/1.0"},
        timeout=30,
    )
    if not resp.ok:
        raise RuntimeError(f"TAP {resp.status_code}: {resp.text[:500]}")
    return pd.read_csv(io.StringIO(resp.text))


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    hosts_sql = ", ".join(f"'{h}'" for h in TARGET_HOSTS)
    sql_ps = f"""
    SELECT pl_name, hostname, sy_pnum, discoverymethod, disc_year,
           pl_orbper, pl_orbpererr1, pl_orbpererr2,
           pl_orbsmax, pl_orbsmaxerr1, pl_orbsmaxerr2,
           pl_orbeccen, pl_orbeccenerr1, pl_orbeccenerr2,
           pl_orblper, pl_orblpererr1, pl_orblpererr2,
           pl_orbincl, pl_orbinclerr1, pl_orbinclerr2,
           pl_bmassj, pl_bmassjerr1, pl_bmassjerr2, pl_bmassprov,
           st_mass, st_masserr1, st_masserr2, pl_refname
    FROM ps
    WHERE default_flag = 1 AND hostname IN ({hosts_sql})
    ORDER BY hostname, pl_orbper
    """
    df = query_tap(sql_ps)
    raw_path = OUT_DIR / "nasa_exoplanets_default_raw.csv"
    df.to_csv(raw_path, index=False)

    meta = {
        "queried_utc": datetime.now(timezone.utc).isoformat(),
        "endpoint": "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
        "table": "ps (default_flag=1)",
        "sql": " ".join(sql_ps.split()),
        "rows": len(df),
    }
    (OUT_DIR / "nasa_exoplanets_query_meta.json").write_text(
        json.dumps(meta, indent=2), encoding="utf-8"
    )
    print(f"Saved {len(df)} rows to {raw_path}")
    cols = [
        "hostname", "pl_name", "sy_pnum", "discoverymethod",
        "pl_orbper", "pl_orbeccen", "pl_orbeccenerr1", "pl_orbeccenerr2",
        "pl_bmassj", "pl_bmassprov", "st_mass",
    ]
    print(df[cols].to_string(index=False))


if __name__ == "__main__":
    main()
