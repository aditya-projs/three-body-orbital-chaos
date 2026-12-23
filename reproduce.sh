#!/usr/bin/env bash
# One-command full reproduction pipeline (runs all analysis stages + tests)
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY="${ROOT_DIR}/.venv/bin/python"
export PYTHONPATH="${ROOT_DIR}"

echo "[1/7] Symbolic verification of 3-body conservation laws..."
"${PY}" "${ROOT_DIR}/Code/physics/verify_derivations.py"

echo "[2/7] Stage C validation & convergence..."
"${PY}" "${ROOT_DIR}/Code/integrators/stage_c_validation.py"

echo "[3/7] Stage D chaos diagnostics & Pythagorean close encounters..."
"${PY}" "${ROOT_DIR}/Code/chaos/stage_d_experiments.py"

echo "[4/7] Stage E resonance maps, horizon check, & Hill-stability overlays..."
"${PY}" "${ROOT_DIR}/Code/experiments/stage_e_resonance_maps.py"
"${PY}" "${ROOT_DIR}/Code/experiments/horizon_check.py"
"${PY}" "${ROOT_DIR}/Code/chaos/reconcile_lyapunov.py"
"${PY}" "${ROOT_DIR}/Code/experiments/hill_stability_maps.py"

echo "[5/7] Stage F common-epoch exoplanet ensembles, inclination priors, & 20k-100k horizons..."
"${PY}" "${ROOT_DIR}/Code/exoplanets/stage_f_mc_stability.py"
"${PY}" "${ROOT_DIR}/Code/exoplanets/exoplanet_priors_horizons.py"

echo "[6/7] Running automated pytest suite..."
"${PY}" -m pytest -v "${ROOT_DIR}/Code/tests/"

echo "[7/7] Reproduction complete."
