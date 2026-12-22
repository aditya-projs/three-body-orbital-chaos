# Three-Body Orbital Stability & Deterministic Chaos

**Author:** Aditya Mittal | **School:** GIIS Abu Dhabi | **Grade:** 11-B

Numerical investigation of orbital stability, integrator convergence, and deterministic chaos in Newtonian three-body gravitational systems using [`REBOUND`](https://github.com/hannorein/rebound) (`IAS15`, `WHFast`, `leapfrog`), bridging classical choreographies and close-encounter scattering to uncertainty-aware stability analyses of resonant two-planet exoplanetary systems.

---

## Project Scope & Architecture

All source code lives under `Code/`:

- `Code/physics/` — SymPy verification of the 10 classical integrals and Lagrange–Jacobi identity (`verify_derivations.py`), conserved-quantity diagnostics, Newton–Raphson two-body Kepler solver, and Simó's figure-eight initial conditions (`diagnostics.py`).
- `Code/integrators/` — Two-body Kepler benchmarks, figure-eight periodicity checks, $\mathcal{O}(\Delta t^2)$ `leapfrog` convergence, and Brouwer's-law energy-error scaling (`stage_c_validation.py`).
- `Code/chaos/` — Benettin-renormalized shadow-orbit Finite-Time Lyapunov Exponent (FTLE) implementation + `REBOUND` variational MEGNO wrapper (`lyapunov.py`), figure-eight mass-perturbation sweeps & Poincaré sections, and Pythagorean three-body close-encounter / predictability-horizon experiments (`stage_d_experiments.py`).
- `Code/experiments/` — Compact two-planet parameter-space stability maps across $(P_2/P_1, e_2, \mu, \Delta i, \Delta\varpi)$ (`stage_e_resonance_maps.py`) and a symmetric $25{,}000\,T_1$ MEGNO vs. FTLE horizon-convergence benchmark (`horizon_check.py`).
- `Code/exoplanets/` — NASA Exoplanet Archive TAP client (`fetch_nasa_archive.py`) and common-epoch Monte Carlo `IAS15+MEGNO` stability ensembles (`stage_f_mc_stability.py`).
- `Code/tests/` — Automated `pytest` verification suite (`test_stage_c.py`, `test_stage_d.py`, `test_stage_f.py`; 9/9 tests passing).
- `Code/build_reference_index.py`, `Code/search_index.py`, `Code/render_animations.py`, `Code/build_manuscript_pdf.py` — Auxiliary local PDF indexing, animation rendering, and build utilities.

---

## Verified Key Findings (From Saved Outputs)

### 1. Integrator Validation & Choreography Benchmarks
- **Two-Body Kepler ($e = 0.5$, 100 orbits):** `IAS15` achieves maximum $|\Delta E / E_0| = 3.90 \times 10^{-15}$ and position error $3.49 \times 10^{-12}$ across 500 sampled points; `leapfrog` exhibits clean $\mathcal{O}(\Delta t^2)$ convergence ($1.47 \times 10^{-2}$ at 40 steps/orbit down to $6.19 \times 10^{-5}$ at 640 steps/orbit, a $237\times$ reduction).
- **Equal-Mass Figure-Eight Choreography ($100\,T$):** `IAS15` preserves energy to $|\Delta E / E_0| = 1.73 \times 10^{-16}$ and angular momentum to $|\mathbf{L}| \le 8.46 \times 10^{-16}$, matching an independent `SciPy` `DOP853` ODE solution at $t=T$ to $3.49 \times 10^{-12}$ in phase space.

![Figure-Eight Validation](Results/figures/fig01_figure_eight_validation.png)

### 2. Close Encounters & Predictability Limits (Pythagorean Problem)
- Sampling across all 5,380 internal `IAS15` steps captures a deep close encounter at $r_{\min} = 4.14 \times 10^{-4}$ ($t = 15.83$) while maintaining $|\Delta E / E_0| \le 6.55 \times 10^{-10}$, culminating in binary formation and escape of $m_1 = 3$ ($\lambda_{\text{FTLE}}(60) = 0.314$, $\langle Y(60) \rangle = 6.33$).
- Increasing initial precision by $10^4\times$ (perturbation $\delta_0: 10^{-8} \to 10^{-12}$) extends the $\|\delta\mathbf{x}\| < 0.1$ predictability horizon only from $t = 49.74$ to $t = 56.89$.

![Pythagorean Close Encounters](Results/figures/fig04_pythagorean_close_encounters.png)

### 3. Resonance Stability Maps & 25,000-Orbit Horizon Convergence
- Across 1,890 coplanar two-planet runs ($P_2/P_1 \in [1.30, 2.30], e_2 \in [0, 0.30], 2{,}000\,T_1$), increasing planet-to-star mass ratio $\mu$ from $10^{-4}$ to $10^{-3}$ lowers the strictly regular fraction ($\langle Y \rangle \le 2.1$) from **71.2%** to **35.6%** while raising disruption from **10.6%** to **38.4%**, carving a sharp protective **3:2 resonant stability island** up to $e_2 \approx 0.20$.
- On a 45-point transect ($\mu = 10^{-3}, e_2 = 0.12, 1{,}500\,T_1$), `WHFast` survives on $34/45$ points (matching `IAS15` MEGNO $>3$ on $34/34$) and flags $11/45$ close-encounter points as disrupted (all $11$ confirmed chaotic by `IAS15`, $\langle Y \rangle \ge 62.9$). In consistent inverse-orbit units $[T_1^{-1}]$, `IAS15` MEGNO and shadow-orbit FTLE ($> 3\ln(1500)/1500 = 0.0146\,T_1^{-1}$) agree on $42/45$ (**93.3%**).
- In a symmetric $25{,}000\,T_1$ convergence test across 15 systems ($P_2/P_1 \in [1.45, 2.15]$), both MEGNO and FTLE reach **93.3%** self-consistency between $5{,}000\,T_1$ and $25{,}000\,T_1$ and agree with each other on $13/15$ (**86.7%**) at $25{,}000\,T_1$.

![Resonance Stability Maps](Results/figures/fig05_resonance_stability_maps.png)

### 4. Common-Epoch Exoplanet Stability Under Observational Uncertainties
Using published common-epoch phases ($T_p$ or $\lambda_0$) across **1,806 `IAS15+MEGNO` runs** ($1{,}000\,P_1$) classified uniformly into Regular ($\langle Y \rangle \le 2.1$), Transitional ($2.1 < \langle Y \rangle \le 3.0$), Chaotic surviving ($\langle Y \rangle > 3.0$), and Disrupted:

| System & Orbital Solution | Nom. $\langle Y \rangle$ | Coplanar ($\Delta i=0^\circ$) Reg / Trans / Chao / Disr [%] | 3D Inclined ($\Delta i$ obs. or $\le 20^\circ$) Reg / Trans / Chao / Disr [%] |
|---|---:|---|---|
| **HD 45364** (3:2, Li et al. 2022 Dyn) | $1.962$ | $88.7 / 6.0 / 5.3 / 0.0$ | $67.3 / 18.0 / 14.7 / 0.0$ |
| **TOI-216** (2:1, Dawson et al. 2021) | $2.102$ | $49.3 / 50.7 / 0.0 / 0.0$ | $27.3 / 72.7 / 0.0 / 0.0$ |
| **HD 82943** (2:1, Baluev & Beaugé 2014 Table 1, Archive) | Disrupted ($500\,P_1$) | $3.3 / 13.3 / 24.7 / 58.7$ | $26.0 / 2.7 / 36.0 / 35.3$ |
| **HD 82943** (2:1, Baluev & Beaugé 2014 Table 2 ACR) | $1.996$ | $100.0 / 0.0 / 0.0 / 0.0$ | $25.3 / 6.0 / 34.0 / 34.7$ |
| **HD 200964** (4:3, Luhn et al. 2019 Kep, Archive) | Disrupted ($50\,P_1$) | $0.0 / 0.0 / 4.0 / 96.0$ | $0.0 / 0.0 / 28.7 / 71.3$ |
| **HD 200964** (4:3, Rosenthal et al. 2019 4:3 Dyn) | $1.998$ | $36.0 / 0.0 / 10.7 / 53.3$ | $2.0 / 0.0 / 32.0 / 66.0$ |

![Exoplanet Monte Carlo Stability](Results/figures/fig08_exoplanet_mc_stability.png)

---

## Setup & Reproduction

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# Run automated physics & integrator test suite (9 tests)
PYTHONPATH=. pytest -v Code/tests/

# Verify symbolic conservation laws & Lagrange-Jacobi identity
PYTHONPATH=. python Code/physics/verify_derivations.py

# Run simulation stages (writes outputs locally to Data/ and Results/)
PYTHONPATH=. python Code/integrators/stage_c_validation.py
PYTHONPATH=. python Code/chaos/stage_d_experiments.py
PYTHONPATH=. python Code/experiments/stage_e_resonance_maps.py
PYTHONPATH=. python Code/experiments/horizon_check.py
PYTHONPATH=. python Code/exoplanets/fetch_nasa_archive.py
PYTHONPATH=. python Code/exoplanets/stage_f_mc_stability.py
```
