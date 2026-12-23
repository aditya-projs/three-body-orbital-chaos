# Resonant Protection, Hill Boundaries, and Fit-Dependent Chaos in Three-Body and Two-Planet Exoplanetary Systems

**Author:** Aditya Mittal | **School:** GIIS Abu Dhabi | **Grade:** 11

Numerical investigation of orbital stability, integrator convergence, and deterministic chaos in Newtonian three-body gravitational systems using [`REBOUND`](https://github.com/hannorein/rebound) (`IAS15`, `WHFast`, `leapfrog`), bridging classical choreographies and close-encounter scattering to common-epoch stability audits of resonant two-planet exoplanetary systems.

---

## Project Scope & Architecture

All source code lives under `Code/`:

- `Code/physics/` — SymPy verification of the 10 classical integrals and Lagrange–Jacobi identity (`verify_derivations.py`), conserved-quantity diagnostics, Newton–Raphson two-body Kepler solver, and Simó's figure-eight initial conditions (`diagnostics.py`).
- `Code/integrators/` — Two-body Kepler benchmarks, figure-eight periodicity checks, $\mathcal{O}(\Delta t^2)$ `leapfrog` convergence, and Brouwer's-law energy-error scaling (`stage_c_validation.py`).
- `Code/chaos/` — Benettin-renormalized shadow-orbit Finite-Time Lyapunov Exponent (FTLE) implementation + `REBOUND` variational MEGNO wrapper (`lyapunov.py`), figure-eight mass-perturbation sweeps & Poincaré sections, and Pythagorean three-body close-encounter / predictability-horizon experiments (`stage_d_experiments.py`).
- `Code/experiments/` — Compact two-planet parameter-space stability maps across $(P_2/P_1, e_2, \mu, \Delta i, \Delta\varpi)$ (`stage_e_resonance_maps.py`) and a symmetric $25{,}000\,T_1$ MEGNO vs. FTLE horizon-convergence benchmark (`horizon_check.py`).
- `Code/exoplanets/` — NASA Exoplanet Archive TAP client (`fetch_nasa_archive.py`) and common-epoch Monte Carlo `IAS15+MEGNO` stability ensembles (`stage_f_mc_stability.py`).
- `Code/v2/` — Hill-subset separation and Figure 7 inclination/apsidal maps (`task3_4_hill_and_fig7.py`), Lyapunov-time reconciliation (`task2_reconcile_lyapunov.py`), and five-prior inclination/mass-scaling ensembles plus 20k/100k horizons (`task5_6_exoplanet_v2.py`).
- `Code/tests/` — Automated `pytest` verification suite (`test_stage_c.py`, `test_stage_d.py`, `test_stage_f.py`, `test_v2_review.py`; 13/13 tests passing).
- `Code/build_reference_index.py`, `Code/search_index.py` — Local PDF reference-corpus indexing and search utilities.

---

## Verified Key Findings

### 1. Integrator Validation & Choreography Benchmarks
- **Two-Body Kepler ($e = 0.5$, 100 orbits):** `IAS15` achieves maximum $|\Delta E / E_0| = 3.90 \times 10^{-15}$ and position error $3.49 \times 10^{-12}$ across 500 sampled points; `WHFast` reaches $2.39 \times 10^{-14}$ energy error; `leapfrog` exhibits clean $\mathcal{O}(\Delta t^2)$ convergence ($1.47 \times 10^{-2}$ at 40 steps/orbit down to $6.19 \times 10^{-5}$ at 640 steps/orbit, a $237\times$ reduction).
- **Equal-Mass Figure-Eight Choreography ($100\,T$):** `IAS15` preserves energy to $|\Delta E / E_0| = 1.73 \times 10^{-16}$ and angular momentum to $|\mathbf{L}| \le 8.46 \times 10^{-16}$, matching an independent `SciPy` `DOP853` solution at $t=T$ to $3.49 \times 10^{-12}$ in phase space.
- **Pythagorean Close Encounters:** Sampling all 5,380 internal `IAS15` steps captures a close encounter at $r_{\min} = 4.14 \times 10^{-4}$ ($t = 15.83$) while holding $|\Delta E / E_0| \le 6.55 \times 10^{-10}$, culminating in binary formation and escape of $m_1 = 3$ ($\lambda_{\text{FTLE}}(60) = 0.314$, $\langle Y(60) \rangle = 6.33$). Increasing initial precision $10^4\times$ ($\delta_0: 10^{-8} \to 10^{-12}$) extends the $\|\delta\mathbf{x}\| < 0.1$ horizon from $t = 49.74$ to $t = 56.89$.

![Equal-mass figure-eight choreography and conservation benchmark](Results/figures/fig01_figure_eight_validation.png)

![Pythagorean three-body close encounters and divergence](Results/figures/fig04_pythagorean_close_encounters.png)

### 2. Resonance Maps, Hill Separation & 25,000-Orbit Convergence
- Across **3,535 two-planet configurations** (E1 `1,890`, E2 `45`, E3 `1,600`), applying Gladman (1993) / Marchal & Bozis (1982) Hill stability and orbit-crossing boundaries separates macroscopic instability from genuine resonant protection: `0/627` and `0/394` disrupted runs lie inside the Hill-stable, non-crossing subsets, while `24.1%` of Hill-stable $\mu = 10^{-3}$ systems remain chaotic.
- Increasing $\mu$ from $10^{-4}$ to $10^{-3}$ lowers the strictly regular fraction from **71.2%** to **35.6%** and raises disruption from **10.6%** to **38.4%**, carving a protective **3:2 resonant island** up to $e_2 \approx 0.20$.
- On the 45-point E2 transect ($\mu = 10^{-3}, e_2 = 0.12, 1{,}500\,T_1$), `WHFast` survives on $34/45$ points, matching `IAS15` MEGNO $>3$ on $34/34$; `IAS15` MEGNO and shadow-orbit FTLE agree on $42/45$ (**93.3%**) in consistent $[T_1^{-1}]$ units.
- Symmetric $25{,}000\,T_1$ convergence tests across 15 systems show **93.3%** self-consistency between $5{,}000\,T_1$ and $25{,}000\,T_1$ and **86.7%** mutual agreement at $25{,}000\,T_1$; Table 4 reconciles `t_L,slope`, `t_L,var`, and finite-time shear-biased `1/λ_FTLE`.
- In E3, anti-aligned apsides at 3:2 double regularity (`21.8%` vs. `10.8%`) with comparable disruption; the $\Delta i \gtrsim 20^\circ\text{--}40^\circ$ chaos onset appears only in 3:2 panels, while 2:1 panels stay mostly regular/transitional to $60^\circ$.

![Resonance stability maps with Hill-stability and crossing boundaries](Results/v2/figures/fig05_v2_resonance_hill_maps.png)

![Mutual inclination and apsidal alignment Hill-stability maps](Results/v2/figures/fig07_v2_inclination_hill_maps.png)

### 3. Common-Epoch Exoplanet Audits
Using published common-epoch phases ($T_p$ or $\lambda_0$), nominal integrations reach $100{,}000\,P_1$ and Monte Carlo ensembles total **4,056 runs** across five inclination and mass-scaling priors (`N = 150` each) with 95% Wilson intervals:

| System & Orbital Solution | Nom. $\langle Y \rangle$ | Coplanar ($\Delta i=0^\circ$) Reg / Trans / Chao / Disr [%] | 3D Inclined Reg / Trans / Chao / Disr [%] |
|---|---:|---|---|
| **HD 45364** (3:2, Li et al. 2022 Dyn) | $1.962$ | $88.7 / 6.0 / 5.3 / 0.0$ | $67.3 / 18.0 / 14.7 / 0.0$ |
| **TOI-216** (2:1, Dawson et al. 2021) | $2.102$ (1k) | $49.3 / 50.7 / 0.0 / 0.0$ | $27.3 / 72.7 / 0.0 / 0.0$ |
| **HD 82943** (2:1, Baluev & Beaugé 2014 Table 1, Archive) | Disrupted ($500\,P_1$) | $3.3 / 13.3 / 24.7 / 58.7$ | $26.0 / 2.7 / 36.0 / 35.3$ |
| **HD 82943** (2:1, Baluev & Beaugé 2014 Table 2 ACR) | $1.996$ | $100.0 / 0.0 / 0.0 / 0.0$ | $25.3 / 6.0 / 34.0 / 34.7$ |
| **HD 200964** (4:3, Luhn et al. 2019 Kep, Archive) | Disrupted ($50\,P_1$) | $0.0 / 0.0 / 4.0 / 96.0$ | $0.0 / 0.0 / 28.7 / 71.3$ |
| **HD 200964** (4:3, Rosenthal et al. 2019 4:3 Dyn) | $1.998$ | $36.0 / 0.0 / 10.7 / 53.3$ | $2.0 / 0.0 / 32.0 / 66.0$ |

- **TOI-216 horizon convergence:** $\langle Y \rangle = 2.102$ (20k run) / $2.121$ (100k sampling cadence) converges monotonically to $2.003$ at $100{,}000\,P_1$ ($\text{slope} = -3.69 \times 10^{-8}\,P_1^{-1}$).
- **HD 200964:** nominally regular to $100{,}000\,P_1$ ($\langle Y \rangle = 2.000$), while Gaussian parameter draws yield `36.0%` coplanar regularity.
- **HD 45364:** remains `88.7%` regular coplanar, `92.0%` under Rayleigh $\sigma = 2^\circ$, and `78.0%` under $1/\sin i_{\text{sky}}$ mass scaling.

![Common-epoch Monte Carlo stability ensembles across inclination and mass priors](Results/figures/fig08_exoplanet_mc_stability.png)

![Extended nominal MEGNO evolution out to 100,000 inner orbital periods](Results/v2/figures/fig09_v2_nominal_horizons.png)

---

## Setup & Reproduction

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# Run automated physics & integrator test suite (13 tests)
PYTHONPATH=. pytest -v Code/tests/

# Full reproduction pipeline
./reproduce.sh
```

Generated PDFs and analysis outputs are written under `Results/` and `Results/v2/`; provenance is recorded in `Results/v2/provenance_v2.json`.
