# Analysis & Manuscript Update Summary (v2)

This update expands the project into a common-epoch stability audit of four resonant two-planet exoplanetary systems (HD 45364, TOI-216, HD 82943, and HD 200964) alongside reproducible integrator, choreography, close-encounter, and chaos-diagnostic validation. New scripts, figures, tables, and provenance files live under `Code/v2/`, `Data/v2/`, and `Results/v2/`.

## 1. Abstract & Headline Results
- Reports nominal `IAS15+MEGNO` verdicts side by side with 4,056-run Gaussian Monte Carlo ensembles across five inclination and mass-scaling priors.
- Distinguishes robust systems (TOI-216 and HD 45364), rapidly disrupting archive-default fits (HD 82943 Table 1 and HD 200964 Luhn+19), the regular aligned ACR solution for HD 82943 (`100.0%` coplanar), and the parameter-sensitive 4:3 solution for HD 200964 (`36.0%` coplanar regular).

## 2. Introduction & Scientific Scope
- Added a dedicated **Novelty and Scope** paragraph separating reproduced dynamical benchmarks (figure-eight choreography, Pythagorean problem, Hill/resonance boundaries) from original contributions (symmetric 500–25,000 T₁ FTLE vs. MEGNO convergence, Gladman Hill-subset separation, and common-epoch multi-prior stability audits).

## 3. Stage C & D Validation
- Quantitatively connects the figure-eight mass-perturbation boundary (`|Δm/m| ≲ 10⁻⁵` from Floquet continuation; analytic stability at `Δm = 0`) with our fixed-initial-condition runs (`⟨Y(60T)⟩ ≤ 2.00` up to `10⁻⁵`, transitional `2.31` at `10⁻⁴`, rapid `60T` chaos for `≥ 10⁻³`).
- Figure 3 caption matches the full plotted range `Δm₃/m ∈ [10⁻⁶, 5×10⁻²]`.

## 4. Stage E Hill Stability, Resonance Maps & Lyapunov Times
- Added **Table 2** (`table_v2_hill_subset_summary.csv`) reporting full-grid vs. Gladman (1993) Hill-stable, non-crossing subsets with 95% Wilson intervals (`0/627` and `0/394` disrupted inside Hill-stable subsets; `24.1%` chaotic surviving at `μ = 10⁻³`).
- Added **Table 4** (`table_v2_lyapunov_reconciliation.csv`) reconciling second-half MEGNO slope times `t_L,slope = 1/(2b)`, variational `t_L,var = 1/λ_var`, and `1/λ_FTLE`, showing that the finite-time shear floor (`4.05×10⁻⁴ T₁⁻¹`) biases naive `1/λ_FTLE` estimates for weak chaos.
- Figures 5 and 7 use teal styling for disrupted runs and overlay Gladman Hill-stability / orbit-crossing boundaries. The inclination-driven chaos onset (`Δi ≳ 20°–40°`) is restricted to the 3:2 panels; 2:1 panels remain largely regular/transitional to `Δi = 60°`.
- 3:2 apsidal-alignment comparison: anti-aligned apsides (`Δϖ = 180°`) double the regular fraction (`21.8%` vs. `10.8%`) with comparable disruption (`36.0%` vs. `38.3%`).

## 5. Stage F Exoplanet Ensembles & Horizons
- Documented primary-paper coordinate conventions and discrepancies (HD 45364 astrocentric; TOI-216 Table 4 osculating elements vs. archive linear ephemerides and `i_b,sky` typo; HD 82943 Jacobi elements and `1.13` vs. `1.08 M⊙`; HD 200964 `1.39` vs. `1.45 M⊙`).
- **Table 5** (`table_v2_mc_all_priors_wilson.csv`) compares five `N = 150` priors with 95% Wilson intervals: coplanar, uniform prograde (`Δi ≤ 20°`), Rayleigh (`σ = 2°`), isotropic prograde (`p(Δi) ∝ sin Δi`), and `1/sin i_sky` mass scaling.
- **Table 6** (`table_v2_task6_horizons.csv`) and Figure 9 extend surviving nominal runs to `20,000 P₁` and `100,000 P₁` with second-half slope fits:
  - TOI-216 converges monotonically from `2.102` (20k run) / `2.121` (100k sampling cadence) to `2.003` at `100,000 P₁` (`slope = -3.69×10⁻⁸ P₁⁻¹`).
  - HD 200964 (Rosenthal+19 4:3 dynamical) remains regular to `100,000 P₁` (`⟨Y⟩ = 2.000`), while its coplanar Monte Carlo ensemble is `36.0%` regular.
- Itemized the `1,890 + 45 + 1,600 = 3,535` two-planet grid configurations; 13/13 `pytest` tests pass.

## 6. Availability & Reproduction
- `reproduce.sh` runs symbolic verification, the full `pytest` suite, and all v1/v2 analysis stages.
- `requirements.txt`, MIT `LICENSE`, and `Results/v2/provenance_v2.json` document the environment and package versions.
- `Code/build_manuscript_pdf.py` renders `Notes/manuscript_v2.tex` directly to `Results/manuscript.pdf` with embedded figures and clickable repository links pinned to the current pushed commit.
