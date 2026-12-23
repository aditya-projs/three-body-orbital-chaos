# Scientific Verification & Methods Audit (v2)

## 1. Verified Claims and Rationale

1. **Headline Comparison (Abstract, Sec. 6):** Nominal `IAS15+MEGNO` verdicts are reported side by side with Gaussian Monte Carlo ensembles across five inclination and mass-scaling priors. Baluev & Beaugé (2014) explicitly note their Table 1 fit as unstable; its rapid disruption is expected. Rosenthal et al.'s 4:3 solution for HD 200964 is nominally regular to `100,000 P₁` (`⟨Y⟩ = 2.000`) yet drops to `36.0%` coplanar regularity across Gaussian parameter draws because 1D marginalized uncertainties span the resonant phase/eccentricity relation.
2. **Lyapunov-Time Estimators (Sec. 5, Table 4):** Recomputed `t_L` at `25,000 T₁` using second-half MEGNO slopes (`λ_slope = 2b`, `t_L = 1/(2b)`) and REBOUND's variational MLE. For `P₂/P₁ = 1.95` and `2.15`, `t_L,slope = 4,704` and `3,385 T₁` (with `t_L,var = 7,947` and `3,554 T₁`) reconcile the finite-time `1/λ_FTLE` values (`1,315` and `896 T₁`), which are biased by the `4.05×10⁻⁴ T₁⁻¹` linear-shear floor.
3. **Hill Instability vs. Resonant Structure (Sec. 5, Table 2, Figs. 5 & 7):** Applying Gladman (1993) / Marchal & Bozis (1982) Hill stability and osculating orbit crossing (`q₂ ≤ Q₁`) shows that all macroscopic disruptions in E1 occur in the Hill-unstable or crossing regions (`0/627` and `0/394` disrupted inside Hill-stable, non-crossing subsets). The 3:2 island at `μ = 10⁻³` lies inside the formally Hill-unstable zone, demonstrating resonant protection, while `24.1%` of Hill-stable `μ = 10⁻³` systems remain chaotic.
4. **Figure 7 & Inclination Diagnostics:** Teal styling marks disrupted runs; initial angles and horizon are documented. The `Δi ≳ 20°–40°` chaos onset applies to the 3:2 panels (`0%` Hill-stable), whereas 2:1 panels remain mostly regular/transitional to `60°` (`0.0%` / `0.5%` disrupted; `57.1%` / `61.9%` regular in their 42-point Hill-stable corners).
5. **TOI-216 Horizon Convergence (Sec. 6, Table 6, Fig. 9):** Nominal integrations to `100,000 P₁` show the `1,000 P₁` value of `2.10` is a downward convergence transient (`2.102` at the 20k run; `2.121` at the 100k sampling cadence; converging monotonically to `2.003`, slope `-3.69×10⁻⁸ P₁⁻¹`).

---

## 2. Primary-Source Verification & Coordinate Audit

| Item | Verification | Finding / Discrepancy |
|---|---|---|
| **HD 45364 (`Li et al. 2022`, `arXiv:2209.00120`)** | **Verified** against arXiv HTML/Table 2 | Astrocentric (`M★ = 0.82 ± 0.05 M⊙`), planetary `ω`, `T_p` derived from `λ`; analytical `K₁,₂ = 7.23, 18.15 m/s` match Table 2 (`7.23, 18.15`). |
| **TOI-216 (`Dawson et al. 2021`, `arXiv:2102.06754`)** | **Verified** against arXiv HTML/PDF | Osculating astrocentric at `BJD 2458325.3279` (`M★ = 0.77 M⊙`). The NASA Archive lists linear ephemeris periods (`17.1607, 34.5255 d`) instead of Table 4 osculating periods (`17.0968, 34.5516 d`); printed Table 4 mislabels `i_c,sky = 89.84°` as `i_b,sky`. |
| **HD 82943 (`Baluev & Beaugé 2014`, `arXiv:1310.7101`)** | **Verified** against arXiv HTML | Jacobi elements at `JD 2453500` with `M★ = 1.13 M⊙`; NASA Archive `ps` lists `1.08 M⊙` alongside Table 1. Analytical `K₁,₂ = 65.27, 41.88 m/s` (Table 1) and `53.12, 41.27 m/s` (Table 2) match published values (`65.4, 41.91`) and (`53.18, 41.31`). |
| **HD 200964 (`Luhn et al. 2019`, `arXiv:1811.03043`)** | **Verified** against arXiv PDF | Keplerian fit with `M★ = 1.39 M⊙` (Table 2), reproducing Johnson+11 Table 3 (`K₁,₂ = 30.93, 21.53` vs. `30.9, 21.5 m/s`). Johnson+11 used `1.44 M⊙`; Luhn+19 quotes stellar-reflex `ω★` (internal 3-body dynamics invariant to a `+180°` global shift). |
| **HD 200964 (`Rosenthal et al. 2019`, `arXiv:1908.04789`)** | **Verified** against arXiv HTML/PDF | Astrocentric at `JD 2453213.895` with `M★ = 1.45 M⊙` (Table 1). |
| **Monte Carlo Parameter Ensembles** | **Gaussian uncertainty propagation** | Primary tables provide marginalized quantiles; the ensembles sample each published 1D uncertainty as an independent Gaussian draw across five inclination and mass-scaling priors. |
| **Multi-planet RV `K` Verification** | **Verified via internal `IAS15` + analytical check** | Dawson+21 Table 4 and Rosenthal+19 Table 6 summarize orbit fits rather than per-planet `K`; short `IAS15` integrations reproduce period ratios and analytical `K` internally (`5.61, 41.59 m/s` and `32.68, 19.01 m/s`). |

---

## 3. Model Scope & Extensions

1. **Joint Posterior Covariances:** Future work can sample full RV/TTV posterior covariances with `REBOUND + emcee`; the present 1D Gaussian draws already expose the sensitivity of narrow resonant islands (notably HD 200964 4:3, `53.3%` coplanar disruption).
2. **Horizon Coverage:** Nominal integrations reach `10⁵ P₁`, while ensembles run to `1,000 P₁`; the horizon extension table tracks slow secular convergence across the transitional boundary.
3. **System Architecture Context:** HD 82943 and HD 200964 have proposed multi-companion/stellar-mass solutions in the literature; these provide structural context for extending the two-planet resonant models.
4. **Dynamical Approximations:** Point-mass Newtonian gravity is used; 1PN apsidal precession (`~10⁻⁶–10⁻⁷ rad/orbit`), finite radii, tides, and outer companions are subdominant on the audited `10³–10⁵ P₁` timescales.
