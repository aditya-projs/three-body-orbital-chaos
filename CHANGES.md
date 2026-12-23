# Manuscript & Analysis Changelog (v1 -> v2)

All edits are preserved non-destructively: original v1 files remain untouched, and revised v2 manuscript, scripts, data, figures, and tables reside in `Notes/manuscript_v2.tex`, `Code/v2/`, `Data/v2/`, and `Results/v2/`.

---

## 1. Abstract & Headline Claim (Task 1)
- **Old text:** *"we execute 1,806 `IAS15+MEGNO` integrations and show that archived unconstrained or Keplerian fits can invert stability verdicts relative to dynamically consistent resonant solutions."*
- **New text:** *"we report nominal `IAS15+MEGNO` verdicts side by side with **independent-parameter** Monte Carlo ensembles (4,056 total runs across five inclination and mass-scaling priors). Archived default fits can be dynamically inconsistent..."* — explicitly distinguishing robust systems (`TOI-216`, `HD 45364`), expected instability of `BB14 Table 1`, and `HD 200964` sensitivity to independent Gaussian draws (`36.0%` coplanar regular vs. `100,000 P_1` nominal regularity).
- **Reason:** Prevents overclaiming "inverted verdicts"; presents nominal and ensemble verdicts side by side and labels independent-parameter assumptions plainly.

## 2. Introduction — Novelty & Scope (Task 7)
- **Old text:** No explicit separation of reproduced benchmarks vs. original contributions.
- **New text:** Added a dedicated **Novelty and Scope** paragraph distinguishing reproduced dynamical benchmarks (figure-eight choreography, Pythagorean problem, Hill/resonance boundaries) from original contributions (symmetric 500–25,000 T₁ FTLE vs. MEGNO test, Gladman Hill-subset separation, and common-epoch nominal + multi-prior MC audits).
- **Reason:** Establishes transparent scientific attribution.

## 3. Section 4.2 & Figure 3 Caption (Task 7)
- **Old text:** *"matching Simó (2002), Galán et al. (2002), and Roberts (2007)"*; Figure 3 caption: *"across $\Delta m_3/m = 10^{-5}$--$10^{-4}$"*.
- **New text:** Quantitatively distinguishes Roberts (2007) analytic linear stability at $\Delta m = 0$ and Simó (2002) / Galán et al. (2002) periodic-family continuation ($|\Delta m/m| \lesssim 10^{-5}$) from our fixed-IC perturbation test ($\langle Y(60T)\rangle \le 2.00$ up to $10^{-5}$, transitional $2.31$ at $10^{-4}$, rapid $60\,T$ chaos at $\ge 10^{-3}$). Figure 3 caption updated to match the full plotted range $\Delta m_3/m \in [10^{-6}, 5\times 10^{-2}]$.
- **Reason:** Quantitative accuracy and exact alignment between figure axes and caption.

## 4. Section 5 — Lyapunov-Time Reconciliation & Units (Task 2)
- **Old text:** Quoted `$t_L \sim 3{,}500\text{--}8{,}000\,T_1$` next to `$\lambda_{\text{FTLE}} = 7.60\times 10^{-4}, 1.12\times 10^{-3}\,T_1^{-1}$` without stating which estimator produced $t_L$.
- **New text:** Added Table 4 (`table_v2_lyapunov_reconciliation.csv`) comparing $t_{L,\text{slope}} = 1/(2b)$ from second-half MEGNO OLS fits (`4,704` and `3,385 T_1`), $t_{L,\text{var}} = 1/\lambda_{\text{var}}$ (`7,947` and `3,554 T_1`), and $1/\lambda_{\text{FTLE}}$ (`1,315` and `896 T_1`), explaining why naive $1/\lambda_{\text{FTLE}}$ underestimates $t_L$ near the $4.05\times 10^{-4}\,T_1^{-1}$ finite-time linear-shear floor.
- **Reason:** Eliminates the factor-of-4 discrepancy between stated $t_L$ and $1/\lambda_{\text{FTLE}}$.

## 5. Section 5 — Hill/Crossing Separation & Reproducible Figure 7 (Tasks 3 & 4)
- **Old text:** Attributed Figure 5 structure broadly to "resonant sculpting"; Figure 7 used `log10<Y>=2.0` sentinel, omitted $e_1=0.05$ and angle conventions, lacked Hill/crossing overlays, and stated *"$\Delta i \gtrsim 25^\circ\text{--}40^\circ$ triggers widespread chaos"* without separating 3:2 from 2:1.
- **New text:** Added Table 2 (`table_v2_hill_subset_summary.csv`) reporting whole-grid vs. Gladman (1993) Hill-stable, non-crossing subsets with 95% Wilson CIs (`0/627` and `0/394` disrupted inside Hill-stable subsets; `24.1%` chaotic surviving at $\mu=10^{-3}$); used distinct teal styling for disrupted runs in `fig05_v2` and `fig07_v2`; documented full E3 setup in caption/text; qualified $\Delta i$ chaos onset as holding **only in the 3:2 panels** (whereas 2:1 stays mostly regular/transitional to $60^\circ$); reported both regular (`21.8%` vs `10.8%`) and disrupted (`36.0%` vs `38.3%`) fractions for 3:2.
- **Reason:** Separates Hill/orbit-crossing instability from genuine phase-resonant protection and makes Figure 7 fully reproducible.

## 6. Section 5 & 6 — Exact Run Counts & Horizon Extensions (Tasks 5, 6, 7)
- **Old text:** Stated "3,535 runs" without itemization; omitted primary-paper parameter discrepancies and RV $K$ verification; tested only coplanar and $\mathcal{U}(0, 20^\circ)$ priors; reported percentages without Wilson CIs (`0.0%`); stopped nominal runs at $1{,}000\,P_1$ (leaving TOI-216 at `2.102`).
- **New text:** Itemized `1,890 + 45 + 1,600 = 3,535` configs; listed coordinate/stellar-mass/typo discrepancies from opened primary papers (`BB14` $1.13$ vs $1.08\,M_\odot$, `Dawson+21` Table 4 `i_b,sky` typo & osculating vs linear periods, `Luhn+19` $1.39$ vs $1.45\,M_\odot$); verified period ratios and analytical $K$ via `pytest`; added Table 5 comparing 5 priors (including Rayleigh $\sigma=2^\circ$, isotropic $\sin\Delta i$, and $1/\sin i_{\text{sky}}$ mass scaling) with 95% Wilson CIs (`0/150` reported with `2.5%` upper bound); added Table 6 & Figure 9 extending surviving nominal runs to $20{,}000$ and $100{,}000\,P_1$ with second-half slope fits; explicitly labeled $500\,P_1$ and $50\,P_1$ as times of disruption within the $1{,}000\,P_1$ nominal baseline.
- **Reason:** Full statistical rigor, coordinate fidelity, and resolution of TOI-216's finite-time convergence transient.

## 7. Availability & Reproduction Package (Task 7)
- **Old text:** Local Git reference only.
- **New text:** Prepared `reproduce.sh`, `requirements.txt`, MIT `LICENSE`, and `Results/v2/provenance_v2.json` locally; cited private GitHub repo `aditya-projs/three-body-orbital-chaos` without publishing v2 additions until user review.
