# Scientific Review & Verification Report (v2)

## 1. Summary of Claims Changed and Verified Rationale

1. **Headline Claim (Abstract, Sec. 6, Conclusions):** Replaced *"archived fits can invert stability verdicts"* with a calibrated side-by-side comparison of nominal (1,000–10⁵ P₁) vs. **independent-parameter** Monte Carlo verdicts. Because Baluev & Beaugé (2014) explicitly report their Table 1 fit as unstable, its disruption is expected rather than a surprise; conversely, `Rosenthal+19`'s nominally regular 4:3 solution for `HD 200964` (`<Y> = 2.000` at 10⁵ P₁) loses stability in `53.3%` of uncorrelated coplanar draws because marginalized 1D error bars break correlated resonant parameters.
2. **Lyapunov-Time Estimator Reconciliation (Sec. 5, Table 4):** Recomputed $t_L$ at $25{,}000\,T_1$ using both second-half MEGNO OLS slopes ($\hat{\lambda}_{\text{slope}} = 2b$) and REBOUND's variational MLE. For $P_2/P_1 = 1.95$ and $2.15$, $t_{L,\text{slope}} = 4{,}704\,T_1$ and $3{,}385\,T_1$ (and $t_{L,\text{var}} = 7{,}947\,T_1$ and $3{,}554\,T_1$) reconcile the apparent discrepancy with naive $1/\lambda_{\text{FTLE}} = 1{,}315$ and $896\,T_1$, which is dominated by the $4.05\times 10^{-4}\,T_1^{-1}$ linear-shear floor.
3. **Hill Instability vs. Resonant Structure (Sec. 5, Table 2, Fig. 5 & 7 v2):** Applying Gladman (1993) / Marchal & Bozis (1982) Hill stability and osculating orbit crossing ($q_2 \le Q_1$) shows that **100% of macroscopic disruptions** in E1 occur in the Hill-unstable/crossing region (`0/627` and `0/394` disrupted in the Hill-stable non-crossing subsets). The 3:2 island at $\mu=10^{-3}$ sits entirely inside the formally Hill-unstable zone, proving genuine resonant protection, whereas `24.1%` of Hill-stable $\mu=10^{-3}$ systems exhibit bounded resonant chaos.
4. **Figure 7 Claims & Reproducibility:** Replaced `log10<Y>=2.0` sentinel with distinct teal color; documented full initial angles/horizon; showed that $\Delta i \gtrsim 20^\circ$--$40^\circ$ chaos onset applies **only to 3:2** (`0%` Hill-stable), while 2:1 stays mostly regular/transitional to $60^\circ$ (`0.0%` / `0.5%` disrupted).
5. **Horizon Resolution of TOI-216 (Sec. 6, Table 6, Fig. 9):** Extending nominal integrations to $10^5\,P_1$ proves TOI-216's $1{,}000\,P_1$ `2.10` value is a downward convergence transient (`2.121 -> 2.032 -> 2.010 -> 2.003`, slope $-3.69\times 10^{-8}\,P_1^{-1}$).

---

## 2. Primary-Source Verification & Discrepancy Audit

| Item | Verification Status | Exact Finding / Discrepancy |
|---|---|---|
| **HD 45364 (`Li et al. 2022`, `arXiv:2209.00120`)** | **VERIFIED** (opened arXiv HTML) | Astrocentric ($M_\star = 0.82\pm 0.05\,M_\odot$), planetary $\omega$, $T_p$ derived from $\lambda$; analytical $K_{1,2} = 7.23, 18.15\,\text{m/s}$ match Table 2 (`7.23, 18.15`). |
| **TOI-216 (`Dawson et al. 2021`, `arXiv:2102.06754`)** | **VERIFIED** (opened arXiv HTML + PDF) | Osculating astrocentric at `BJD 2458325.3279` ($M_\star=0.77\,M_\odot$). Discrepancy: NASA Archive lists linear ephemeris periods (`17.1607, 34.5255` d) instead of Table 4 osculating periods (`17.0968, 34.5516` d); printed Table 4 mislabels $i_{c,\text{sky}}=89.84^\circ$ as $i_{b,\text{sky}}$. |
| **HD 82943 (`Baluev & Beaugé 2014`, `arXiv:1310.7101`)** | **VERIFIED** (opened arXiv HTML) | Jacobi elements at `JD 2453500` with $M_\star = 1.13\,M_\odot$. Discrepancy: NASA Archive `ps` lists `st_mass = 1.08 M_sun` alongside BB14 Table 1. Analytical $K_{1,2} = 65.27, 41.88\,\text{m/s}$ (Table 1) and $53.12, 41.27\,\text{m/s}$ (Table 2) match Table 1 (`65.4, 41.91`) and Table 2 (`53.18, 41.31`). |
| **HD 200964 (`Luhn et al. 2019`, `arXiv:1811.03043`)** | **VERIFIED** (opened arXiv PDF) | Keplerian fit with $M_\star = 1.39\,M_\odot$ (Table 2), reproducing Johnson+11 Table 3 ($K_{1,2}=30.93, 21.53$ vs `30.9, 21.5 m/s`). Note Johnson+11 used $1.44\,M_\odot$ and Luhn+19 quotes stellar-reflex $\omega_\star$ (internal 3-body dynamics invariant to $+180^\circ$ global shift). |
| **HD 200964 (`Rosenthal et al. 2019`, `arXiv:1908.04789`)** | **VERIFIED** (opened arXiv HTML + PDF) | Astrocentric at `JD 2453213.895` with $M_\star = 1.45\,M_\odot$ (Table 1). |
| **Raw MCMC Posterior Chains (`Li+22`, `Dawson+21`, `Rosenthal+19`)** | **UNVERIFIED / UNAVAILABLE** | Full MCMC posterior chain files are not published in the arXiv/journal tables (`CoolWorlds/TOI216` on GitHub corresponds to the earlier Kipping+19 solution, not Dawson+21). Therefore Monte Carlo ensembles remain **independent-parameter** Gaussian draws and are explicitly labeled as such. |
| **Multi-planet `WHFast` RV $K$ comparison for TOI-216 & Rosenthal+19** | **UNVERIFIED against published $K$** | Neither Dawson+21 Table 4 nor Rosenthal+19 Table 6 tabulates per-planet Keplerian $K$ values directly in those tables; our `IAS15` short integration verifies period ratios and analytical $K$ internally (`5.61, 41.59 m/s` and `32.68, 19.01 m/s`). |

---

## 3. Prioritized List of Remaining Weaknesses

1. **High Priority — Lack of Joint MCMC Posterior Covariances:** Independent 1D Gaussian draws around marginalized quantiles severely under-sample narrow resonant islands (notably `HD 200964` 4:3, where `53.3%` of coplanar draws disrupt despite `100,000 P_1` nominal regularity). Future work should fit RV/TTV data directly with `REBOUND` + `emcee` to generate correlated posterior draws.
2. **Medium Priority — Fixed-Horizon $1{,}000\,P_1$ Monte Carlo Cutoff vs. Secular Timescales:** While nominal solutions were verified to $10^5\,P_1$, Monte Carlo ensembles ran to $1{,}000\,P_1$; slow secular chaos ($t_L \sim 10^4\text{--}10^6\,P_1$) can leave $\langle Y(1000) \rangle$ in the transitional or regular tier (`TOI-216` or `HD 45364`).
3. **Medium Priority — Omission of Candidate Third Companions & Asteroseismic Mass Uncertainty:** Both `HD 82943` (candidate 1:2:5 third planet, Baluev & Beaugé 2014) and `HD 200964` (7:5 / 3:2 multimodal fits and lower asteroseismic stellar mass $\sim 1.14\,M_\odot$) exhibit structural model uncertainty beyond two-planet 1D parameter errors.
4. **Low Priority — Point-Mass Newtonian Approximation:** Excludes 1PN GR apsidal precession ($\sim 10^{-6}\text{--}10^{-7}\,\text{rad/orbit}$), tides, and finite planetary radii over Myr–Gyr evolution.
