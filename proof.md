# PC-009011 Technical Audit, Patch Verification, and Birth-Spin Distinguishability Analysis

Problem: **`PC-009011`** (`PC-009011`) — *Spin distribution of merging primordial black holes*
Summary posed: *"What spin distribution should merging primordial black holes show in gravitational-wave data, and can it reveal whether they were born spinning?"*
Source page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-9011

---

## 1. Formula-by-Formula Audit of `solve.cpp`

We audited every physical equation and numerical line of `data/solve.cpp.gz` against published expressions and independent differential checks (reproduced in `verify.py`):

| Component | Source formula | Audit status | Numerical verification |
|---|---|---|---|
| Kerr prograde ISCO $r_{\rm ISCO}(a)$, $E_{\rm ISCO}(a)$, $L_{\rm ISCO}(a)$ | Bardeen (1970) | **BUG (NaN near $a=0$)** | Exact algebraically, but `sqrt((3-z1)*(3+z1+2*z2))` hits negative radicand from IEEE-754 `cbrt` rounding for $|a| \lesssim 1.5\times 10^{-8}$. Fixed with `std::max(0.0, ...)`. |
| Thin-disk spin-up ODE $d\chi/d\ln M = L_{\rm ISCO}/E_{\rm ISCO} - 2\chi$, cap $0.998$ | Bardeen (1970), Thorne (1974) | **PASS** | RK4 vs exact analytic $\sqrt{2/3}(M_0/M)(4-\sqrt{18(M_0/M)^2-2})$: `max_err = 6.082e-10`; `dt/2` convergence `5.706e-10` ($\chi_0=0$), `1.420e-9` ($\chi_0 \in [0.1,0.99]$); $d\chi/d\ln M(0) = \sqrt{27/2}$. |
| Remnant final spin $\mathbf{a}_f$ | Barausse & Rezzolla (2009), `arXiv:0904.2577` | **PASS** | Parameters $s_4=-0.1229, s_5=0.4537, t_0=-2.8904, t_2=-3.5171, t_3=2.5763$ verified algebraically against the aligned limit ($-2\nu\tilde{a} + 2\nu\tilde{a}$ cancels). $q=1$ nonspinning: $\chi_f = 0.68646$; $q=1$ aligned $\chi=0.9$: $\chi_f = 0.93675$; $q=0.5$ nonspinning: $\chi_f = 0.62439$. |
| Remnant radiated energy $E_{\rm rad}/M$ | Barausse, Morozova & Rezzolla (2012), `arXiv:1206.3803` | **BUG (NaN near $\tilde{a}=0$)** | $p_0=0.04827, p_1=0.01707$ and $\tilde{a}=(a_1^\parallel + q^2 a_2^\parallel)/(1+q)^2$ verified ($q=1$ nonspinning $E_{\rm rad}=0.04827$; aligned $\chi=0.9$: $0.09282$; $q=10^{-6}$ test particle matches $1-\sqrt{8/9}$). Same unguarded `sqrt((3-z1)*...)` NaN bug fixed. |
| Recoil velocity $v_k$ | Campanelli et al. (2007), `gr-qc/0701164`; Lousto & Zlochower (2011), `1108.2009` | **PASS** | $A=1.2\times 10^4, B=-0.93, H=6.9\times 10^3, \xi=145^\circ$, $(V_{11},V_A,V_B,V_C)=(3677.76,2481.21,1792.45,1506.52)\,\mathrm{km\,s^{-1}}$; $\tilde{S}=2(\chi_{1z}+q^2\chi_{2z})/(1+q)^2$. Superkick ($q=1,\chi=0.9$ in-plane antiparallel): $v_{\max} = 3309.98\,\mathrm{km\,s^{-1}}$; $q=0.5$ nonspinning: $156.71\,\mathrm{km\,s^{-1}}$. (Note: Campanelli+07 constant-$\xi$ approximation gives $388.12\,\mathrm{km\,s^{-1}}$ for $q=1$ anti-aligned $\chi=0.9$.) |
| Effective precession spin $\chi_p$ | Schmidt, Ohme & Hannam (2015), PRD **91**, 024043 | **PASS** | $\max(\chi_{1\perp}, \frac{(4q+3)q}{4+3q}\chi_{2\perp})$ for $q=m_2/m_1 \le 1$. Bounded in $[0, 0.998]$. |
| Early-binary merger-rate mass weight | Raidal et al. (2019), `arXiv:1812.01930` | **PASS** | Exact algebraic identity $\eta^{-34/37} M^{-32/37} \psi(m_1)\psi(m_2) = (m_1+m_2)^{36/37}(m_1 m_2)^{3/37} \frac{\psi(m_1)}{m_1}\frac{\psi(m_2)}{m_2}$ verified to relative error `8.976e-16`; number-weighted lognormal shift $\mu \to \mu - \sigma^2$ exact. |
| Early-binary tail rejection cap `wref` | Rejection sampler at $m_1=m_2=200\,M_\odot$ | **MINOR BIAS (fixed)** | At $\sigma_m=0.8$, $200\,M_\odot$ is $4.04\sigma$ above the median; $P(w_r > w_{\rm ref}) \approx 4\times 10^{-7}$ (detection-weighted loss $\approx 7.2\times 10^{-4}$). Fixed in `solve_fixed.cpp` using exact importance weight $w_r/w_{\rm ref}$ whenever $w_r > w_{\rm ref}$ (`18` events caught). |
| `neff_events` | Output JSON field | **BUG (fixed)** | `solve.cpp` printed unweighted `A.n[0]` for both `unweighted` and `detection_weighted`. Fixed to report true Kish $N_{\rm eff} = (\sum w)^2/\sum w^2$. |
| `KL_chieff_vs_nonspin` | `eps = 0.5` Jeffreys smoothing | **STATISTICAL ARTIFACT** | Baseline is `maxwell_0.01` (not exact $\chi=0$). When baseline bins are empty (`facc=0`), `eps=0.5` makes KL grow as $\ln N$, yielding unphysical `N_events_3sigma < 1`. Fixed via bounded `JSD_chieff_vs_m001` in `solve_fixed.cpp` and Gaussian-noise-convolved KL in `verify.py`. |
| Accretion & cluster pairing | Parametric toy prescriptions | **MODEL ASSUMPTION** | Independent component accretion $\Delta\ln M = \min(2, f_{\rm acc}(m/30\,M_\odot)^1)$ with disk alignment for $\Delta\ln M > 0.05$ (does not include De Luca+2020 binary circumbinary $q\to 1$ boost, $z_{\rm cut}$, or $f_{\rm PBH}$). Cluster pairing uses $w \propto m^4$, $n_{\rm merge}=0.3N$, isotropic tilts at every pairing. |

---

## 2. Root-Cause Proof of the `wave5` NaN Failures

In `solve.cpp`, lines 23 and 69 compute $\sqrt{(3-z_1)(3+z_1+2z_2)}$ where
$$z_1 = 1 + (1-a^2)^{1/3}\bigl[(1+a)^{1/3} + (1-a)^{1/3}\bigr].$$
Mathematically $z_1 \le 3$ for all $|a| \le 1$ by concavity of $x^{1/3}$. In IEEE-754 double precision (`g++ -O3`, `std::cbrt`), testing $a \in [10^{-12}, 10^{-6}]$ yields `3,540 / 1,000,000` `NaN`s, beginning at $a = 1.6\times 10^{-11}$ where $z_1 - 3 = +4.440892098500626\times 10^{-16}$. Across random $|a| \in [0, 10^{-2}]$, the failure rate is $\approx 5\times 10^{-7}$ (max offending $|a| = 1.476\times 10^{-8}$).

In `early_binary`, the 3D Maxwell birth-spin density scales as $\chi^2$, giving negligible probability near $0$; hence **192/192** `early_binary` configs in `wave5` are NaN-free. In `cluster`, the signed effective spin $\tilde{a} = (\chi_{1z}+q^2\chi_{2z})/(1+q)^2$ has finite density at $\tilde{a}=0$, so over $10^9$–$2.5\times 10^{10}$ mergers per config it repeatedly triggers `R.m = NaN`, which then poisons `s_ace`, `s_ce`, `mchi_n[1][0]`, and `detection_weighted.n`. Exact `wave5` breakdown (`data/wave5_digest.json.gz`):

- `early_binary`: **192/192 clean**, `0` NaN.
- `cluster`: **99/192 fully clean**, **38/192 KL-only NaN** (poisoned via `maxwell_0.01` baseline), **55/192 direct NaN**.

Patched `data/solve_fixed.cpp.gz` adds `std::max(0.0, ...)` before `std::sqrt` in both `r_isco()` and `merge_fit()`, passes a `100,001`-point regression test for $a \in [0, 10^{-7}]$, passes a `10^6`-trial C++ random fuzz (`0` bad) and a `20,000`-trial Python verifier fuzz (`0` bad), and achieves **`nan_bad = 0`** across all **16 tasks / 192 configs** (`3,910,993` accepted early binaries + `31,853,385` cluster mergers) with bit-identical determinism verified between `OMP_NUM_THREADS=4` and `OMP_NUM_THREADS=8`.

---

## 3. Cross-Check Against the 16-Shard `wave5` Archive & Heavy-Tail Collapse

Comparing `data/fixed_0..15.json.gz` with `data/wave5_digest.json.gz`:

- Unweighted `early_binary` (all 192 configs): `max |Δmean_chieff| = 0.00752`, `max |Δmean_abs_chieff| = 0.00552`, `max |Δfrac(chi_eff > 0.1)| = 0.00707`.
- Unweighted `cluster` (all 137 non-direct-NaN configs): `max |Δmean_chieff| = 0.00432`, `max |Δfrac(chi_eff > 0.1)| = 0.03659`.
- **Detection-weighting (`M_tot^2.2`) collapse at $\sigma_m = 0.8$:** With true Kish $N_{\rm eff}$, `fixed_9` (`sigma_m=0.8, facc=0.3, maxwell_0.05`, `early_binary`) yields $N_{\rm eff} = 2.36$ out of `9,291` events (`min_neff_ratio_eb_dw = 2.54e-4`), and `fixed_4` (`cluster`) yields `min_neff_ratio_cl_dw = 2.79e-4`. In `wave5` `results_10.json` (`vesc=100, facc=0.3, sigma_m=0.8, maxwell_0.2`), **`99.447%`** (`3.608e15 / 3.628e15`) of the `detection_weighted` sum across `2.43e9` cluster mergers sits in the single overflow bin $M_{\rm tot} \ge 1000\,M_\odot$ with $\langle\chi_1\rangle = 0.059$, flipping `frac(chi1 > 0.5)` from `0.847` (unweighted) to `0.0099` (detection-weighted). This demonstrates that un-truncated `M_tot^2.2` weighting is invalid for wide lognormal/runaway PBH populations without a realistic GW detector-horizon mass cutoff.

---

## 4. Convergent GW-Noise-Convolved Birth-Spin Distinguishability ($N_{3\sigma}$)

To replace the diverging `eps = 0.5` raw KL metric, `verify.py` convolves `hist_chieff` with a Gaussian measurement kernel of width $\sigma_{\rm meas} \in \{0.02, 0.05, 0.10\}$ and computes the Sanov $3\sigma$ threshold $N_{3\sigma} = 4.5 / D_{\rm KL}(P_{\rm spin} * G_\sigma \| P_{\rm m0.01} * G_\sigma)$ (high-precision `wave5` histograms for `early_binary`, NaN-free `fixed` histograms for `cluster` at $v_{\rm esc}=300\,\mathrm{km\,s^{-1}}$, all at $\sigma_m = 0.4$):

| Channel / regime | Spin model vs `maxwell_0.01` | $N_{3\sigma}$ ($\sigma_{\rm meas}=0.02$) | $N_{3\sigma}$ ($\sigma_{\rm meas}=0.05$) | $N_{3\sigma}$ ($\sigma_{\rm meas}=0.10$) |
|---|---|---:|---:|---:|
| Early binary, `facc=0` | `maxwell_0.05` | 6.8 | 99.3 | 1232.5 |
| Early binary, `facc=0` | `maxwell_0.1` | 1.1 | 9.7 | 87.5 |
| Early binary, `facc=0` | `uniform_0_1` | 0.1 | 0.5 | 2.3 |
| Early binary, `facc=0.1` | `maxwell_0.05` | 34.2 | 56.1 | 124.9 |
| Early binary, `facc=0.1` | `maxwell_0.1` | 6.8 | 11.1 | 23.5 |
| Early binary, `facc=0.3` | `maxwell_0.05` | 60.5 | 75.2 | 123.1 |
| Early binary, `facc=0.3` | `maxwell_0.1` | 13.5 | 16.1 | 25.3 |
| Early binary, `facc=1.0` | `maxwell_0.05` | 509.0 | 665.3 | 1240.9 |
| Early binary, `facc=1.0` | `maxwell_0.1` | 100.5 | 135.2 | 260.7 |
| Early binary, `facc=1.0` | `uniform_0_1` | 11.4 | 18.6 | 40.9 |
| Cluster ($v_{\rm esc}=300$), `facc=0` | `maxwell_0.05` | 156.7 | 1883.3 | 35386.4 |
| Cluster ($v_{\rm esc}=300$), `facc=0` | `maxwell_0.1` | 51.3 | 225.4 | 2287.4 |
| Cluster ($v_{\rm esc}=300$), `facc=0` | `uniform_0_1` | 20.2 | 31.6 | 61.6 |
| Cluster ($v_{\rm esc}=300$), `facc=1.0` | `maxwell_0.05` | 3009.4 | 5247.6 | 7688.6 |
| Cluster ($v_{\rm esc}=300$), `facc=1.0` | `maxwell_0.1` | 5231.1 | 8255.9 | 13793.6 |
| Cluster ($v_{\rm esc}=300$), `facc=1.0` | `uniform_0_1` | 286.8 | 356.3 | 584.8 |

*(Note: for `cluster` at `facc=1.0, vesc=300`, `fixed_15` has 64 clusters per config, so the exact `N_3sigma` values carry finite-cluster-sample variance; the qualitative order-of-magnitude erasure $N_{3\sigma} \sim 10^3$–$10^4$ is robust.)*

Physical mechanism for the non-monotonicity of `maxwell_0.05` at $\sigma_{\rm meas}=0.10$ (`1232.5 -> 124.9 -> 123.1 -> 1240.9`): at `facc=0`, distinguishing two zero-mean distributions relies on variance broadening (scaling as $\sigma_{\rm meas}^4$); at `facc=0.1`–`0.3`, Bardeen spin-up converts a small birth-spin offset into a mean shift ($\Delta\langle\chi_{\rm eff}\rangle \approx 0.039$ at `facc=0.3`), which scales more favorably as $\sigma_{\rm meas}^2$; at `facc=1.0`, saturation near the Thorne limit compresses both distributions together, again erasing birth-spin memory.

---

## 5. Literature Context & Honest Comparison

- **Birth spin & accretion theory:** De Luca et al. (2019, `arXiv:1903.01179`) show from peak theory that PBHs born from radiation-era collapse typically have percent-level dimensionless spins ($a_s \sim \sigma_\delta\sqrt{1-\gamma^2}/(2\pi) \lesssim 0.01$), corresponding closely to our `maxwell_0.01` baseline. De Luca et al. (2020, `arXiv:2003.02778`, `arXiv:2005.05641`) and Franciolini et al. (2022, `arXiv:2105.03349`) compute cosmological Bondi-Hoyle accretion with mass-spin correlations and $f_{\rm PBH}$ constraints against LIGO/Virgo catalogs. Our `facc = 0.1` `early_binary` run reproduces the same qualitative positive mass-spin correlation (at $\sigma_m=0.8$, `mean_chi1_vs_logMtot` rises from `0.026` to `0.998` across $1$–$1000\,M_\odot$), while our parametric model isolates the roles of birth spin, effective accretion, and hierarchical cluster retention across 192 configurations.
- **Comparison to GWTC-4.0 (`arXiv:2508.18083`, building on GWTC-3 `arXiv:2111.03634`):** LVK reports that **24%–42%** of merging binaries in GWTC-4.0 have negative effective inspiral spins ($\chi_{\rm eff} < 0$), with skewness favoring $\epsilon < 0$ at **99.3% credibility**. In this model:
  - Strongly accreting early binaries (`facc >= 0.3`) yield `frac(chi_eff < -0.05) = 0.0000` (`sigma_m=0.4`) and $\langle\chi_{\rm eff}\rangle \ge 0.47$, incompatible with the bulk of GWTC-4.0.
  - Non-accreting near-zero birth-spin PBHs (`maxwell_0.01`, `facc=0`) yield `frac(chi_eff < -0.05) = 0.0000` (`early_binary`) and `0.0072` (`vesc=10` clusters), too narrow to explain GWTC-4.0 alone.
  - High-`vesc` or accreting dynamical clusters yield `frac(chi_eff < -0.05) = 0.20`–`0.45`, matching the negative-tail fraction, but remain symmetric around zero rather than skewed.
- **What this does *not* claim:** It does not include redshift-dependent Bondi-Hoyle accretion ($z_{\rm cut}$, $f_{\rm PBH}$), circumbinary secondary-boosted accretion ($q\to 1$), GW detector selection functions replacing $M_{\rm tot}^{2.2}$, eccentric/precession waveform systematics, or mixed astrophysical+PBH hierarchical Bayesian inference on GWTC-4.0 event posteriors.

---

## 6. Verified References

1. J. M. Bardeen, *Kerr Metric Black Holes*, Nature **226**, 64–65 (1970). https://doi.org/10.1038/226064a0
2. K. S. Thorne, *Disk-accretion onto a black hole. II. Evolution of the hole*, ApJ **191**, 507–519 (1974). https://doi.org/10.1086/152991
3. E. Barausse & L. Rezzolla, *Predicting the direction of the final spin from the coalescence of two black holes*, ApJ Letters (2009). https://arxiv.org/abs/0904.2577
4. E. Barausse, V. Morozova & L. Rezzolla, *On the mass radiated by coalescing black-hole binaries*, ApJ (2012). https://arxiv.org/abs/1206.3803
5. M. Campanelli, C. O. Lousto, Y. Zlochower & D. Merritt, *Large Merger Recoils and Spin Flips From Generic Black-Hole Binaries* (2007). https://arxiv.org/abs/gr-qc/0701164
6. C. O. Lousto & Y. Zlochower, *Hangup Kicks: Still Larger Recoils by Partial Spin/Orbit Alignment of Black-Hole Binaries*, Phys. Rev. Lett. **107**, 231102 (2011). https://arxiv.org/abs/1108.2009
7. P. Schmidt, F. Ohme & M. Hannam, *Towards models of gravitational waveforms from generic binaries II: Modelling precession effects with a single effective precession parameter*, Phys. Rev. D **91**, 024043 (2015).
8. M. Raidal, C. Spethmann, V. Vaskonen & H. Veermäe, *Formation and Evolution of Primordial Black Hole Binaries in the Early Universe*, JCAP **02** (2019) 018. https://arxiv.org/abs/1812.01930
9. V. De Luca, V. Desjacques, G. Franciolini, A. Malhotra & A. Riotto, *The Initial Spin Probability Distribution of Primordial Black Holes* (2019). https://arxiv.org/abs/1903.01179
10. V. De Luca, G. Franciolini, P. Pani & A. Riotto, *The Evolution of Primordial Black Holes and their Final Observable Spins*, JCAP **04** (2020) 052. https://arxiv.org/abs/2003.02778
11. V. De Luca, G. Franciolini, P. Pani & A. Riotto, *Primordial Black Holes Confront LIGO/Virgo data: Current situation* (2020). https://arxiv.org/abs/2005.05641
12. G. Franciolini, V. Baibhav, V. De Luca et al., *Searching for a subpopulation of primordial black holes in LIGO/Virgo gravitational-wave data*, Phys. Rev. D (2022). https://arxiv.org/abs/2105.03349
13. LIGO Scientific, Virgo & KAGRA Collaborations, *The population of merging compact binaries inferred using gravitational waves through GWTC-3* (2021/2023). https://arxiv.org/abs/2111.03634
14. LIGO Scientific, Virgo & KAGRA Collaborations, *GWTC-4.0: Population Properties of Merging Compact Binaries* (2025). https://arxiv.org/abs/2508.18083
