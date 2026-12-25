# PC-009011 Technical Audit, Patch Verification, and Birth-Spin Distinguishability Analysis

Problem: **`PC-009011`** (`PC-009011`) — *Spin distribution of merging primordial black holes*
Summary posed: *"What spin distribution should merging primordial black holes show in gravitational-wave data, and can it reveal whether they were born spinning?"*
Source page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-9011

---

## 1. Formula-by-Formula Audit of `solve.cpp`

We audited every physical equation and numerical line of `data/solve.cpp.gz` against published expressions and independent differential checks (reproduced in `verify.py`):

| Component | Source formula | Audit status | Numerical verification |
|---|---|---|---|
| Kerr prograde ISCO $r_{\rm ISCO}(a)$, $E_{\rm ISCO}(a)$, $L_{\rm ISCO}(a)$ | Bardeen (1970) | **BUG (NaN near $a=0$)** | Exact algebraically, but `sqrt((3-z1)*(3+z1+2*z2))` hits negative radicand from IEEE-754 `cbrt` rounding for $|a| \lesssim 1.5\times 10^{-8}$. Fixed with `std::max(0.0, ...)` in both `solve_fixed.cpp` and `solve_rev1.cpp`. |
| Thin-disk spin-up ODE $d\chi/d\ln M = L_{\rm ISCO}/E_{\rm ISCO} - 2\chi$, cap $0.998$ | Bardeen (1970), Thorne (1974) | **PASS** | RK4 vs exact analytic $\sqrt{2/3}(M_0/M)(4-\sqrt{18(M_0/M)^2-2})$: `max_err = 6.082e-10`; `dt/2` convergence `5.706e-10` ($\chi_0=0$); exact general-$\chi_0$ Bardeen integral $M\sqrt{r_{\rm ISCO}(a)}=\mathrm{const}$ (`solve_rev1.cpp`) agrees with RK4 to `1.512e-9` across $\chi_0 \in \{0, [10^{-4}, 0.99]\}, \Delta\ln M \in [0, 2.0]$. |
| Remnant final spin $\mathbf{a}_f$ | Barausse & Rezzolla (2009), `arXiv:0904.2577` | **PASS** | Parameters $s_4=-0.1229, s_5=0.4537, t_0=-2.8904, t_2=-3.5171, t_3=2.5763$ verified algebraically against the aligned limit ($-2\nu\tilde{a} + 2\nu\tilde{a}$ cancels). $q=1$ nonspinning: $\chi_f = 0.68646$; $q=1$ aligned $\chi=0.9$: $\chi_f = 0.93675$; $q=0.5$ nonspinning: $\chi_f = 0.62439$. |
| Remnant radiated energy $E_{\rm rad}/M$ | Barausse, Morozova & Rezzolla (2012), `arXiv:1206.3803` | **BUG (NaN near $\tilde{a}=0$)** | $p_0=0.04827, p_1=0.01707$ and $\tilde{a}=(a_1^\parallel + q^2 a_2^\parallel)/(1+q)^2$ verified ($q=1$ nonspinning $E_{\rm rad}=0.04827$; aligned $\chi=0.9$: $0.09282$; $q=10^{-6}$ test particle matches $1-\sqrt{8/9}$). Same unguarded `sqrt((3-z1)*...)` NaN bug fixed. |
| Recoil velocity $v_k$ | Campanelli et al. (2007), `gr-qc/0701164`; Lousto & Zlochower (2011), `1108.2009` | **PASS** | $A=1.2\times 10^4, B=-0.93, H=6.9\times 10^3, \xi=145^\circ$, $(V_{11},V_A,V_B,V_C)=(3677.76,2481.21,1792.45,1506.52)\,\mathrm{km\,s^{-1}}$; $\tilde{S}=2(\chi_{1z}+q^2\chi_{2z})/(1+q)^2$. Superkick ($q=1,\chi=0.9$ in-plane antiparallel): $v_{\max} = 3309.98\,\mathrm{km\,s^{-1}}$; $q=0.5$ nonspinning: $156.71\,\mathrm{km\,s^{-1}}$. |
| Effective precession spin $\chi_p$ | Schmidt, Ohme & Hannam (2015), PRD **91**, 024043 | **PASS** | $\max(\chi_{1\perp}, \frac{(4q+3)q}{4+3q}\chi_{2\perp})$ for $q=m_2/m_1 \le 1$. Bounded in $[0, 0.998]$. |
| Early-binary merger-rate mass weight | Raidal et al. (2019), `arXiv:1812.01930` | **PASS** | Exact algebraic identity $\eta^{-34/37} M^{-32/37} \psi(m_1)\psi(m_2) = (m_1+m_2)^{36/37}(m_1 m_2)^{3/37} \frac{\psi(m_1)}{m_1}\frac{\psi(m_2)}{m_2}$ verified to relative error `8.976e-16`; number-weighted lognormal shift $\mu \to \mu - \sigma^2$ exact. |
| Early-binary tail rejection cap `wref` | Rejection sampler at $m_1=m_2=200\,M_\odot$ | **MINOR BIAS (fixed)** | Fixed with exact importance weight $w_r/w_{\rm ref}$ whenever $w_r > w_{\rm ref}$ (`18` events in `fixed_0..15`, `226` events in `eb_iso_aligned`). |
| `neff_events` | Output JSON field | **BUG (fixed)** | `solve.cpp` printed unweighted `A.n[0]` for both `unweighted` and `detection_weighted`. Fixed to report true Kish $N_{\rm eff} = (\sum w)^2/\sum w^2$. |
| `KL_chieff_vs_nonspin` | `eps = 0.5` Jeffreys smoothing | **STATISTICAL ARTIFACT** | Baseline is `maxwell_0.01` (not exact $\chi=0$). Empty baseline bins make `eps=0.5` KL grow as $\ln N$. Replaced by bounded `JSD_chieff_vs_m001` and Gaussian-noise-convolved KL in `verify.py`. |
| Early-binary spin-direction prescription | Aligned ($\Delta\ln M > 0.05$) vs isotropic | **MODEL ASSUMPTION (both variants run)** | `solve.cpp` aligns spins to $\mathbf{L}$ once $\Delta\ln M > 0.05$, whereas De Luca et al. (`arXiv:2003.02778`) and Franciolini et al. (`arXiv:2105.03349`) take PBH spin directions to be isotropic. Revision 1 (`data/solve_rev1.cpp.gz`, `data/eb_iso_aligned.json.gz`) runs **both** aligned and isotropic variants side by side with common random numbers. |

---

## 2. Root-Cause Proof of the `wave5` NaN Failures

In `solve.cpp`, lines 23 and 69 compute $\sqrt{(3-z_1)(3+z_1+2z_2)}$ where
$$z_1 = 1 + (1-a^2)^{1/3}\bigl[(1+a)^{1/3} + (1-a)^{1/3}\bigr].$$
Mathematically $z_1 \le 3$ for all $|a| \le 1$ by concavity of $x^{1/3}$. In IEEE-754 double precision (`g++ -O3`, `std::cbrt`), testing $a \in [10^{-12}, 10^{-6}]$ yields `3,540 / 1,000,000` `NaN`s, beginning at $a = 1.6\times 10^{-11}$ where $z_1 - 3 = +4.440892098500626\times 10^{-16}$. Across random $|a| \in [0, 10^{-2}]$, the failure rate is $\approx 5\times 10^{-7}$ (max offending $|a| = 1.476\times 10^{-8}$).

In `data/wave5_digest.json.gz`:
- `early_binary`: **192/192 clean**, `0` NaN (3D Maxwell density scales as $\chi^2$ near $0$).
- `cluster`: **99/192 fully clean**, **38/192 KL-only NaN** (poisoned via `maxwell_0.01` baseline), **55/192 direct NaN**.

Patched `solve_fixed.cpp` and `solve_rev1.cpp` clamp `(3-z1)*(3+z1+2*z2)` with `std::max(0.0, ...)`, pass a `100,001`-point near-zero regression test, and achieve **`nan_bad = 0`** across all 192 configs in `fixed_0..15.json.gz` (`3,910,993` early binaries + `31,853,385` cluster mergers) and all revision-1 artifacts.

---

## 3. Cross-Check Against the 16-Shard `wave5` Archive & Heavy-Tail Collapse

Comparing `data/fixed_0..15.json.gz` with `data/wave5_digest.json.gz`:
- Unweighted `early_binary` (192/192): `max |Δmean_chieff| = 0.00752`, `max |Δmean_abs_chieff| = 0.00552`, `max |Δfrac(chi_eff > 0.1)| = 0.00707`.
- Unweighted `cluster` (137/192 non-direct-NaN): `max |Δmean_chieff| = 0.00432`, `max |Δfrac(chi_eff > 0.1)| = 0.03659`.
- **Detection-weighting (`M_tot^2.2`) collapse at $\sigma_m = 0.8$:** With true Kish $N_{\rm eff}$, `fixed_9` (`early_binary`) drops to `min_neff_ratio_eb_dw = 0.000254` and `fixed_4` (`cluster`) to `min_neff_ratio_cl_dw = 0.000279`. In `wave5` `results_10.json` (`vesc=100, facc=0.3, sigma_m=0.8, maxwell_0.2`), **`99.447%`** of the `2.43e9`-event `detection_weighted` sum lies in the overflow bin $M_{\rm tot} \ge 1000\,M_\odot$ ($\langle\chi_1\rangle = 0.059$). Un-truncated `sigma_m = 0.8` `detection_weighted` outputs should not be compared to LVK catalogs without a detector-horizon mass cutoff.

---

## 4. Revision 1: Early-Binary Birth-Spin Distinguishability — Aligned vs Isotropic

The original submission evaluated early binaries only under the aligned-accretion rule ($\Delta\ln M > 0.05 \implies \hat{\mathbf{s}}_i = \hat{\mathbf{L}}$). In `data/solve_rev1.cpp.gz` and `data/eb_iso_aligned.json.gz` (`20,000,000` trials/config $\approx 966{,}000$ accepted events/config, 56 configs including an independent second-seed `maxwell_0.01_null`, `226` tail importance-weighted events, `nan_bad = 0`), we run **both** the aligned case and an **isotropic** variant ($\hat{\mathbf{s}}_i$ drawn isotropically on $S^2$ regardless of $\Delta\ln M$, keeping the same masses and Bardeen spin magnitudes, matching the orientation assumption of `arXiv:2003.02778` and `arXiv:2105.03349`).

Aligned `eb_iso_aligned` matches the high-precision `wave5` archive to `max |Δmean_chieff| = 0.00071` across all 48 model configs. At `facc = 0`, aligned and isotropic are bit-identical (`verify.py` asserts exact equality).

Table 4a — Sanov $3\sigma$ thresholds $N_{3\sigma} = 4.5 / D_{\rm KL}(P_{\rm spin}*G_\sigma \| P_{\rm m0.01}*G_\sigma)$ at $\sigma_m = 0.4$ ($\sigma_{\rm meas} = 0.02 / 0.05 / 0.10$), **comparing birth-spin models at the same, exactly known accretion strength $f_{\rm acc}$**:

| `facc` | Spin model vs `maxwell_0.01` | Aligned ($\Delta\ln M > 0.05$) | Isotropic (all $\Delta\ln M$) |
|---:|---|---:|---:|
| `0.0` | `maxwell_0.05` | `6.8 / 99.1 / 1230.0` | `6.8 / 99.1 / 1230.0` |
| `0.0` | `maxwell_0.1` | `1.1 / 9.7 / 87.4` | `1.1 / 9.7 / 87.4` |
| `0.0` | `maxwell_0.2` | `0.2 / 1.5 / 9.2` | `0.2 / 1.5 / 9.2` |
| `0.0` | `uniform_0_1` | `0.1 / 0.5 / 2.3` | `0.1 / 0.5 / 2.3` |
| `0.0` | *null* (`m0.01` seed B) | `1.5e7 / 8.3e7 / 3.2e8` | `1.5e7 / 8.3e7 / 3.2e8` |
| `0.1` | `maxwell_0.05` | `34.7 / 57.0 / 126.8` | `89.0 / 132.1 / 344.0` |
| `0.1` | `maxwell_0.1` | `6.9 / 11.1 / 23.6` | `19.2 / 26.5 / 61.5` |
| `0.1` | `maxwell_0.2` | `1.6 / 2.7 / 5.1` | `5.2 / 6.5 / 12.7` |
| `0.1` | `uniform_0_1` | `0.5 / 1.2 / 2.0` | `2.2 / 2.8 / 4.7` |
| `0.1` | *null* (`m0.01` seed B) | `3.0e5 / 1.3e6 / 5.4e6` | `2.7e5 / 6.4e5 / 2.0e6` |
| `0.3` | `maxwell_0.05` | **`61.0 / 75.7 / 123.9`** | **`846.5 / 940.2 / 1286.6`** |
| `0.3` | `maxwell_0.1` | `13.5 / 16.2 / 25.4` | `164.4 / 181.3 / 244.7` |
| `0.3` | `maxwell_0.2` | `3.7 / 4.2 / 6.2` | `38.5 / 42.1 / 55.6` |
| `0.3` | `uniform_0_1` | `1.8 / 2.1 / 3.1` | `15.8 / 17.2 / 22.4` |
| `0.3` | *null* (`m0.01` seed B) | `5.2e5 / 1.6e6 / 4.9e6` | `2.2e5 / 4.9e5 / 1.2e6` |
| `1.0` | `maxwell_0.05` | `505.4 / 656.8 / 1222.2` | `22092.9 / 27290.7 / 37113.6` |
| `1.0` | `maxwell_0.1` | `99.5 / 133.7 / 257.6` | `6581.5 / 7435.0 / 9649.8` |
| `1.0` | `maxwell_0.2` | `23.0 / 33.2 / 68.7` | `1618.6 / 1833.1 / 2471.8` |
| `1.0` | `uniform_0_1` | `11.5 / 18.7 / 40.9` | `782.7 / 928.9 / 1318.1` |
| `1.0` | *null* (`m0.01` seed B) | `7.7e5 / 2.6e6 / 8.9e6` | `2.1e5 / 5.6e5 / 1.5e6` |

Key finding: removing disk alignment increases $N_{3\sigma}$ by roughly an order of magnitude at `facc = 0.3` (reproducing the reviewer's ~980 shift for `maxwell_0.05` at $\sigma_{\rm meas}=0.05$: **`75.7` aligned → `940.2` isotropic**, $\approx 12.4\times$) and by $\sim 20\text{--}70\times$ at `facc = 1.0`. Every isotropic early-binary row lies well below its same-model null (`maxwell_0.01` seed B is $9.5\times$ to $>10^7\times$ smaller in $D_{\rm KL}$). The low aligned thresholds (`61.0–505.4` for `maxwell_0.05`) are therefore **strictly limited to the aligned-disk accretion assumption** — **and every entry in Table 4a additionally assumes the same, exactly known accretion strength $f_{\rm acc}$** (Table 4b relaxes that assumption).

### Revision 2: Profile-KL Early-Binary Thresholds (Unknown Reference $f_{\rm acc,ref}$)

A small shift in accretion strength $f_{\rm acc}$ can closely mimic a broader birth-spin prior. In `data/solve_rev2.cpp.gz` and `data/eb_ref_grid.json.gz` (`20,000,000` trials/point, independent RNG seed from `eb_iso_aligned.json.gz`, matching `eb_iso_aligned` `maxwell_0.01` at $f_{\rm acc}\in\{0,0.1,0.3,1.0\}$ to `max |Δmean_chieff| = 0.00048`, `facc_ref=0` aligned/isotropic bit-identical, `nan_bad = 0`), we generate a 152-point `maxwell_0.01` reference grid over $f_{\rm acc,ref} \in [0.0, 2.0]$ (step `0.002` on `[0.000, 0.040]` and `[0.120, 0.140]`, `0.005` on the rest of `[0, 0.20]`, `0.01` on `[0.21, 0.70]`, `0.02` on `[0.72, 1.44]`, `0.10` on `[1.50, 2.00]`) and minimize the noise-convolved KL divergence over $f_{\rm acc,ref}$:
$$D_{\rm KL}^{\rm prof}(f_{\rm acc}, m) = \min_{f_{\rm acc,ref}\in[0,2.0]} D_{\rm KL}\!\left(P_{m,f_{\rm acc}}*G_\sigma \,\|\, P_{\rm m0.01,f_{\rm acc,ref}}*G_\sigma\right), \qquad N_{3\sigma}^{\rm prof} = \frac{4.5}{D_{\rm KL}^{\rm prof}}.$$
As a finite-MC guard, we compute `KL_null_max` as the maximum of the internal `maxwell_0.01_null` KL and the two cross-run `eb_iso_aligned` vs `eb_ref_grid` same-model KLs at `facc_ref = facc`; rows with `KL_prof <= 3 * KL_null_max` report conservative lower limits `> 4.5 / (3 * KL_null_max)` only. Every non-null minimum is strictly interior ($f_{\rm acc,ref}^* \le 1.400$), and every `maxwell_0.01_null` minimum lands on $f_{\rm acc,ref}^* = f_{\rm acc}$.

Table 4b — Profile-KL early-binary $N_{3\sigma}^{\rm prof}$ (`facc_ref*` in parentheses) at $\sigma_m = 0.4$ ($\sigma_{\rm meas} = 0.02 / 0.05 / 0.10$):

| Orientation | `facc` | Model vs `maxwell_0.01` (`facc_ref` free) | $\sigma_{\rm meas}=0.02$ | $\sigma_{\rm meas}=0.05$ | $\sigma_{\rm meas}=0.10$ |
|---|---:|---|---:|---:|---:|
| Isotropic | `0.0` | *null max* | `4,866,755` | `26,436,151` | `102,800,405` |
| Isotropic | `0.0` | `maxwell_0.05` | `13,633.2` (`0.032`) | **`388,889.8` (`0.032`)** | `9,502,230.1` (`0.032`) |
| Isotropic | `0.0` | `maxwell_0.1` | `5,065.4` (`0.075`) | `21,642.1` (`0.075`) | `280,525.6` (`0.075`) |
| Isotropic | `0.0` | `maxwell_0.2` | `4,035.1` (`0.175`) | `7,006.1` (`0.170`) | `29,516.5` (`0.170`) |
| Isotropic | `0.0` | `uniform_0_1` | `304.2` (`0.350`) | `375.1` (`0.340`) | `712.1` (`0.340`) |
| Isotropic | `0.1` | *null max* | `131,463` | `609,735` | `2,048,781` |
| Isotropic | `0.1` | `maxwell_0.05` | `3,158.1` (`0.130`) | **`5,462.2` (`0.130`)** | `21,918.8` (`0.130`) |
| Isotropic | `0.1` | `maxwell_0.1` | `1,531.0` (`0.170`) | `2,290.9` (`0.170`) | `7,099.9` (`0.170`) |
| Isotropic | `0.1` | `maxwell_0.2` | `3,028.7` (`0.270`) | `3,935.9` (`0.270`) | `8,368.6` (`0.270`) |
| Isotropic | `0.1` | `uniform_0_1` | `1,327.0` (`0.430`) | `1,565.0` (`0.420`) | `2,677.9` (`0.420`) |
| Isotropic | `0.3` | *null max* | `91,860` | `255,099` | `633,764` |
| Isotropic | `0.3` | `maxwell_0.05` | `20,812.1` (`0.330`) | `26,996.4` (`0.330`) | `52,170.1` (`0.330`) |
| Isotropic | `0.3` | `maxwell_0.1` | `6,053.5` (`0.370`) | `7,461.8` (`0.370`) | `13,863.6` (`0.370`) |
| Isotropic | `0.3` | `maxwell_0.2` | `4,561.7` (`0.460`) | `5,739.6` (`0.470`) | `11,659.3` (`0.470`) |
| Isotropic | `0.3` | `uniform_0_1` | `17,735.5` (`0.610`) | `23,180.8` (`0.610`) | `39,065.1` (`0.610`) |
| Isotropic | `1.0` | *null max* | `187,420` | `436,628` | `947,369` |
| Isotropic | `1.0` | `maxwell_0.05` | `>62,473.4` *(1.4×)* | `>145,542.6` *(1.2×)* | `>315,789.8` *(1.0×)* |
| Isotropic | `1.0` | `maxwell_0.1` | `>62,473.4` *(1.6×)* | `>145,542.6` *(1.8×)* | `>315,789.8` *(2.1×)* |
| Isotropic | `1.0` | `maxwell_0.2` | `>62,473.4` *(1.1×)* | `>145,542.6` *(1.4×)* | `>315,789.8` *(2.0×)* |
| Isotropic | `1.0` | `uniform_0_1` | `55,758.0` (`1.280`) | `98,358.9` (`1.280`) | `201,531.1` (`1.260`) |
| Aligned | `0.0` | `maxwell_0.05` | `2,246.1` (`0.032`) | **`12,140.9` (`0.032`)** | `170,900.8` (`0.032`) |
| Aligned | `0.0` | `maxwell_0.1` | `37.0` (`0.055`) | `115.5` (`0.055`) | `541.1` (`0.050`) |
| Aligned | `0.0` | `maxwell_0.2` | `2.2` (`0.085`) | `7.4` (`0.075`) | `25.1` (`0.065`) |
| Aligned | `0.0` | `uniform_0_1` | `0.4` (`0.085`) | `1.6` (`0.085`) | `4.9` (`0.080`) |
| Aligned | `0.1` | `maxwell_0.05` | `64.0` (`0.115`) | `115.0` (`0.110`) | `287.6` (`0.110`) |
| Aligned | `0.1` | `maxwell_0.1` | `12.2` (`0.130`) | `22.2` (`0.128`) | `49.2` (`0.124`) |
| Aligned | `0.1` | `maxwell_0.2` | `2.6` (`0.160`) | `5.3` (`0.160`) | `10.1` (`0.155`) |
| Aligned | `0.1` | `uniform_0_1` | `0.8` (`0.165`) | `2.0` (`0.190`) | `3.7` (`0.185`) |
| Aligned | `0.3` | `maxwell_0.05` | `540.8` (`0.340`) | `804.2` (`0.340`) | `1,827.0` (`0.340`) |
| Aligned | `0.3` | `maxwell_0.1` | `167.1` (`0.380`) | `250.8` (`0.380`) | `660.8` (`0.380`) |
| Aligned | `0.3` | `maxwell_0.2` | `102.7` (`0.500`) | `162.8` (`0.490`) | `488.3` (`0.490`) |
| Aligned | `0.3` | `uniform_0_1` | `81.7` (`0.630`) | `172.4` (`0.630`) | `454.5` (`0.620`) |
| Aligned | `1.0` | `maxwell_0.05` | `6,927.8` (`1.040`) | `9,621.1` (`1.040`) | `21,588.2` (`1.040`) |
| Aligned | `1.0` | `maxwell_0.1` | `1,978.9` (`1.100`) | `3,346.8` (`1.120`) | `15,286.9` (`1.120`) |
| Aligned | `1.0` | `maxwell_0.2` | `889.9` (`1.240`) | `2,057.1` (`1.260`) | `10,862.4` (`1.260`) |
| Aligned | `1.0` | `uniform_0_1` | `6,501.6` (`1.380`) | `25,152.5` (`1.380`) | `114,132.7` (`1.400`) |

*(Parenthesized ratios on `facc=1.0` isotropic lower limits are `KL_prof / KL_null_max`; raw grid minima were `138,232.8 / 365,999.8 / 964,214.6` at `1.040` for `maxwell_0.05`, `117,923.0 / 239,376.6 / 445,279.9` at `1.080` for `maxwell_0.1`, and `163,511.5 / 306,604.4 / 469,911.9` at `1.180` for `maxwell_0.2`.)*

At `facc = 0.0`, isotropic `maxwell_0.05` ($\sigma_{\rm meas}=0.05$) rises from `99.1` (fixed $f_{\rm acc}$) to `12,188.0` at $f_{\rm acc,ref}=0.030$ (matching the reviewer's `~12,000` at `~0.03`) and peaks even sharper at **`facc_ref = 0.032`**, where `std(chi_eff) = 0.03645` matches the target `0.03666` to `0.6%` and pushes **$N_{3\sigma}^{\rm prof} = 388,889.8$** (`68.0×` above the `26.4M` null floor — a `3,924×` degeneracy factor!). By contrast, aligned `facc = 0.0` `maxwell_0.05` stops at `12,140.9` (`facc_ref = 0.032`) because the tiny high-mass aligned tail (`m > 46.9 Msun`, `dl > 0.05`) breaks the symmetry. At `facc = 0.1`, isotropic `maxwell_0.05` rises from `132.1` to **`5,462.2` (`facc_ref = 0.130`, `111.6×` above null)**, reproducing the reviewer's `~5,000` at `~0.13`. Across the board, **birth-spin distinguishability degrades by orders of magnitude when $f_{\rm acc}$ is not independently known**, especially for isotropic spins.

---

## 5. Revision 1: High-Cluster-Count Convergence, Whole-Cluster Bootstrap, and Same-Model Null (`vesc = 300 km/s`, `sigma_m = 0.4`)

The original 64-cluster-per-model estimates in `fixed_3` and `fixed_15` (`CL300 facc=0 maxwell_0.05` at $\sigma_{\rm meas}=0.10$: `35386.4`; `CL300 facc=1`: `3009.4 / 5247.6 / 7688.6`, `5231.1 / 8255.9 / 13793.6`, `286.8 / 356.3 / 584.8`) and the accompanying claim that the "$10^3$–$10^4$ scale is robust" are **explicitly withdrawn** due to severe finite-cluster variance (in `facc=1, vesc=300`, even across 64-cluster blocks, `frac(|chi_eff| < 0.1)` has standard deviation `0.042`, ranging `0.20`–`0.46`, driven by stochastic runaway IMBHs spinning down and dominating mergers in individual clusters).

We reran `vesc = 300 km/s`, `sigma_m = 0.4` at **`facc = 0.0` and `facc = 1.0`** with **`M = 8,192` clusters per model** (**128× more clusters** than `fixed_3` / `fixed_15`, $\approx 5.6\text{ million}$ mergers/model) using exact Bardeen (1970) spin-up (`solve_rev1.cpp`, thread-determinism verified bit-identical `OMP_NUM_THREADS=4` vs `8`), storing `K = 128` disjoint blocks of `64` whole clusters each plus an **independent second-seed `maxwell_0.01_null`** (`8,192` additional clusters per `facc`).

In `verify.py`:
- **Whole-cluster bootstrap:** `B = 500` deterministic resamples of the `K = 128` whole-cluster blocks (95% CI: `[2.5th, 97.5th]` percentiles).
- **Same-model null:** (i) direct $D_{\rm KL}(P_{\rm m0.01, B} * G_\sigma \| P_{\rm m0.01, A} * G_\sigma)$ and (ii) `500` random disjoint-half splits of the `256` pooled `maxwell_0.01` blocks (reporting median and 95th percentile $D_{\rm KL}^{\rm null,95}$).
- **Strict resolution gate:** a point estimate with 95% CI is reported **only** when $D_{\rm KL}^{\rm obs} > 3\,D_{\rm KL}^{\rm null,95}$ **and** $D_{\rm KL}^{\rm boot,2.5} > D_{\rm KL}^{\rm null,95}$. Otherwise only a conservative **lower limit** $N_{3\sigma} > 4.5 / \max(D_{\rm KL}^{\rm boot,97.5}, D_{\rm KL}^{\rm null,95})$ is reported.

### Table 5a — `cluster`, $v_{\rm esc} = 300\,\mathrm{km\,s^{-1}}$, `facc = 0.0` (`M = 8,192` clusters/model; `m0.01` = `5,648,018`, `null` = `5,520,330` mergers; **same, exactly known $f_{\rm acc}$**)

| Model vs `maxwell_0.01` | $\sigma_{\rm meas}=0.02$ | $\sigma_{\rm meas}=0.05$ | $\sigma_{\rm meas}=0.10$ |
|---|---:|---:|---:|
| *Same-model null* (direct / perm p95) | `145,743` / `48,426` | `275,761` / `80,477` | `436,245` / `122,545` |
| `maxwell_0.05` | `156.0 [147.4, 162.7]` (310.4×) | `1570.3 [1417.1, 1713.2]` (51.2×) | `18667.7 [10886.2, 27469.0]` (6.6×) |
| `maxwell_0.1` | `53.1 [51.2, 55.2]` (911.5×) | `232.8 [222.3, 243.5]` (345.7×) | `2402.2 [2264.6, 2504.7]` (51.0×) |
| `maxwell_0.2` | `29.4 [28.4, 30.6]` (1644.8×) | `65.7 [62.6, 69.3]` (1225.1×) | `303.7 [281.7, 329.8]` (403.5×) |
| `uniform_0_1` | `20.6 [19.7, 21.4]` (2350.1×) | `31.9 [30.3, 33.6]` (2521.2×) | `62.4 [59.0, 66.2]` (1962.4×) |

All 12 `facc = 0.0` entries pass the resolution gate (`obs/null95 = 6.6×–2521.2×`). In particular, `maxwell_0.05` at $\sigma_{\rm meas}=0.10$ converges to `18667.7 [10886.2, 27469.0]` (withdrawing the noisy 64-cluster `35386.4`).

### Table 5b — `cluster`, $v_{\rm esc} = 300\,\mathrm{km\,s^{-1}}$, `facc = 1.0` (`M = 8,192` clusters/model; `m0.01` = `5,627,480`, `null` = `5,720,143` mergers; **same, exactly known $f_{\rm acc}$**)

| Model vs `maxwell_0.01` | $\sigma_{\rm meas}=0.02$ | $\sigma_{\rm meas}=0.05$ | $\sigma_{\rm meas}=0.10$ |
|---|---:|---:|---:|
| *Same-model null* (direct / perm p95) | `139,459` / `16,954` | `172,554` / `21,318` | `261,164` / `34,040` |
| `maxwell_0.05` | **`> 9154.7`** *(0.3×, unresolved)* | **`> 12162.6`** *(0.3×, unresolved)* | **`> 21064.9`** *(0.3×, unresolved)* |
| `maxwell_0.1` | **`> 5306.1`** *(1.4×, unresolved)* | **`> 6898.3`** *(1.4×, unresolved)* | **`> 12075.8`** *(1.4×, unresolved)* |
| `maxwell_0.2` | `3170.4 [2478.5, 3314.8]` (5.3×) | `3714.3 [2840.2, 3941.8]` (5.7×) | `5524.5 [3865.2, 6230.7]` (6.2×) |
| `uniform_0_1` | `1760.2 [1400.7, 1834.3]` (9.6×) | `2116.9 [1635.5, 2242.9]` (10.1×) | `3229.2 [2293.5, 3657.6]` (10.5×) |

*(Ratios in parentheses are `KL_obs / KL_perm_null_p95`. **Both Table 5a and Table 5b compare birth-spin models at the same, exactly known accretion strength $f_{\rm acc}$**; profiling over unknown $f_{\rm acc,ref}$ was computed only for early binaries in Table 4b. Unresolved rows report conservative 97.5% lower limits `4.5 / max(KL_boot_97.5, KL_perm_null_p95)` — note bootstrap plug-in variance pushes `KL_boot_97.5` above `KL_perm_null_p95` when the signal is near the null, making these limits strictly conservative. The old 64-cluster `uniform_0_1` result `286.8 / 356.3 / 584.8` was biased low by ~6×; the true converged value is **`1760.2 / 2116.9 / 3229.2`**, driven by the high-spin 1G+1G wing `frac(|chi_eff| > 0.8)` rising from `0.0180` (`maxwell_0.01`) / `0.0179` (`null`) to `0.0263` (`uniform_0_1`) and `0.0241` (`maxwell_0.2`).)*

---

## 6. Corrected GWTC-4.0 Comparison (Matching $\chi_{\rm eff} < 0$ Definition & Skewness Sign)

GWTC-4.0 (`arXiv:2508.18083`) reports that **`0.24`–`0.42`** of merging binaries have **$\chi_{\rm eff} < 0$**, and its $\epsilon$-skew-normal model favors **$\epsilon < 0$ at 99.3% credibility**, which corresponds to **positive skewness** (a tail skewed toward positive $\chi_{\rm eff}$ — correcting our previous wording that erroneously said "negative skewness").

Comparing strictly on **`frac(chi_eff < 0)`** (and withdrawing the prior qualitative-agreement claim that compared `frac(chi_eff < -0.05)` against GWTC-4.0's `chi_eff < 0`!):

| Population (this model) | `frac(chi_eff < 0)` | Skewness | Comparison to GWTC-4.0 (`0.24`–`0.42`, positive skew) |
|---|---|---|---|
| **All cluster configs** (`fixed_0..15`, all `facc`, `vesc`, `sigma_m`) | `0.4947`–`0.5044` | Symmetric ($\approx 0$) | **Above** `0.24`–`0.42` and unskewed (previous "agreement" using `< -0.05` is **withdrawn**). |
| **Isotropic early binaries** (all `facc`, `sigma_m`) | `0.4991`–`0.5013` | Symmetric ($\approx 0$) | **Above** `0.24`–`0.42` and unskewed. |
| **Aligned early binaries**, `facc = 0` | `0.4992`–`0.5013` | Symmetric ($\approx 0$) | **Above** `0.24`–`0.42` and unskewed. (Separately, for `maxwell_0.01`, the distribution is extremely narrow: `frac(chi_eff < -0.05) = 0.0000`.) |
| **Aligned early binaries**, `facc = 0.1` | `0.1576`–`0.1885` | Negative (`-0.25` to `-0.62` at $\sigma_m=0.4$) | **Below** `0.24`–`0.42`. |
| **Aligned early binaries**, `facc = 0.3` | `0.0000`–`0.0112` | $+0.47$ to $-0.47$ ($\sigma_m=0.4$) | **Far below** `0.24`–`0.42` with $\langle\chi_{\rm eff}\rangle \ge 0.47$ — **limited strictly to the aligned-disk accretion assumption**. |
| **Aligned early binaries**, `facc = 1.0` | `0.0000`–`0.0000` | Negative (`-1.13` to `-2.03` at $\sigma_m=0.4$) | **Zero** negative fraction with $\langle\chi_{\rm eff}\rangle \ge 0.90$ — **limited strictly to the aligned-disk accretion assumption**. |

**Revision 2 withdrawal & fine `facc` scan (`data/eb_facc_scan.json.gz`):** Our Revision-1 statement that *"no single pure-PBH channel in this parametric model simultaneously reproduces GWTC-4.0's `0.24`–`0.42` negative $\chi_{\rm eff}$ fraction and positive skewness"* is **withdrawn** — it held only at the four coarsely scanned values $f_{\rm acc}\in\{0,0.1,0.3,1.0\}$. Running `solve_rev2.cpp --mode eb_facc_scan` (`20,000,000` trials/config, `19` values $f_{\rm acc}\in[0.030,0.120]$ step `0.005`, `2` values of $\sigma_m$, `6` birth-spin priors; cross-checked against `eb_iso_aligned` at `facc = 0.100` to `max |Δmean_chieff| = 0.00067`, `max |skew_hist - skew_rep| = 0.0189`, `max |lt0_hist - lt0_rep| = 0.000001`, `nan_bad = 0`) reveals a clear **matching band** where the $\Delta\ln M = f_{\rm acc}(m/30\,M_\odot) > 0.05$ alignment switch sweeps across the lognormal mass peak, mixing unaligned symmetric binaries with positively aligned heavier binaries.

Table 6b — Aligned early-binary fine scan over $f_{\rm acc} \in [0.050, 0.100]$ (`maxwell_0.01`, $\sigma_m = 0.4$; full `[0.030, 0.120]` in `check_output.txt`):

| `facc` | $\langle\chi_{\rm eff}\rangle$ | `frac(chi_eff < 0)` | Skewness | GWTC-4.0 band (`0.24`–`0.42`, skew $>0$) |
|---:|---:|---:|---:|---|
| `0.050` | `+0.0094` | `0.4703` | `+0.7440` | above `0.42` |
| `0.055` | `+0.0155` | `0.4499` | `+0.7327` | above `0.42` |
| `0.060` | `+0.0234` | `0.4255` | `+0.6594` | above `0.42` |
| **`0.065`** | `+0.0330` | **`0.3946`** | **`+0.5528`** | **MATCH** |
| **`0.070`** | `+0.0441` | **`0.3618`** | **`+0.4300`** | **MATCH** |
| **`0.075`** | `+0.0564` | **`0.3261`** | **`+0.3034`** | **MATCH** |
| **`0.080`** | `+0.0698` | **`0.2893`** | **`+0.1739`** | **MATCH** |
| **`0.085`** | `+0.0838` | **`0.2534`** | **`+0.0538`** | **MATCH** |
| `0.090` | `+0.0981` | `0.2194` | `-0.0566` | below `0.24`, neg. skew |
| `0.095` | `+0.1130` | `0.1867` | `-0.1609` | below `0.24`, neg. skew |
| `0.100` | `+0.1276` | `0.1578` | `-0.2544` | below `0.24`, neg. skew |

Across all six birth-spin priors on the scanned `[0.030, 0.120]` grid (step `0.005`), the matching bands are:
- **$\sigma_m = 0.4$:** `maxwell_0.01` `[0.065, 0.085]`; `maxwell_0.05` `[0.065, 0.075]`; `maxwell_0.1` `[0.065, 0.075]`; `maxwell_0.2` `[0.065, 0.070]`; `maxwell_0.4` `[0.065, 0.065]`; `uniform_0_1` `[0.065, 0.070]`.
- **$\sigma_m = 0.8$:** `maxwell_0.01` `[0.040, 0.080]`; `maxwell_0.05` `[0.040, 0.080]`; `maxwell_0.1` `[0.040, 0.080]`; `maxwell_0.2` `[0.040, 0.070]`; `maxwell_0.4` `[0.045, 0.050]`; `uniform_0_1` `[0.040, 0.060]`.

This confirms the reviewer's `facc = 0.07` (`0.3618`, `+0.4300`) and `facc = 0.08` (`0.2893`, `+0.1739`) values. That matching band is strictly a feature of the aligned-disk accretion prescription and its sharp $\Delta\ln M > 0.05$ alignment threshold; none of the isotropic early-binary or cluster configurations match `0.24`–`0.42` with positive skewness, and the four original scanned values $f_{\rm acc}\in\{0, 0.1, 0.3, 1.0\}$ miss the band.

---

## 7. Scope Limits & Conclusions

- All fixed-$f_{\rm acc}$ thresholds (Tables 4a, 5a, and 5b) apply **only when comparing birth-spin models at the same, exactly known accretion strength $f_{\rm acc}$**. Allowing $f_{\rm acc,ref}$ of the `maxwell_0.01` reference to vary raises early-binary $N_{3\sigma}$ by one to four orders of magnitude (Table 4b); profile-KL over $f_{\rm acc,ref}$ has **not** yet been computed for the cluster channel.
- In aligned early binaries, the four coarse points $f_{\rm acc}\in\{0,0.1,0.3,1.0\}$ miss the GWTC-4.0 summary band (`0.24`–`0.42`, positive skew), whereas intermediate $f_{\rm acc}\in[0.065,0.085]$ ($\sigma_m=0.4$, `maxwell_0.01`; `[0.040, 0.080]` at $\sigma_m=0.8$) reproduces both summary statistics via the sharp $\Delta\ln M > 0.05$ alignment transition.
- Does not include redshift-integrated cosmological Bondi-Hoyle accretion ODEs ($z_{\rm cut}$, $f_{\rm PBH}$), circumbinary secondary-boosted accretion ($q \to 1$), GW detector selection functions replacing $M_{\rm tot}^{2.2}$, eccentric/precession waveform systematics, or hierarchical Bayesian inference on individual GWTC-4.0 posteriors.
- Cluster runs fix $\alpha = 4.0$, $n_{\rm merge} = 0.3N$, $N \in [256, 8192]$, and isotropic spin tilts at each pairing. Even at `M = 8,192` clusters/model, `CL300 facc=1` `maxwell_0.05` and `maxwell_0.1` remain below/near the permutation-null tail and are reported as lower limits only.

---

## 8. Verified References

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
