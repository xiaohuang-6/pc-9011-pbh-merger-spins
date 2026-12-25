# PC-009011: Audited Spin Distributions, Bug Fixes, and Birth-Spin Distinguishability for Merging Primordial Black Holes

Partial, machine-verified computational-physics contribution to Physics Commons problem **`PC-009011`** (*Spin distribution of merging primordial black holes*, https://openrsi.foundation/openrsi-physics/#commons/p/PC-9011).

> **Scope note:** This submission audits, repairs, and extends the parametric two-channel Monte Carlo population-synthesis model (`data/solve.cpp.gz` and patched `data/solve_fixed.cpp.gz`) with fixed lognormal peak $M_c = 15\,M_\odot$, Bondi-like effective accretion strength $f_{\rm acc} \in \{0, 0.1, 0.3, 1.0\}$ ($\gamma = 1$, $M_{\rm ref} = 30\,M_\odot$), cluster escape velocity $v_{\rm esc} \in \{10, 30, 100, 300\}\,\mathrm{km\,s^{-1}}$, lognormal widths $\sigma_m \in \{0.4, 0.8\}$, and six birth-spin priors (`maxwell_0.01`, `0.05`, `0.1`, `0.2`, `0.4`, `uniform_0_1`). It does **not** perform a full redshift-integrated cosmological Bondi-Hoyle accretion ODE with $z_{\rm cut}$ and $f_{\rm PBH}$, nor hierarchical Bayesian fitting to individual GWTC-4 posteriors.

## Key Verified Results

1. **Line-by-line solver audit & IEEE-754 bug fix (`solve.cpp` -> `solve_fixed.cpp`):**
   - **Critical NaN bug (fixed):** Both `r_isco()` and `merge_fit()` in `solve.cpp` computed `std::sqrt((3 - z1) * (3 + z1 + 2 * z2))` without clamping. For $|\tilde{a}| \lesssim 1.5\times 10^{-8}$, IEEE-754 rounding in `std::cbrt(1+a) + std::cbrt(1-a)` yields $z_1 - 3 = +4.44\times 10^{-16} > 0$, producing `NaN`. In the 16-shard original HPC run (`wave5`), this directly poisoned **55/192** `cluster` configurations (and **38/192** additional `cluster` KL fields via the `maxwell_0.01` baseline), leaving **99/192** `cluster` configs and **192/192** `early_binary` configs NaN-free. Clamping with `std::max(0.0, ...)` eliminates all NaNs (`nan_bad = 0` across all 192 configs, `35,764,378` events in `fixed_0..15.json.gz`).
   - **Additional statistical fixes in `solve_fixed.cpp`:** exact importance weighting for far-tail early binaries above `wref` (`18` tail events caught with zero truncation bias), true Kish $N_{\rm eff} = (\sum w)^2 / \sum w^2$, second-moment $\sigma(\chi_{\rm eff})$, `frac_chieff_lt_0`, bounded Jensen-Shannon divergence (`JSD_chieff_vs_m001`), deterministic ordered chunk reduction (verified identical for `OMP_NUM_THREADS=4` vs `8`), and strict RFC 8259 finiteness assertions.
   - **Heavy-tail `M_tot^2.2` collapse diagnostic (flagged, not hidden):** In `solve.cpp`'s un-truncated detection weighting (`M_tot^2.2`), wide lognormal spectra ($\sigma_m = 0.8$) suffer severe single-event dominance: Kish $N_{\rm eff}/N_{\rm raw}$ drops to **`2.54e-4`** (`early_binary`, `facc=0.3`) and **`2.79e-4`** (`cluster`), and in `wave5` `results_10.json` (`vesc=100, facc=0.3, sigma_m=0.8, maxwell_0.2`), **`99.447%`** of the entire `2.43e9`-event `detection_weighted` mass sits in the `M >= 1000 Msun` overflow bin (spin-down runaway BH, $\langle\chi_1\rangle = 0.059$). Un-truncated `sigma_m = 0.8` `detection_weighted` outputs should therefore not be compared directly to LVK catalogs without a detector-horizon mass cutoff.
   - **Divergent raw KL artifact (fixed in analysis):** `solve.cpp`'s `eps = 0.5` Jeffreys smoothing diverges as $\ln N$ whenever baseline bins are empty (giving unphysical `N_events_3sigma < 1` at `facc = 0`).

2. **Verified GR/accretion kernel accuracy:**
   - Bardeen (1970) RK4 vs exact analytic spin-up: `max_err_analytic = 6.082e-10`, `max_err_dt2 = 5.706e-10`, Thorne (1974) cap `0.998`.
   - Barausse-Rezzolla (2009) / Barausse-Morozova-Rezzolla (2012) / Campanelli+ (2007) / Lousto-Zlochower (2011) fits: equal-mass nonspinning $\chi_f = 0.68646$, $E_{\rm rad} = 0.04827$, $v_k = 0$; superkick ($q=1, \chi=0.9$) $v_{\max} = 3309.98\,\mathrm{km\,s^{-1}}$; 20,000-binary random sweep all finite and bounded.
   - Raidal et al. (2019) early-binary merger-rate mass scaling identity verified to relative error `8.976e-16`.

3. **Answering PC-9011 (birth-spin distinguishability with GW measurement noise $\sigma_{\rm meas} = 0.02 / 0.05 / 0.10$):**
   - Computing convergent Gaussian-convolved $D_{\rm KL}(P_{\rm spin} * G_\sigma \| P_{\rm m0.01} * G_\sigma)$ and $N_{3\sigma} = 4.5 / D_{\rm KL}$ for $\sigma_m = 0.4$:
     - **Early binaries, no accretion (`facc = 0`):** `maxwell_0.05` vs `maxwell_0.01` requires `6.8 / 99.3 / 1232.5` detections; `maxwell_0.1` requires `1.1 / 9.7 / 87.5`; `uniform_0_1` requires `0.1 / 0.5 / 2.3`.
     - **Early binaries, strong accretion (`facc = 1.0`):** Bardeen spin-up + disk alignment shifts $\langle\chi_{\rm eff}\rangle \to 0.898$ (`maxwell_0.01`) and masks birth spin, raising $N_{3\sigma}$ to `509.0 / 665.3 / 1240.9` (`maxwell_0.05`), `100.5 / 135.2 / 260.7` (`maxwell_0.1`), and `11.4 / 18.6 / 40.9` (`uniform_0_1`).
     - **Hierarchical clusters (`vesc = 300 km/s`, `facc = 0`):** Even without accretion, 2G+/runaway mergers (`66.8%` 2G+ at `maxwell_0.01`) erase small birth-spin memory: `maxwell_0.05` requires `156.7 / 1883.3 / 35386.4` events; `maxwell_0.1` requires `51.3 / 225.4 / 2287.4`; `uniform_0_1` requires `20.2 / 31.6 / 61.6`.
     - **Hierarchical clusters + strong accretion (`vesc = 300 km/s`, `facc = 1.0`):** Birth-spin memory is nearly wiped out (`uniform_0_1`: `286.8 / 356.3 / 584.8`; `maxwell_0.1`: `5231.1 / 8255.9 / 13793.6`).

4. **Honest comparison with GWTC-4.0 (`arXiv:2508.18083`):**
   - GWTC-4.0 reports a negative effective-spin fraction of **`0.24`–`0.42`** and skewness favoring $\epsilon < 0$ (**99.3%** credibility).
   - Within this parametric model, strong aligned accretion in early binaries (`facc >= 0.3`) produces `frac(chi_eff < -0.05) = 0.0000` (`sigma_m = 0.4`) and $\langle\chi_{\rm eff}\rangle \ge 0.47$, inconsistent with the bulk of GWTC-4.0. Pure non-accreting near-zero birth-spin PBHs (`maxwell_0.01`, `facc = 0`) yield `frac(chi_eff < -0.05) = 0.0000` (early binaries) and `0.0072` (low-`vesc` clusters), far below GWTC-4.0's negative tail. High-`vesc` or accreting isotropic clusters populate `frac(chi_eff < -0.05) = 0.20`–`0.45`, matching the negative-fraction scale qualitatively, but remain symmetric ($\langle\chi_{\rm eff}\rangle \approx 0$) rather than positively skewed.

## Reproduction

Pure Python 3 standard library only (zero external packages required; Python 3.6+ compatible):

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

Verified byte-identical across two consecutive runs with **10/10 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `49c16445fc47e32efc4002c41fdec1a423e970d6456bd9da7f50d2fcac48514b`

## Repository Contents

- `proof.md` — full formula-by-formula audit, root-cause bug proof, cross-check tables, GW noise-convolved $N_{3\sigma}$ results, literature comparison, and scope limits
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + 10/10 fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`
- `summary.json` — machine-readable summary of verified findings and diagnostics
- `log.md` — concise work and verification log
- `manifest.json` — SHA-256 manifest of top-level repo files
- `data/` — 20 deterministically compressed (`gzip -9 -n`) artifacts (`problem.json.gz`, `solve.cpp.gz`, `solve_fixed.cpp.gz`, `fixed_0..15.json.gz`, `wave5_digest.json.gz`) and `data/manifest.json`
