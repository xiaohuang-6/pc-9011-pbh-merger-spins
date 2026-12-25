# PC-009011: Audited Spin Distributions, Bug Fixes, and Birth-Spin Distinguishability for Merging Primordial Black Holes

Partial, machine-verified computational-physics contribution to Physics Commons problem **`PC-009011`** (*Spin distribution of merging primordial black holes*, https://openrsi.foundation/openrsi-physics/#commons/p/PC-9011).

> **Scope note:** This submission audits, repairs, and extends the parametric two-channel Monte Carlo population-synthesis model (`data/solve.cpp.gz`, `data/solve_fixed.cpp.gz`, `data/solve_rev1.cpp.gz`, and revision-2 `data/solve_rev2.cpp.gz`) with lognormal peak $M_c = 15\,M_\odot$, base grid $f_{\rm acc} \in \{0, 0.1, 0.3, 1.0\}$ (plus revision-2 fine scan $f_{\rm acc}\in[0.030,0.120]$ and 152-point reference grid $f_{\rm acc,ref}\in[0,2.0]$), $v_{\rm esc} \in \{10, 30, 100, 300\}\,\mathrm{km\,s^{-1}}$, $\sigma_m \in \{0.4, 0.8\}$, and six birth-spin priors (`maxwell_0.01`, `0.05`, `0.1`, `0.2`, `0.4`, `uniform_0_1`). It does **not** perform redshift-integrated cosmological Bondi-Hoyle ODEs ($z_{\rm cut}$, $f_{\rm PBH}$) or hierarchical Bayesian fitting to individual GWTC-4.0 posteriors.

## Key Verified Results (Revision 2)

1. **Line-by-line solver audit & IEEE-754 bug fix (`solve.cpp` → `solve_fixed.cpp` / `solve_rev1.cpp`):**
   - Clamping `(3 - z1) * (3 + z1 + 2 * z2)` with `std::max(0.0, ...)` eliminates the `std::cbrt` NaN bug (which poisoned **55/192** `cluster` configs directly and **38/192** via KL in `wave5`; **192/192** `early_binary` clean). `nan_bad = 0` across all 192 configs (`fixed_0..15.json.gz`) and all revision-1 artifacts.
   - Additional fixes: exact tail importance weighting `wr/wref` (`18` events in `fixed_0..15`, `226` in `eb_iso_aligned`), true Kish $N_{\rm eff}$, second-moment `std_chieff`, `frac_chieff_lt_0`, bounded `JSD`, deterministic ordered reduction (`OMP_NUM_THREADS=4` vs `8` bit-identical), and exact general-$\chi_0$ Bardeen (1970) closed-form spin-up (`max |exact - RK4| = 1.512e-9`).
   - Heavy-tail `M_tot^2.2` collapse at $\sigma_m = 0.8$ flagged: `min_neff_ratio_eb_dw = 0.000254`, `min_neff_ratio_cl_dw = 0.000279`, and `99.447%` overflow weight in `wave5` `results_10.json`.

2. **Verified GR/accretion kernels:**
   - Bardeen (1970) RK4 vs analytic `6.082e-10`, `dt/2 = 5.706e-10`, exact vs RK4 `1.512e-9`, Thorne cap `0.998`.
   - Barausse-Rezzolla (2009) / Barausse-Morozova-Rezzolla (2012) / Campanelli+ (2007) / Lousto-Zlochower (2011): $q=1$ nonspinning $\chi_f = 0.68646$, $E_{\rm rad} = 0.04827$, superkick $v_{\max} = 3309.98\,\mathrm{km\,s^{-1}}$; 20,000-binary random sweep all finite and bounded.
   - Raidal et al. (2019) mass scaling identity verified to `8.976e-16`.

3. **Early-binary birth-spin distinguishability — fixed $f_{\rm acc}$ vs profile-KL over $f_{\rm acc,ref}$ (`eb_iso_aligned.json.gz` + `eb_ref_grid.json.gz`, `20M` trials/cfg, $\sigma_m = 0.4$):**
   - **Important condition:** Table 4a thresholds compare birth-spin models **at the same, exactly known accretion strength $f_{\rm acc}$**. Because `arXiv:2003.02778` and `arXiv:2105.03349` take PBH spin directions to be isotropic rather than aligned for $\Delta\ln M > 0.05$, both variants are run side by side (matched to `wave5` aligned EB within `max |Δmean_chieff| = 0.00071`).
   - Fixed-$f_{\rm acc}$ $N_{3\sigma}$ ($\sigma_{\rm meas} = 0.02 / 0.05 / 0.10$):
     - `facc = 0.0` (identical): `maxwell_0.05` `6.8 / 99.1 / 1230.0`; `maxwell_0.1` `1.1 / 9.7 / 87.4`; `uniform_0_1` `0.1 / 0.5 / 2.3`.
     - `facc = 0.1`: `maxwell_0.05` `34.7 / 57.0 / 126.8` (aligned) vs `89.0 / 132.1 / 344.0` (isotropic).
     - `facc = 0.3`: `maxwell_0.05` **`61.0 / 75.7 / 123.9`** (aligned) vs **`846.5 / 940.2 / 1286.6`** (isotropic); `maxwell_0.1` `13.5 / 16.2 / 25.4` vs `164.4 / 181.3 / 244.7`.
     - `facc = 1.0`: `maxwell_0.05` `505.4 / 656.8 / 1222.2` (aligned) vs `22092.9 / 27290.7 / 37113.6` (isotropic); `uniform_0_1` `11.5 / 18.7 / 40.9` vs `782.7 / 928.9 / 1318.1`.
   - **Profile-KL over unknown reference $f_{\rm acc,ref}\in[0, 2.0]$ (152-point grid, Revision 2, Table 4b in `proof.md`):** letting $f_{\rm acc,ref}$ of `maxwell_0.01` vary raises isotropic `maxwell_0.05` ($\sigma_{\rm meas}=0.05$) from `99.1` to `12,188.0` at `facc_ref = 0.030` and **`388,889.8` at `facc_ref = 0.032`** (`68.0×` above null; `12,140.9` aligned), and from `132.1` to **`5,462.2` at `facc_ref = 0.130`** (`111.6×` above null). At `facc = 1.0` isotropic, `maxwell_0.05 / 0.1 / 0.2` drop below `3×` the cross-run null floor (lower limits `>62,473.4 / >145,542.6 / >315,789.8`).

4. **High-cluster-count convergence with whole-cluster bootstrap & same-model null (`cluster_conv_facc{0,1}.json.gz`, `M = 8,192` clusters/model, `K = 128` blocks; same, exactly known $f_{\rm acc}$):**
   - Previous 64-cluster numbers for `CL300 facc=1` and `CL300 facc=0 maxwell_0.05` (`sigma_meas=0.10`) and the "$10^3$–$10^4$ scale is robust" claim are **withdrawn**. All numbers below likewise compare birth-spin models **at the same, exactly known $f_{\rm acc}$** (profile-KL over $f_{\rm acc,ref}$ was computed only for early binaries).
   - At `facc = 0.0, vesc = 300` (all rows resolved above `perm_null p95`: `48,426 / 80,477 / 122,545`): `maxwell_0.05` = `156.0 [147.4, 162.7] / 1570.3 [1417.1, 1713.2] / 18667.7 [10886.2, 27469.0]`; `maxwell_0.1` = `53.1 / 232.8 / 2402.2`; `uniform_0_1` = `20.6 / 31.9 / 62.4`.
   - At `facc = 1.0, vesc = 300` (`perm_null p95`: `16,954 / 21,318 / 34,040`):
     - `maxwell_0.05` (**lower limit only**, `0.3× null95`): `> 9154.7 / > 12162.6 / > 21064.9`.
     - `maxwell_0.1` (**lower limit only**, `1.4× null95`): `> 5306.1 / > 6898.3 / > 12075.8`.
     - `maxwell_0.2` (resolved, `5.3×–6.2× null95`): `3170.4 [2478.5, 3314.8] / 3714.3 [2840.2, 3941.8] / 5524.5 [3865.2, 6230.7]`.
     - `uniform_0_1` (resolved, `9.6×–10.5× null95`): `1760.2 [1400.7, 1834.3] / 2116.9 [1635.5, 2242.9] / 3229.2 [2293.5, 3657.6]`.

5. **Corrected GWTC-4.0 comparison & Revision-2 fine `facc` scan (`eb_facc_scan.json.gz`, `arXiv:2508.18083`, strictly on $\chi_{\rm eff} < 0$):**
   - GWTC-4.0 reports `frac(chi_eff < 0) = 0.24–0.42` and $\epsilon < 0$ (**positive skew**, correcting our earlier wording) at **99.3%** credibility.
   - All cluster configs (`0.4947–0.5044`), all isotropic early binaries (`0.4991–0.5013`), and `facc = 0` aligned early binaries (`0.4992–0.5013`) lie **above** `0.24–0.42` and are symmetric (previous "agreement" comparing `chi_eff < -0.05` to `chi_eff < 0` is **withdrawn**).
   - **Revision-2 withdrawal:** the Revision-1 blanket conclusion that *"no single pure-PBH channel in this parametric model"* matches both `0.24–0.42` and positive skewness is **withdrawn** (it held only at the four scanned values `{0, 0.1, 0.3, 1.0}`). Our fine aligned early-binary scan (`facc in [0.030, 0.120]`, step `0.005`, `20M` trials/cfg) shows a matching band for `sigma_m = 0.4, maxwell_0.01` at **`facc in [0.065, 0.085]`** (including `0.070`: `0.3618`, `+0.4300`; `0.080`: `0.2893`, `+0.1739`) and at `sigma_m = 0.8` across `[0.040, 0.080]`, caused by the sharp $\Delta\ln M > 0.05$ alignment transition crossing the mass peak.

## Reproduction

Pure Python 3 standard library only (zero external packages):

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Verified byte-identical across two consecutive runs with **18/18 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `492c1e2b6eb6ddc541a3070e0fb8cf9d04960fbf8a5f1f741625126d205df53f`

## Repository Contents

- `proof.md` — full formula-by-formula audit, root-cause bug proof, fixed-$f_{\rm acc}$ & profile-KL early-binary tables, 8,192-cluster bootstrap/null tables, corrected GWTC-4.0 comparison + fine $f_{\rm acc}$ scan, and scope limits
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + 18/18 fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`
- `summary.json` — machine-readable summary of verified findings
- `log.md` — concise work and verification log
- `manifest.json` — SHA-256 manifest of top-level repo files
- `data/` — 27 deterministically compressed (`compresslevel=9`, `mtime=0`, `os=255`) artifacts (`problem.json.gz`, `solve.cpp.gz`, `solve_fixed.cpp.gz`, `solve_rev1.cpp.gz`, `solve_rev2.cpp.gz`, `fixed_0..15.json.gz`, `wave5_digest.json.gz`, `eb_iso_aligned.json.gz`, `eb_facc_scan.json.gz`, `eb_ref_grid.json.gz`, `cluster_conv_facc0.json.gz`, `cluster_conv_facc1.json.gz`) and `data/manifest.json`
