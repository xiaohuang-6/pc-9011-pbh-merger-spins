#!/usr/bin/env python3
"""Pure-stdlib verifier for PC-009011 (Spin distribution of merging PBHs).

Zero external dependencies; compatible with Python 3.6+.
Verifies:
  1. data/manifest.json SHA-256 digests and byte lengths for all 27 .gz artifacts.
  2. Strict RFC 8259 JSON parsing (rejects NaN / Infinity) across all .json.gz files.
  3. Independent GR/accretion invariants:
     - Bardeen (1970) ISCO, E_isco, L_isco, dchi/dlnM, RK4 vs analytic, dt/2,
       Thorne cap 0.998, AND exact closed-form Bardeen integral M*sqrt(r_isco)=const
       vs RK4 across [0, 0.99] x [0, 2.0].
     - Source audit confirming solve.cpp lacks the IEEE-754 cbrt guard and
       solve_fixed.cpp, solve_rev1.cpp, solve_rev2.cpp contain std::max(0.0, ...).
     - Barausse-Rezzolla (2009) final spin, Barausse-Morozova-Rezzolla (2012) E_rad,
       Campanelli+ (2007) / Lousto-Zlochower (2012) recoil kick, NR benchmarks,
       test-particle limits, and 20,000-binary random bound sweep.
     - Early-binary merger-rate mass scaling identity (Raidal et al. 2019).
  4. Full 16-task fixed_0..15.json.gz audit (192 configs x 2 channels x 2 weightings).
  5. Cross-check against wave5_digest.json.gz (original solve.cpp HPC archive).
  6. Revision-1 isotropic vs aligned early-binary comparison (eb_iso_aligned.json.gz):
     - Schema, conservation, bounds, JSD recomputation, facc=0 exact identity,
       isotropic symmetry, aligned spin-up, and cross-check vs wave5 aligned EB.
     - Noise-convolved N_3sigma at the SAME, exactly known f_acc (aligned, isotropic, null).
  7. Revision-1 high-cluster-count convergence audit (cluster_conv_facc{0,1}.json.gz):
     - M=8192 clusters/model, K=128 disjoint 64-cluster blocks, independent
       maxwell_0.01_null baseline (another 8192 clusters).
     - Whole-cluster block bootstrap 95% CIs (B=500, deterministic seed) and
       500-split disjoint-half permutation null (median & 95th percentile).
     - Strict resolution gate: reports LOWER LIMIT ONLY unless KL_obs > 3*KL_null_p95
       and bootstrap 2.5th percentile > KL_null_p95.
  8. Exact GWTC-4.0 chi_eff < 0 comparison across all channels (no definition mixing).
  9. Revision-2 fine early-binary f_acc scan (eb_facc_scan.json.gz):
     - 19 f_acc values in [0.030, 0.120] (step 0.005) x 2 sigma_m x 6 spin models.
     - Histogram skewness and frac(chi_eff < 0) consistency, cross-check at f_acc=0.100
       vs eb_iso_aligned, and GWTC-4.0 matching band (0.24 <= f_lt0 <= 0.42, skew > 0).
 10. Revision-2 profile-KL early-binary thresholds (eb_ref_grid.json.gz):
     - 152 maxwell_0.01 reference f_acc_ref values in [0, 2.0] (sigma_m=0.4, aligned
       and isotropic), cross-checked at {0, 0.1, 0.3, 1.0} vs eb_iso_aligned.
     - Minimizes KL(P_{model,f_acc}*G || P_{m0.01,f_acc_ref}*G) over f_acc_ref, with
       strict 3x cross-run null gate (reports LOWER_LIMIT_ONLY where unresolved).
 11. Runs 18 fail-closed in-memory tamper tests (must reject every perturbation).
"""
import copy
import gzip
import hashlib
import json
import math
import os
import random

PI = math.pi
A_THORNE = 0.998
SPIN_MODELS = ["maxwell_0.01", "maxwell_0.05", "maxwell_0.1", "maxwell_0.2", "maxwell_0.4", "uniform_0_1"]
VESCS = [10, 30, 100, 300]
FACCS = [0.0, 0.1, 0.3, 1.0]
SIGMAS = [0.4, 0.8]
SIGMA_MEAS = (0.02, 0.05, 0.10)
NULL_MULT_GATE = 3.0
BOOT_B = 500
NULL_PERM_B = 500


def cbrt(x):
    if x == 0.0:
        return 0.0
    if x > 0.0:
        return x ** (1.0 / 3.0)
    return -((-x) ** (1.0 / 3.0))


def r_isco(a):
    z1 = 1.0 + cbrt(1.0 - a * a) * (cbrt(1.0 + a) + cbrt(1.0 - a))
    z2 = math.sqrt(3.0 * a * a + z1 * z1)
    disc = max(0.0, (3.0 - z1) * (3.0 + z1 + 2.0 * z2))
    return 3.0 + z2 - math.sqrt(disc)


def e_isco(a):
    return math.sqrt(1.0 - 2.0 / (3.0 * r_isco(a)))


def l_isco(a):
    return 2.0 / (3.0 * math.sqrt(3.0)) * (1.0 + 2.0 * math.sqrt(3.0 * r_isco(a) - 2.0))


def dchi_dlnm(c):
    if c >= A_THORNE:
        return 0.0
    return l_isco(c) / e_isco(c) - 2.0 * c


def bardeen_rk4(chi0, dlnm, mult=1, cap=A_THORNE):
    if dlnm <= 0.0:
        return chi0
    n = max(8, int(dlnm * 200)) * mult
    h = dlnm / n
    c = chi0
    for _ in range(n):
        k1 = dchi_dlnm(c)
        k2 = dchi_dlnm(min(cap, c + 0.5 * h * k1))
        k3 = dchi_dlnm(min(cap, c + 0.5 * h * k2))
        k4 = dchi_dlnm(min(cap, c + h * k3))
        c = min(cap, c + h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4))
    return c


def bardeen_exact(chi0, dlnm, cap=A_THORNE):
    if dlnm <= 0.0 or chi0 >= cap:
        return chi0
    r_cap = r_isco(cap)
    r = r_isco(chi0) * math.exp(-2.0 * dlnm)
    if r <= r_cap:
        return cap
    a = math.sqrt(r) * (4.0 - math.sqrt(max(0.0, 3.0 * r - 2.0))) / 3.0
    return min(cap, max(chi0, a))


def bardeen_analytic(m_ratio):
    if m_ratio >= math.sqrt(6.0):
        return 1.0
    return math.sqrt(2.0 / 3.0) / m_ratio * (4.0 - math.sqrt(18.0 / (m_ratio * m_ratio) - 2.0))


def merge_fit(m1, m2, c1, c2, phase):
    if m2 > m1:
        m1, m2 = m2, m1
        c1, c2 = c2, c1
    q = m2 / m1
    nu = q / ((1.0 + q) * (1.0 + q))
    a1 = math.sqrt(c1[0] * c1[0] + c1[1] * c1[1] + c1[2] * c1[2])
    a2 = math.sqrt(c2[0] * c2[0] + c2[1] * c2[1] + c2[2] * c2[2])
    cb = c1[2] / a1 if a1 > 0.0 else 0.0
    cg = c2[2] / a2 if a2 > 0.0 else 0.0
    ca = (c1[0] * c2[0] + c1[1] * c2[1] + c1[2] * c2[2]) / (a1 * a2) if (a1 > 0.0 and a2 > 0.0) else 0.0
    s4, s5, t0, t2, t3 = -0.1229, 0.4537, -2.8904, -3.5171, 2.5763
    q2 = q * q
    ell = (
        s4 / ((1.0 + q2) * (1.0 + q2)) * (a1 * a1 + a2 * a2 * q2 * q2 + 2.0 * a1 * a2 * q2 * ca)
        + (s5 * nu + t0 + 2.0) / (1.0 + q2) * (a1 * cb + a2 * q2 * cg)
        + 2.0 * math.sqrt(3.0) + t2 * nu + t3 * nu * nu
    )
    denom = (1.0 + q) * (1.0 + q)
    af = (
        (c1[0] + c2[0] * q2) / denom,
        (c1[1] + c2[1] * q2) / denom,
        (c1[2] + c2[2] * q2 + ell * q) / denom,
    )
    chif = min(A_THORNE, math.sqrt(af[0] * af[0] + af[1] * af[1] + af[2] * af[2]))
    at = max(-A_THORNE, min(A_THORNE, (c1[2] + q2 * c2[2]) / denom))
    a = abs(at)
    z1 = 1.0 + cbrt(1.0 - a * a) * (cbrt(1.0 + a) + cbrt(1.0 - a))
    z2 = math.sqrt(3.0 * a * a + z1 * z1)
    disc = max(0.0, (3.0 - z1) * (3.0 + z1 + 2.0 * z2))
    r = 3.0 + z2 + (-1.0 if at >= 0.0 else 1.0) * math.sqrt(disc)
    ei = math.sqrt(1.0 - 2.0 / (3.0 * r))
    p0, p1 = 0.04827, 0.01707
    erad = (1.0 - ei) * nu + 4.0 * nu * nu * (4.0 * p0 + 16.0 * p1 * at * (at + 1.0) + ei - 1.0)
    mf = (m1 + m2) * (1.0 - erad)
    A, B, H, xi = 1.2e4, -0.93, 6.9e3, 145.0 * PI / 180.0
    V11, VA, VB, VC = 3677.76, 2481.21, 1792.45, 1506.52
    eta = nu
    vm = A * eta * eta * (1.0 - q) / (1.0 + q) * (1.0 + B * eta)
    vperp = H * eta * eta / (1.0 + q) * (c1[2] - q * c2[2])
    spar = 2.0 * (c1[2] + q2 * c2[2]) / denom
    dx, dy = c1[0] - q * c2[0], c1[1] - q * c2[1]
    dperp = math.sqrt(dx * dx + dy * dy)
    vpar = 16.0 * eta * eta / (1.0 + q) * (V11 + VA * spar + VB * spar * spar + VC * spar * spar * spar) * dperp * math.cos(phase)
    vx = vm + vperp * math.cos(xi)
    vy = vperp * math.sin(xi)
    vk = math.sqrt(vx * vx + vy * vy + vpar * vpar)
    return mf, chif, vk, erad


def strict_json_loads(text):
    def bad_const(c):
        raise ValueError("Non-RFC8259 JSON constant rejected: " + c)
    return json.loads(text, parse_constant=bad_const)


def jsd_hist(p_hist, np_tot, q_hist, nq_tot):
    d = 0.0
    for pi, qi in zip(p_hist, q_hist):
        a = pi / np_tot
        b = qi / nq_tot
        m = 0.5 * (a + b)
        if a > 0.0:
            d += 0.5 * a * math.log(a / m)
        if b > 0.0:
            d += 0.5 * b * math.log(b / m)
    return max(0.0, d)


def gauss_matrix(n, sigma):
    bw = 2.0 / n
    centers = [-1.0 + (i + 0.5) * bw for i in range(n)]
    inv = 1.0 / (sigma * math.sqrt(2.0 * PI))
    return [[math.exp(-0.5 * ((ci - cj) / sigma) ** 2) * inv * bw for cj in centers] for ci in centers]


def conv_raw(hist, G):
    return [sum(h * g for h, g in zip(hist, row)) for row in G]


def norm_prob(vec):
    z = sum(vec)
    return [max(x / z, 1e-300) for x in vec]


def kl_prob(p, q):
    return sum(a * math.log(a / b) for a, b in zip(p, q) if a > 0.0)


def pct(arr, q):
    s = sorted(arr)
    idx = (len(s) - 1) * q
    lo = int(idx)
    hi = min(lo + 1, len(s) - 1)
    return s[lo] + (s[hi] - s[lo]) * (idx - lo)


def check_manifest(data_dir, manifest):
    if manifest.get("schema") != "pc-data-manifest-v1":
        raise ValueError("Bad manifest schema")
    files = manifest["files"]
    actual_gz = sorted(fn for fn in os.listdir(data_dir) if fn.endswith(".gz"))
    if actual_gz != sorted(files.keys()):
        raise ValueError("Manifest file list mismatch")
    if len(files) != manifest["file_count"]:
        raise ValueError("Manifest file_count mismatch")
    for fn, meta in sorted(files.items()):
        comp = open(os.path.join(data_dir, fn), "rb").read()
        if len(comp) != meta["compressed_bytes"]:
            raise ValueError("Compressed size mismatch: " + fn)
        if hashlib.sha256(comp).hexdigest() != meta["compressed_sha256"]:
            raise ValueError("Compressed SHA-256 mismatch: " + fn)
        raw = gzip.decompress(comp)
        if len(raw) != meta["uncompressed_bytes"]:
            raise ValueError("Uncompressed size mismatch: " + fn)
        if hashlib.sha256(raw).hexdigest() != meta["uncompressed_sha256"]:
            raise ValueError("Uncompressed SHA-256 mismatch: " + fn)


def check_physics(cap=A_THORNE):
    assert abs(r_isco(0.0) - 6.0) < 1e-14
    assert abs(e_isco(0.0) - math.sqrt(8.0 / 9.0)) < 1e-14
    assert abs(l_isco(0.0) - 2.0 * math.sqrt(3.0)) < 1e-14
    assert abs(dchi_dlnm(0.0) - math.sqrt(13.5)) < 1e-13

    max_err_an = 0.0
    max_err_dt2 = 0.0
    for dl in [0.01, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1.0, 2.0]:
        r1 = bardeen_rk4(0.0, dl, mult=1, cap=cap)
        r2 = bardeen_rk4(0.0, dl, mult=2, cap=cap)
        an = min(cap, bardeen_analytic(math.exp(dl)))
        max_err_an = max(max_err_an, abs(r1 - an))
        max_err_dt2 = max(max_err_dt2, abs(r1 - r2))
    if max_err_an > 1e-8 or max_err_dt2 > 1e-8:
        raise ValueError("Bardeen RK4 mismatch")

    max_exact_rk4 = 0.0
    for c0 in (0.0, 1e-4, 0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99):
        for dl in (0.0, 1e-4, 0.01, 0.05, 0.1, 0.3, 0.5, 0.8, 1.0, 1.5, 2.0):
            rk = bardeen_rk4(c0, dl, mult=1, cap=cap)
            ex = bardeen_exact(c0, dl, cap=cap)
            max_exact_rk4 = max(max_exact_rk4, abs(rk - ex))
    if max_exact_rk4 > 2e-9:
        raise ValueError("Bardeen exact vs RK4 mismatch: %.3e" % max_exact_rk4)

    c_cap = bardeen_exact(0.0, math.log(math.sqrt(6.0)), cap=cap)
    if abs(c_cap - A_THORNE) > 1e-12:
        raise ValueError("Thorne cap violated: %.6f" % c_cap)

    for i in range(1, 5000):
        a = i * 1e-10
        r = r_isco(a)
        if not (math.isfinite(r) and 5.999 < r <= 6.0001):
            raise ValueError("r_isco unstable near a=%.3e" % a)

    mf0, cf0, vk0, er0 = merge_fit(1.0, 1.0, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0), 0.0)
    assert abs(cf0 - 0.68646) < 1e-4 and abs(er0 - 0.04827) < 1e-4 and vk0 == 0.0
    _, cfa, _, era = merge_fit(1.0, 1.0, (0.0, 0.0, 0.9), (0.0, 0.0, 0.9), 0.0)
    assert abs(cfa - 0.93675) < 1e-4 and abs(era - 0.09282) < 1e-4
    vmax = max(merge_fit(1.0, 1.0, (0.9, 0.0, 0.0), (-0.9, 0.0, 0.0), k * PI / 180.0)[2] for k in range(360))
    assert abs(vmax - 3309.98) < 0.5
    _, cf05, vk05, _ = merge_fit(1.0, 0.5, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0), 0.0)
    assert abs(cf05 - 0.62439) < 1e-4 and abs(vk05 - 156.71) < 0.1
    _, cftp, _, ertp = merge_fit(1.0, 1e-6, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0), 0.0)
    assert abs(cftp / 1e-6 - 2.0 * math.sqrt(3.0)) < 1e-4
    assert abs(ertp / 1e-6 - (1.0 - math.sqrt(8.0 / 9.0))) < 1e-4

    rng = random.Random(20269011)
    max_vk = 0.0
    max_er = 0.0
    for _ in range(20000):
        q = 10.0 ** (-4.0 * rng.random())
        vecs = []
        for _k in range(2):
            z = 2.0 * rng.random() - 1.0
            ph = 2.0 * PI * rng.random()
            s = math.sqrt(max(0.0, 1.0 - z * z))
            a = A_THORNE * rng.random()
            vecs.append((a * s * math.cos(ph), a * s * math.sin(ph), a * z))
        c1, c2 = vecs
        mf, cf, vk, er = merge_fit(1.0, q, c1, c2, 2.0 * PI * rng.random())
        ceff = (c1[2] + q * c2[2]) / (1.0 + q)
        p1 = math.sqrt(c1[0] * c1[0] + c1[1] * c1[1])
        p2 = math.sqrt(c2[0] * c2[0] + c2[1] * c2[1])
        chip = max(p1, (4.0 * q + 3.0) * q / (4.0 + 3.0 * q) * p2)
        if not (0.0 < mf < 1.0 + q and 0.0 <= cf <= A_THORNE and vk >= 0.0 and 0.0 < er < 0.2):
            raise ValueError("Remnant bound violation")
        if not (-A_THORNE <= ceff <= A_THORNE and 0.0 <= chip <= A_THORNE):
            raise ValueError("Effective spin bound violation")
        if vk > max_vk:
            max_vk = vk
        if er > max_er:
            max_er = er

    max_rate_err = 0.0
    for _ in range(2000):
        m1 = math.exp(rng.uniform(0.0, 6.0))
        m2 = math.exp(rng.uniform(0.0, 6.0))
        M = m1 + m2
        eta = m1 * m2 / (M * M)
        lhs = (eta ** (-34.0 / 37.0)) * (M ** (-32.0 / 37.0))
        rhs = (M ** (36.0 / 37.0)) * ((m1 * m2) ** (3.0 / 37.0)) / (m1 * m2)
        max_rate_err = max(max_rate_err, abs(lhs - rhs) / lhs)
    assert max_rate_err < 1e-13

    return {
        "bardeen_max_err_analytic": max_err_an,
        "bardeen_max_err_dt2": max_err_dt2,
        "bardeen_exact_vs_rk4": max_exact_rk4,
        "nr_q1_nonspin_chif": cf0,
        "nr_q1_nonspin_erad": er0,
        "nr_superkick_vmax": vmax,
        "fuzz_max_vk": max_vk,
        "fuzz_max_erad": max_er,
        "rate_identity_max_rel_err": max_rate_err,
    }


def check_fixed_grid(fixed_tasks):
    if len(fixed_tasks) != 16:
        raise ValueError("Expected 16 fixed tasks")
    eb_lookup = {}
    cl_ret_lookup = {}
    tail_iw_total = 0
    total_raw_eb = 0
    total_raw_cl = 0
    min_neff_ratio_eb = 1.0
    min_neff_ratio_cl = 1.0
    max_hist_sum_rel = 0.0
    max_mean_hist_diff = 0.0
    max_jsd_diff = 0.0
    cl_lt0_vals = []

    for t in range(16):
        j = fixed_tasks[t]
        if j["problem"] != "PC-9011" or j["solver"] != "solve_fixed.cpp" or j["task"] != t or not j["final"]:
            raise ValueError("Bad header in fixed_%d" % t)
        vesc = VESCS[t % 4]
        facc = FACCS[(t // 4) % 4]
        ms = j["models"]
        if len(ms) != 12:
            raise ValueError("Expected 12 models in fixed_%d" % t)
        for idx, m in enumerate(ms):
            if m["vesc_kms"] != vesc or m["facc"] != facc:
                raise ValueError("Config mismatch in fixed_%d[%d]" % (t, idx))
            base = ms[idx - (idx % 6)]
            tail_iw_total += int(m["early_binary"]["tail_iw_count"])
            total_raw_eb += int(m["early_binary"]["raw_events"])
            total_raw_cl += int(m["cluster"]["raw_events"])
            cl_ret_lookup[(facc, m["sigma_m"], m["spin_model"], vesc)] = (
                m["cluster"]["retained"] / (m["cluster"]["retained"] + m["cluster"]["ejected"])
            )
            cl_lt0_vals.append(m["cluster"]["unweighted"]["frac_chieff_lt_0"])
            for ch in ("early_binary", "cluster"):
                cd = m[ch]
                if cd["nan_bad"] != 0:
                    raise ValueError("Non-zero nan_bad in fixed_%d %s" % (t, ch))
                raw_ev = cd["raw_events"]
                for wt in ("unweighted", "detection_weighted"):
                    s = cd[wt]
                    n = s["n"]
                    if not (math.isfinite(n) and n > 0.0):
                        raise ValueError("Invalid n in fixed_%d %s %s" % (t, ch, wt))
                    neff = s["neff_events"]
                    if not (math.isfinite(neff) and 0.0 < neff <= raw_ev * (1.0 + 1e-5)):
                        raise ValueError("Kish N_eff bound violated in fixed_%d %s %s" % (t, ch, wt))
                    if wt == "detection_weighted":
                        ratio = neff / raw_ev
                        if ch == "early_binary" and ratio < min_neff_ratio_eb:
                            min_neff_ratio_eb = ratio
                        if ch == "cluster" and ratio < min_neff_ratio_cl:
                            min_neff_ratio_cl = ratio
                    mc = s["mean_chieff"]
                    mac = s["mean_abs_chieff"]
                    sc = s["std_chieff"]
                    mc1 = s["mean_chi1"]
                    mq = s["mean_q"]
                    if not (-A_THORNE <= mc <= A_THORNE and 0.0 <= mac <= A_THORNE and abs(mc) <= mac + 1e-6):
                        raise ValueError("chi_eff moment bound violated")
                    if not (0.0 <= sc <= 1.0 and 0.0 <= mc1 <= A_THORNE and 0.0 < mq <= 1.0):
                        raise ValueError("std/chi1/q bound violated")
                    fg = s["frac_chieff_gt_0.1"]
                    fl5 = s["frac_chieff_lt_-0.05"]
                    fl0 = s["frac_chieff_lt_0"]
                    fc5 = s["frac_chi1_gt_0.5"]
                    if not (0.0 <= fg <= 1.0 and 0.0 <= fl5 <= fl0 + 1e-6 and fl0 <= 1.0 and 0.0 <= fc5 <= 1.0):
                        raise ValueError("Fraction ordering/bound violated")
                    for hk in ("hist_chieff", "hist_chi1", "hist_chi2", "hist_chip", "gen_primary", "count_vs_logMtot"):
                        h = s[hk]
                        if any(not math.isfinite(x) or x < 0.0 for x in h):
                            raise ValueError("Invalid bin in %s" % hk)
                        rel = abs(sum(h) - n) / n
                        if rel > 1e-4:
                            raise ValueError("Histogram sum mismatch %s" % hk)
                        if rel > max_hist_sum_rel:
                            max_hist_sum_rel = rel
                    hce = s["hist_chieff"]
                    nb = len(hce)
                    hmean = sum((-1.0 + (i + 0.5) * 2.0 / nb) * hce[i] for i in range(nb)) / n
                    md = abs(hmean - mc)
                    if md > 0.015:
                        raise ValueError("mean_chieff vs hist mismatch")
                    if md > max_mean_hist_diff:
                        max_mean_hist_diff = md
                    jsd_rep = s["JSD_chieff_vs_m001"]
                    if not (0.0 <= jsd_rep <= math.log(2.0) + 1e-6):
                        raise ValueError("JSD out of [0, ln 2]")
                    if m["spin_model"] == "maxwell_0.01" and abs(jsd_rep) > 1e-9:
                        raise ValueError("Baseline JSD != 0")
                    jsd_calc = jsd_hist(hce, n, base[ch][wt]["hist_chieff"], base[ch][wt]["n"])
                    jd = abs(jsd_calc - jsd_rep)
                    if jd > 2e-4:
                        raise ValueError("JSD mismatch")
                    if jd > max_jsd_diff:
                        max_jsd_diff = jd
                    if facc == 0.0 and wt == "unweighted" and abs(mc) > 0.01:
                        raise ValueError("facc=0 symmetry violated")
            eb_lookup[(facc, m["sigma_m"], m["spin_model"], vesc)] = m["early_binary"]["unweighted"]["mean_chieff"]

    for sig in SIGMAS:
        for sp in SPIN_MODELS:
            vals = [eb_lookup[(fa, sig, sp, 10)] for fa in FACCS]
            if not (vals[0] < vals[1] < vals[2] < vals[3]):
                raise ValueError("EB accretion monotonicity violated")
            for fa in FACCS:
                rvals = [cl_ret_lookup[(fa, sig, sp, v)] for v in VESCS]
                if not (rvals[0] <= rvals[1] < rvals[2] < rvals[3]):
                    raise ValueError("CL retention monotonicity violated")

    return {
        "total_raw_eb": total_raw_eb,
        "total_raw_cl": total_raw_cl,
        "tail_iw_total": tail_iw_total,
        "min_neff_ratio_eb_dw": min_neff_ratio_eb,
        "min_neff_ratio_cl_dw": min_neff_ratio_cl,
        "max_hist_sum_rel": max_hist_sum_rel,
        "max_mean_hist_diff": max_mean_hist_diff,
        "max_jsd_diff": max_jsd_diff,
        "cl_lt0_min": min(cl_lt0_vals),
        "cl_lt0_max": max(cl_lt0_vals),
    }


def check_wave5_crosscheck(fixed_tasks, wave5):
    s = wave5["summary"]
    if (s["total_configs"], s["eb_clean"], s["eb_nan"], s["cl_fully_clean"], s["cl_kl_only_nan"], s["cl_direct_nan"]) != (192, 192, 0, 99, 38, 55):
        raise ValueError("Unexpected wave5 NaN summary")
    max_eb_uw_ce = 0.0
    max_eb_uw_ace = 0.0
    max_eb_uw_f01 = 0.0
    max_cl_uw_ce = 0.0
    max_cl_uw_f01 = 0.0
    overflow_frac_r10 = None
    for t in range(16):
        for fm, wm in zip(fixed_tasks[t]["models"], wave5["shards"][t]["models"]):
            feb = fm["early_binary"]["unweighted"]
            web = wm["early_binary"]["unweighted"]
            d_ce = abs(feb["mean_chieff"] - web["mean_chieff"])
            d_ace = abs(feb["mean_abs_chieff"] - web["mean_abs_chieff"])
            d_f01 = abs(feb["frac_chieff_gt_0.1"] - web["frac_chieff_gt_0.1"])
            if d_ce > 0.025 or d_ace > 0.025 or d_f01 > 0.025:
                raise ValueError("Wave5 EB cross-check mismatch")
            max_eb_uw_ce = max(max_eb_uw_ce, d_ce)
            max_eb_uw_ace = max(max_eb_uw_ace, d_ace)
            max_eb_uw_f01 = max(max_eb_uw_f01, d_f01)
            wcl = wm["cluster"]
            fcl = fm["cluster"]["unweighted"]
            if wcl["status"] != "direct_nan":
                wc_uw = wcl["unweighted"]
                dc = abs(fcl["mean_chieff"] - wc_uw["mean_chieff"])
                df = abs(fcl["frac_chieff_gt_0.1"] - wc_uw["frac_chieff_gt_0.1"])
                if dc > 0.02 or df > 0.06:
                    raise ValueError("Wave5 CL cross-check mismatch")
                max_cl_uw_ce = max(max_cl_uw_ce, dc)
                max_cl_uw_f01 = max(max_cl_uw_f01, df)
            if t == 10 and fm["sigma_m"] == 0.8 and fm["spin_model"] == "maxwell_0.2":
                cdw = wcl["detection_weighted"]
                overflow_frac_r10 = cdw["count_vs_logMtot"][-1] / cdw["n"]
    assert overflow_frac_r10 is not None and overflow_frac_r10 > 0.99
    return {
        "max_eb_uw_mean_chieff_diff": max_eb_uw_ce,
        "max_eb_uw_mean_abs_diff": max_eb_uw_ace,
        "max_eb_uw_frac01_diff": max_eb_uw_f01,
        "max_cl_uw_mean_chieff_diff": max_cl_uw_ce,
        "max_cl_uw_frac01_diff": max_cl_uw_f01,
        "results10_dw_overflow_frac": overflow_frac_r10,
    }


def _check_uw_obj(obj, base_obj, ctx):
    if obj["nan_bad"] != 0:
        raise ValueError("Non-zero nan_bad in " + ctx)
    n = obj["n"]
    raw_ev = obj["raw_events"]
    if not (math.isfinite(n) and n > 0.0 and raw_ev > 0):
        raise ValueError("Invalid n/raw_events in " + ctx)
    for hk in ("hist_chieff", "hist_chi1"):
        h = obj[hk]
        if any(not math.isfinite(x) or x < 0.0 for x in h):
            raise ValueError("Invalid bin in %s %s" % (ctx, hk))
        if abs(sum(h) - n) / n > 1e-4:
            raise ValueError("Histogram sum mismatch in %s %s" % (ctx, hk))
    mc = obj["mean_chieff"]
    hce = obj["hist_chieff"]
    nb = len(hce)
    hmean = sum((-1.0 + (i + 0.5) * 2.0 / nb) * hce[i] for i in range(nb)) / n
    if abs(hmean - mc) > 0.015:
        raise ValueError("mean_chieff vs hist mismatch in " + ctx)
    if not (0.0 <= obj["frac_chieff_lt_-0.05"] <= obj["frac_chieff_lt_0"] + 1e-6 <= 1.0 + 1e-6):
        raise ValueError("Fraction ordering violated in " + ctx)
    jsd_calc = jsd_hist(hce, n, base_obj["hist_chieff"], base_obj["n"])
    if abs(jsd_calc - obj["JSD_chieff_vs_m001"]) > 2e-4:
        raise ValueError("JSD mismatch in " + ctx)


def check_eb_iso_aligned(eb_data, wave5, Gs):
    if eb_data.get("problem") != "PC-9011" or eb_data.get("solver") != "solve_rev1.cpp" or eb_data.get("mode") != "eb_compare":
        raise ValueError("Bad eb_iso_aligned header")
    ms = eb_data["models"]
    if len(ms) != 56:
        raise ValueError("Expected 56 models in eb_iso_aligned")
    by_key = {(m["facc"], m["sigma_m"], m["label"]): m for m in ms}
    if len(by_key) != 56:
        raise ValueError("Duplicate keys in eb_iso_aligned")
    max_w5_diff = 0.0
    iso_lt0_vals = []
    al_lt0_by_facc = {f: [] for f in FACCS}
    n3_table = {}
    tail_iw_tot = 0

    for m in ms:
        fa, sm, lab = m["facc"], m["sigma_m"], m["label"]
        base = by_key[(fa, sm, "maxwell_0.01")]
        tail_iw_tot += int(m["aligned"]["tail_iw_count"])
        for ori in ("aligned", "isotropic"):
            _check_uw_obj(m[ori], base[ori], "eb %g %g %s %s" % (fa, sm, lab, ori))
        al, iso = m["aligned"], m["isotropic"]
        if fa == 0.0:
            if al["hist_chieff"] != iso["hist_chieff"] or abs(al["mean_chieff"] - iso["mean_chieff"]) > 1e-12:
                raise ValueError("facc=0 aligned vs isotropic mismatch for %g %s" % (sm, lab))
        if abs(iso["mean_chieff"]) > 0.01:
            raise ValueError("Isotropic symmetry violated for %g %g %s: %.5f" % (fa, sm, lab, iso["mean_chieff"]))
        if not (0.495 < iso["frac_chieff_lt_0"] < 0.505):
            raise ValueError("Isotropic frac_chieff_lt_0 out of bounds for %g %g %s" % (fa, sm, lab))
        if lab != "maxwell_0.01_null":
            iso_lt0_vals.append(iso["frac_chieff_lt_0"])
            al_lt0_by_facc[fa].append(al["frac_chieff_lt_0"])
        if fa == 0.3 and sm == 0.4 and lab != "maxwell_0.01_null":
            if al["mean_chieff"] < 0.46 or al["frac_chieff_lt_0"] > 0.002:
                raise ValueError("Aligned facc=0.3 bound failed")
        if fa == 1.0 and sm == 0.4 and lab != "maxwell_0.01_null":
            if al["mean_chieff"] < 0.89 or al["frac_chieff_lt_0"] > 0.001:
                raise ValueError("Aligned facc=1.0 bound failed")

    # Cross-check aligned EB against high-precision wave5 digest
    for fa, t in ((0.0, 0), (0.1, 4), (0.3, 8), (1.0, 12)):
        for sm in (0.4, 0.8):
            wmap = {m["spin_model"]: m["early_binary"]["unweighted"] for m in wave5["shards"][t]["models"] if m["sigma_m"] == sm}
            for sp, web in wmap.items():
                d_ce = abs(by_key[(fa, sm, sp)]["aligned"]["mean_chieff"] - web["mean_chieff"])
                if d_ce > 0.005:
                    raise ValueError("eb_iso_aligned aligned vs wave5 mismatch: %g %g %s %.5f" % (fa, sm, sp, d_ce))
                max_w5_diff = max(max_w5_diff, d_ce)

    # Compute noise-convolved N_3sigma for sigma_m = 0.4 (aligned, isotropic, and null)
    for fa in FACCS:
        b_al = {s: norm_prob(conv_raw(by_key[(fa, 0.4, "maxwell_0.01")]["aligned"]["hist_chieff"], Gs[s])) for s in SIGMA_MEAS}
        b_is = {s: norm_prob(conv_raw(by_key[(fa, 0.4, "maxwell_0.01")]["isotropic"]["hist_chieff"], Gs[s])) for s in SIGMA_MEAS}
        for lab in ("maxwell_0.05", "maxwell_0.1", "maxwell_0.2", "uniform_0_1", "maxwell_0.01_null"):
            m = by_key[(fa, 0.4, lab)]
            n3_table[("aligned", fa, lab)] = {
                s: 4.5 / kl_prob(norm_prob(conv_raw(m["aligned"]["hist_chieff"], Gs[s])), b_al[s]) for s in SIGMA_MEAS
            }
            n3_table[("isotropic", fa, lab)] = {
                s: 4.5 / kl_prob(norm_prob(conv_raw(m["isotropic"]["hist_chieff"], Gs[s])), b_is[s]) for s in SIGMA_MEAS
            }

    # Verify isotropic shift at facc=0.3, maxwell_0.05, sigma_meas=0.05 (> 10x aligned)
    if n3_table[("isotropic", 0.3, "maxwell_0.05")][0.05] < 10.0 * n3_table[("aligned", 0.3, "maxwell_0.05")][0.05]:
        raise ValueError("Expected isotropic facc=0.3 maxwell_0.05 N_3sigma >> aligned")

    return {
        "max_wave5_aligned_diff": max_w5_diff,
        "tail_iw_total": tail_iw_tot,
        "iso_lt0_min": min(iso_lt0_vals),
        "iso_lt0_max": max(iso_lt0_vals),
        "al_lt0_ranges": {f: (min(v), max(v)) for f, v in al_lt0_by_facc.items()},
        "n3_table": n3_table,
    }


def classify_kl_row(kl_obs, kl_boot_lo, kl_boot_hi, kl_null_p95):
    resolved = (kl_obs > NULL_MULT_GATE * kl_null_p95) and (kl_boot_lo > kl_null_p95)
    if resolved:
        return {
            "status": "RESOLVED",
            "n3_obs": 4.5 / kl_obs,
            "n3_lo": 4.5 / kl_boot_hi,
            "n3_hi": 4.5 / kl_boot_lo,
            "ratio_obs_null95": kl_obs / kl_null_p95,
        }
    upper_kl = max(kl_boot_hi, kl_null_p95)
    return {
        "status": "LOWER_LIMIT_ONLY",
        "n3_obs": 4.5 / kl_obs,
        "n3_lower_limit": 4.5 / upper_kl,
        "ratio_obs_null95": kl_obs / kl_null_p95,
    }


def check_cluster_conv(cl_data, expected_facc, Gs):
    if cl_data.get("problem") != "PC-9011" or cl_data.get("solver") != "solve_rev1.cpp" or cl_data.get("mode") != "cluster_conv":
        raise ValueError("Bad cluster_conv header")
    if cl_data["vesc_kms"] != 300 or cl_data["facc"] != expected_facc or cl_data["sigma_m"] != 0.4:
        raise ValueError("Unexpected cluster_conv params")
    M = cl_data["clusters_per_model"]
    K = cl_data["nblocks"]
    if M != 8192 or K != 128 or cl_data["clusters_per_block"] != 64:
        raise ValueError("Unexpected cluster_conv M/K")
    ms = cl_data["models"]
    if len(ms) != 6:
        raise ValueError("Expected 6 models in cluster_conv")
    by_lab = {m["label"]: m for m in ms}
    req = ("maxwell_0.01", "maxwell_0.05", "maxwell_0.1", "maxwell_0.2", "uniform_0_1", "maxwell_0.01_null")
    if tuple(sorted(by_lab.keys())) != tuple(sorted(req)):
        raise ValueError("Missing labels in cluster_conv")

    total_raw = 0
    for lab in req:
        m = by_lab[lab]
        if m["clusters"] != M:
            raise ValueError("Cluster count mismatch for " + lab)
        _check_uw_obj(m["summary"], by_lab["maxwell_0.01"]["summary"], "cl_conv facc=%g %s" % (expected_facc, lab))
        if abs(m["summary"]["mean_chieff"]) > 0.01:
            raise ValueError("Cluster symmetry violated for " + lab)
        if not (0.495 < m["summary"]["frac_chieff_lt_0"] < 0.505):
            raise ValueError("Cluster frac_chieff_lt_0 out of bounds for " + lab)
        bns = m["block_n"]
        bhs = m["block_hist_chieff"]
        if len(bns) != K or len(bhs) != K:
            raise ValueError("Block count mismatch for " + lab)
        col_sum = [0.0] * 100
        for bn, bh in zip(bns, bhs):
            if len(bh) != 100 or any(x < 0 for x in bh):
                raise ValueError("Bad block histogram for " + lab)
            if abs(sum(bh) - bn) > 1e-6:
                raise ValueError("Block sum mismatch for " + lab)
            for j, x in enumerate(bh):
                col_sum[j] += x
        for j, (a, b) in enumerate(zip(col_sum, m["summary"]["hist_chieff"])):
            if abs(a - b) > 1e-6:
                raise ValueError("Block sum != total hist bin %d for %s" % (j, lab))
        total_raw += int(m["summary"]["raw_events"])

    # Whole-cluster bootstrap & disjoint-half same-model null (deterministic)
    rng = random.Random(20269011 + int(round(expected_facc * 100)))
    results = {}
    null_info = {}
    # Pre-generate shared permutation and bootstrap index tables for speed & exact determinism
    perms = []
    for _ in range(NULL_PERM_B):
        p = list(range(2 * K))
        rng.shuffle(p)
        perms.append((p[:K], p[K:]))
    boots = [([rng.randrange(K) for _ in range(K)], [rng.randrange(K) for _ in range(K)]) for _ in range(BOOT_B)]

    def sum_norm(vecs, idxs):
        tot = [sum(col) for col in zip(*(vecs[i] for i in idxs))]
        z = sum(tot)
        return [max(x / z, 1e-300) for x in tot]

    all_idx = list(range(K))
    for s in SIGMA_MEAS:
        G = Gs[s]
        bconv = {lab: [conv_raw(bh, G) for bh in by_lab[lab]["block_hist_chieff"]] for lab in req}
        p_b0 = sum_norm(bconv["maxwell_0.01"], all_idx)
        p_b1 = sum_norm(bconv["maxwell_0.01_null"], all_idx)
        kl_null_direct = kl_prob(p_b1, p_b0)
        pooled = bconv["maxwell_0.01"] + bconv["maxwell_0.01_null"]
        null_kls = [kl_prob(sum_norm(pooled, ib), sum_norm(pooled, ia)) for ia, ib in perms]
        null_med = pct(null_kls, 0.50)
        null_p95 = pct(null_kls, 0.95)
        null_info[s] = {
            "kl_direct": kl_null_direct,
            "n3_direct": 4.5 / kl_null_direct,
            "kl_perm_med": null_med,
            "kl_perm_p95": null_p95,
            "n3_perm_p95": 4.5 / null_p95,
        }
        for lab in ("maxwell_0.05", "maxwell_0.1", "maxwell_0.2", "uniform_0_1"):
            p_m = sum_norm(bconv[lab], all_idx)
            kl_obs = kl_prob(p_m, p_b0)
            bkls = [kl_prob(sum_norm(bconv[lab], ia), sum_norm(bconv["maxwell_0.01"], ib)) for ia, ib in boots]
            kl_lo, kl_hi = pct(bkls, 0.025), pct(bkls, 0.975)
            row = classify_kl_row(kl_obs, kl_lo, kl_hi, null_p95)
            row["kl_obs"] = kl_obs
            row["kl_lo"] = kl_lo
            row["kl_hi"] = kl_hi
            results[(lab, s)] = row

    return {
        "total_raw": total_raw,
        "m001_raw": int(by_lab["maxwell_0.01"]["summary"]["raw_events"]),
        "null_raw": int(by_lab["maxwell_0.01_null"]["summary"]["raw_events"]),
        "null_info": null_info,
        "results": results,
    }


def check_eb_facc_scan(scan_data, eb_data):
    if scan_data.get("problem") != "PC-9011" or scan_data.get("solver") != "solve_rev2.cpp" or scan_data.get("mode") != "eb_facc_scan":
        raise ValueError("Bad eb_facc_scan header")
    ms = scan_data["models"]
    expected_faccs = [round(i * 0.005, 4) for i in range(6, 25)]  # 0.030..0.120 (19)
    if len(ms) != len(expected_faccs) * 2 * len(SPIN_MODELS):
        raise ValueError("Unexpected eb_facc_scan model count")
    by_key = {(round(m["facc"], 4), m["sigma_m"], m["spin_model"]): m for m in ms}
    if len(by_key) != len(ms):
        raise ValueError("Duplicate keys in eb_facc_scan")
    eb_map = {(m["facc"], m["sigma_m"], m["label"]): m for m in eb_data["models"]}
    centers = [-1.0 + (i + 0.5) * 0.02 for i in range(100)]
    max_skew_diff = 0.0
    max_lt0_diff = 0.0
    max_eb_diff = 0.0
    matching = {}

    for fa in expected_faccs:
        for sm in SIGMAS:
            base = by_key[(fa, sm, "maxwell_0.01")]["aligned"]
            for sp in SPIN_MODELS:
                s = by_key[(fa, sm, sp)]["aligned"]
                _check_uw_obj(s, base, "eb_facc_scan %g %g %s" % (fa, sm, sp))
                h = s["hist_chieff"]
                n = s["n"]
                lt0_h = sum(h[:50]) / n
                dl0 = abs(lt0_h - s["frac_chieff_lt_0"])
                if dl0 > 1e-4:
                    raise ValueError("eb_facc_scan frac_chieff_lt_0 vs hist mismatch")
                max_lt0_diff = max(max_lt0_diff, dl0)
                mu = sum(c * x for c, x in zip(centers, h)) / n
                var = sum((c - mu) ** 2 * x for c, x in zip(centers, h)) / n
                sd = math.sqrt(max(0.0, var))
                sk_h = sum((c - mu) ** 3 * x for c, x in zip(centers, h)) / (n * sd ** 3)
                dsk = abs(sk_h - s["skew_chieff"])
                if dsk > 0.05:
                    raise ValueError("eb_facc_scan skew_chieff vs hist mismatch: %.4f" % dsk)
                max_skew_diff = max(max_skew_diff, dsk)
                if abs(fa - 0.1) < 1e-9:
                    d_eb = abs(s["mean_chieff"] - eb_map[(0.1, sm, sp)]["aligned"]["mean_chieff"])
                    if d_eb > 0.005:
                        raise ValueError("eb_facc_scan facc=0.100 vs eb_iso_aligned mismatch: %.5f" % d_eb)
                    max_eb_diff = max(max_eb_diff, d_eb)

    for sm in SIGMAS:
        for sp in SPIN_MODELS:
            hits = []
            for fa in expected_faccs:
                s = by_key[(fa, sm, sp)]["aligned"]
                if 0.24 <= s["frac_chieff_lt_0"] <= 0.42 and s["skew_chieff"] > 0.0:
                    hits.append((fa, s["frac_chieff_lt_0"], s["skew_chieff"], s["mean_chieff"]))
            matching[(sm, sp)] = hits

    # Verify reviewer-cited points (facc=0.070 and 0.080, sigma_m=0.4, maxwell_0.01) lie inside matching band
    hit_faccs = {h[0] for h in matching[(0.4, "maxwell_0.01")]}
    if 0.07 not in hit_faccs or 0.08 not in hit_faccs:
        raise ValueError("Expected facc=0.07 and 0.08 inside sigma_m=0.4 maxwell_0.01 matching band")

    return {
        "faccs": expected_faccs,
        "by_key": by_key,
        "matching": matching,
        "max_skew_diff": max_skew_diff,
        "max_lt0_diff": max_lt0_diff,
        "max_eb_diff": max_eb_diff,
    }


def profile_kl_min(p_model, ref_probs, ref_faccs, kl_fixed):
    best_kl = None
    best_f = None
    for rf, pq in zip(ref_faccs, ref_probs):
        k = kl_prob(p_model, pq)
        if best_kl is None or k < best_kl:
            best_kl = k
            best_f = rf
    if best_kl > kl_fixed + 1e-12:
        raise ValueError("Profile KL exceeds fixed-facc KL: %.6e > %.6e" % (best_kl, kl_fixed))
    return best_kl, best_f


def check_eb_profile_kl(eb_data, ref_data, Gs):
    if ref_data.get("problem") != "PC-9011" or ref_data.get("solver") != "solve_rev2.cpp" or ref_data.get("mode") != "eb_ref_grid":
        raise ValueError("Bad eb_ref_grid header")
    if ref_data.get("sigma_m") != 0.4 or ref_data.get("spin_model") != "maxwell_0.01":
        raise ValueError("Unexpected eb_ref_grid params")
    refs = ref_data["refs"]
    if len(refs) != 152:
        raise ValueError("Expected 152 ref grid points")
    rfaccs = [round(r["facc_ref"], 4) for r in refs]
    if rfaccs != sorted(set(rfaccs)) or rfaccs[0] != 0.0 or rfaccs[-1] != 2.0:
        raise ValueError("Bad eb_ref_grid facc_ref ordering/bounds")

    ref_map = {}
    base_al = refs[0]["aligned"]
    base_is = refs[0]["isotropic"]
    for r, rf in zip(refs, rfaccs):
        ref_map[rf] = r
        _check_uw_obj(r["aligned"], base_al, "eb_ref_grid %g aligned" % rf)
        _check_uw_obj(r["isotropic"], base_is, "eb_ref_grid %g isotropic" % rf)
        if rf == 0.0:
            if r["aligned"]["hist_chieff"] != r["isotropic"]["hist_chieff"] or abs(r["aligned"]["mean_chieff"] - r["isotropic"]["mean_chieff"]) > 1e-12:
                raise ValueError("eb_ref_grid facc_ref=0 aligned vs isotropic mismatch")
        if abs(r["isotropic"]["mean_chieff"]) > 0.01:
            raise ValueError("eb_ref_grid isotropic symmetry violated at %g" % rf)
        if not (0.495 < r["isotropic"]["frac_chieff_lt_0"] < 0.505):
            raise ValueError("eb_ref_grid isotropic frac_chieff_lt_0 out of bounds at %g" % rf)

    eb_map = {(m["facc"], m["sigma_m"], m["label"]): m for m in eb_data["models"]}
    max_eb_diff = 0.0
    for fa in FACCS:
        for ori in ("aligned", "isotropic"):
            d = abs(ref_map[fa][ori]["mean_chieff"] - eb_map[(fa, 0.4, "maxwell_0.01")][ori]["mean_chieff"])
            if d > 0.005:
                raise ValueError("eb_ref_grid vs eb_iso_aligned mismatch at facc=%g %s: %.5f" % (fa, ori, d))
            max_eb_diff = max(max_eb_diff, d)

    ref_probs = {
        ori: {s: [norm_prob(conv_raw(r[ori]["hist_chieff"], Gs[s])) for r in refs] for s in SIGMA_MEAS}
        for ori in ("aligned", "isotropic")
    }
    null_info = {}
    rows = {}
    for ori in ("isotropic", "aligned"):
        for fa in FACCS:
            ri = rfaccs.index(fa)
            bf = {s: norm_prob(conv_raw(eb_map[(fa, 0.4, "maxwell_0.01")][ori]["hist_chieff"], Gs[s])) for s in SIGMA_MEAS}
            bn = {s: norm_prob(conv_raw(eb_map[(fa, 0.4, "maxwell_0.01_null")][ori]["hist_chieff"], Gs[s])) for s in SIGMA_MEAS}
            null_info[(ori, fa)] = {}
            for s in SIGMA_MEAS:
                kl_int = kl_prob(bn[s], bf[s])
                kl_x1 = kl_prob(bf[s], ref_probs[ori][s][ri])
                kl_x2 = kl_prob(bn[s], ref_probs[ori][s][ri])
                kl_nmax = max(kl_int, kl_x1, kl_x2)
                null_info[(ori, fa)][s] = {"kl_null_max": kl_nmax, "n3_null_max": 4.5 / kl_nmax}
            for lab in ("maxwell_0.05", "maxwell_0.1", "maxwell_0.2", "uniform_0_1", "maxwell_0.01_null"):
                for s in SIGMA_MEAS:
                    pm = norm_prob(conv_raw(eb_map[(fa, 0.4, lab)][ori]["hist_chieff"], Gs[s]))
                    kl_fix = kl_prob(pm, bf[s])
                    kl_fix_grid = kl_prob(pm, ref_probs[ori][s][ri])
                    kl_prof, f_star = profile_kl_min(pm, ref_probs[ori][s], rfaccs, kl_fix_grid)
                    if lab != "maxwell_0.01_null" and f_star >= rfaccs[-1]:
                        raise ValueError("Profile minimum hit upper boundary for %s %g %s %.2f" % (ori, fa, lab, s))
                    if lab == "maxwell_0.01_null" and abs(f_star - fa) > 1e-9:
                        raise ValueError("Null minimum shifted off facc: %s %g %.2f -> %g" % (ori, fa, s, f_star))
                    kn = null_info[(ori, fa)][s]["kl_null_max"]
                    ratio_null = kl_prof / kn
                    resolved = (lab == "maxwell_0.01_null") or (ratio_null > NULL_MULT_GATE)
                    rows[(ori, fa, lab, s)] = {
                        "n3_fixed": 4.5 / kl_fix,
                        "n3_prof": 4.5 / kl_prof,
                        "kl_prof": kl_prof,
                        "f_star": f_star,
                        "ratio_null": ratio_null,
                        "status": "RESOLVED" if resolved else "LOWER_LIMIT_ONLY",
                        "n3_lower_limit": 4.5 / (NULL_MULT_GATE * kn),
                    }

    # Verify isotropic degeneracy amplification at facc=0 and facc=0.1 (maxwell_0.05, sigma_meas=0.05)
    if rows[("isotropic", 0.0, "maxwell_0.05", 0.05)]["n3_prof"] < 100.0 * rows[("isotropic", 0.0, "maxwell_0.05", 0.05)]["n3_fixed"]:
        raise ValueError("Expected strong profile-KL degeneracy at facc=0 isotropic maxwell_0.05")
    if rows[("isotropic", 0.1, "maxwell_0.05", 0.05)]["n3_prof"] < 20.0 * rows[("isotropic", 0.1, "maxwell_0.05", 0.05)]["n3_fixed"]:
        raise ValueError("Expected strong profile-KL degeneracy at facc=0.1 isotropic maxwell_0.05")

    return {
        "nref": len(refs),
        "max_eb_diff": max_eb_diff,
        "null_info": null_info,
        "rows": rows,
    }


def run_tamper_tests(data_dir, manifest, fixed_tasks, wave5, eb_data, cl1_data, scan_data, ref_data, Gs):
    def expect_fail(name, fn):
        try:
            fn()
        except Exception:
            return True
        raise AssertionError("TAMPER TEST FAILED TO REJECT: " + name)

    tests = []

    def t1():
        m = copy.deepcopy(manifest)
        k = sorted(m["files"].keys())[0]
        h = m["files"][k]["compressed_sha256"]
        m["files"][k]["compressed_sha256"] = ("0" if h[0] != "0" else "1") + h[1:]
        check_manifest(data_dir, m)
    tests.append(("manifest_sha256_corrupt", t1))

    def t2():
        fx = copy.deepcopy(fixed_tasks)
        fx[0]["models"][0]["early_binary"]["unweighted"]["mean_chieff"] += 0.05
        check_fixed_grid(fx)
    tests.append(("mean_chieff_hist_mismatch", t2))

    def t3():
        fx = copy.deepcopy(fixed_tasks)
        s = fx[4]["models"][0]["early_binary"]["unweighted"]
        s["frac_chieff_lt_-0.05"] = s["frac_chieff_lt_0"] + 0.02
        check_fixed_grid(fx)
    tests.append(("fraction_ordering_violation", t3))

    def t4():
        fx = copy.deepcopy(fixed_tasks)
        fx[0]["models"][0]["cluster"]["unweighted"]["hist_chieff"][50] += 1e6
        check_fixed_grid(fx)
    tests.append(("hist_sum_conservation_break", t4))

    def t5():
        fx = copy.deepcopy(fixed_tasks)
        cd = fx[12]["models"][0]["early_binary"]
        cd["detection_weighted"]["neff_events"] = cd["raw_events"] * 1.1
        check_fixed_grid(fx)
    tests.append(("kish_neff_bound_violation", t5))

    def t6():
        fx = copy.deepcopy(fixed_tasks)
        fx[0]["models"][2]["early_binary"]["unweighted"]["JSD_chieff_vs_m001"] += 0.02
        check_fixed_grid(fx)
    tests.append(("jsd_recomputation_mismatch", t6))

    def t7():
        strict_json_loads('{"x": NaN}')
    tests.append(("strict_rfc8259_nan_reject", t7))

    def t8():
        fx = copy.deepcopy(fixed_tasks)
        fx[3]["models"][0]["cluster"]["retained"] = 1.0
        check_fixed_grid(fx)
    tests.append(("cluster_retention_monotonicity", t8))

    def t9():
        fx = copy.deepcopy(fixed_tasks)
        fx[0]["models"][5]["early_binary"]["unweighted"]["mean_abs_chieff"] = 0.999
        check_fixed_grid(fx)
    tests.append(("thorne_spin_bound_violation", t9))

    def t10():
        w = copy.deepcopy(wave5)
        w["shards"][0]["models"][2]["early_binary"]["unweighted"]["mean_chieff"] += 0.08
        check_wave5_crosscheck(fixed_tasks, w)
    tests.append(("wave5_hpc_crosscheck_mismatch", t10))

    def t11():
        eb = copy.deepcopy(eb_data)
        for m in eb["models"]:
            if m["facc"] == 0.3 and m["sigma_m"] == 0.4 and m["label"] == "maxwell_0.05":
                m["isotropic"]["mean_chieff"] = 0.08
        check_eb_iso_aligned(eb, wave5, Gs)
    tests.append(("eb_isotropic_symmetry_violation", t11))

    def t12():
        eb = copy.deepcopy(eb_data)
        for m in eb["models"]:
            if m["facc"] == 0.0 and m["sigma_m"] == 0.4 and m["label"] == "maxwell_0.05":
                m["isotropic"]["hist_chieff"][50] += 10.0
        check_eb_iso_aligned(eb, wave5, Gs)
    tests.append(("eb_facc0_al_iso_mismatch", t12))

    def t13():
        # Null threshold gate must reject calling an unresolved signal RESOLVED
        r = classify_kl_row(kl_obs=1.2e-4, kl_boot_lo=0.9e-4, kl_boot_hi=2.5e-4, kl_null_p95=1.0e-4)
        if r["status"] != "RESOLVED":
            raise ValueError("Correctly gated as LOWER_LIMIT_ONLY")
    tests.append(("cluster_null_threshold_gate", t13))

    def t14():
        cl = copy.deepcopy(cl1_data)
        cl["models"][0]["block_hist_chieff"][0][50] += 1000
        check_cluster_conv(cl, 1.0, Gs)
    tests.append(("cluster_conv_block_sum_mismatch", t14))

    def t15():
        sc = copy.deepcopy(scan_data)
        for m in sc["models"]:
            if abs(m["facc"] - 0.1) < 1e-9 and m["sigma_m"] == 0.4 and m["spin_model"] == "maxwell_0.01":
                m["aligned"]["mean_chieff"] += 0.01
        check_eb_facc_scan(sc, eb_data)
    tests.append(("eb_facc_scan_crosscheck_mismatch", t15))

    def t16():
        sc = copy.deepcopy(scan_data)
        sc["models"][0]["aligned"]["skew_chieff"] += 0.2
        check_eb_facc_scan(sc, eb_data)
    tests.append(("eb_facc_scan_skew_mismatch", t16))

    def t17():
        rf = copy.deepcopy(ref_data)
        rf["refs"][0]["isotropic"]["hist_chieff"][50] += 10.0
        check_eb_profile_kl(eb_data, rf, Gs)
    tests.append(("eb_ref_grid_facc0_identity_break", t17))

    def t18():
        profile_kl_min([0.5, 0.5], [[0.9, 0.1]], [0.0], kl_fixed=0.01)
    tests.append(("eb_profile_kl_bound_violation", t18))

    passed = 0
    for name, fn in tests:
        if expect_fail(name, fn):
            passed += 1
    return passed, len(tests), [n for n, _ in tests]


def main():
    repo_dir = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(repo_dir, "data")
    manifest = strict_json_loads(open(os.path.join(data_dir, "manifest.json"), "r", encoding="utf-8").read())
    check_manifest(data_dir, manifest)

    fixed_tasks = []
    for t in range(16):
        raw = gzip.decompress(open(os.path.join(data_dir, "fixed_%d.json.gz" % t), "rb").read()).decode("utf-8")
        fixed_tasks.append(strict_json_loads(raw))
    wave5 = strict_json_loads(gzip.decompress(open(os.path.join(data_dir, "wave5_digest.json.gz"), "rb").read()).decode("utf-8"))
    eb_data = strict_json_loads(gzip.decompress(open(os.path.join(data_dir, "eb_iso_aligned.json.gz"), "rb").read()).decode("utf-8"))
    cl0_data = strict_json_loads(gzip.decompress(open(os.path.join(data_dir, "cluster_conv_facc0.json.gz"), "rb").read()).decode("utf-8"))
    cl1_data = strict_json_loads(gzip.decompress(open(os.path.join(data_dir, "cluster_conv_facc1.json.gz"), "rb").read()).decode("utf-8"))
    scan_data = strict_json_loads(gzip.decompress(open(os.path.join(data_dir, "eb_facc_scan.json.gz"), "rb").read()).decode("utf-8"))
    ref_data = strict_json_loads(gzip.decompress(open(os.path.join(data_dir, "eb_ref_grid.json.gz"), "rb").read()).decode("utf-8"))

    s_orig = gzip.decompress(open(os.path.join(data_dir, "solve.cpp.gz"), "rb").read()).decode("utf-8")
    s_fix = gzip.decompress(open(os.path.join(data_dir, "solve_fixed.cpp.gz"), "rb").read()).decode("utf-8")
    s_rev1 = gzip.decompress(open(os.path.join(data_dir, "solve_rev1.cpp.gz"), "rb").read()).decode("utf-8")
    s_rev2 = gzip.decompress(open(os.path.join(data_dir, "solve_rev2.cpp.gz"), "rb").read()).decode("utf-8")
    assert "std::sqrt((3 - z1)" in s_orig
    assert "std::max(0.0, (3 - z1)" in s_fix
    assert "std::max(0.0, (3 - z1)" in s_rev1
    assert "std::max(0.0, (3 - z1)" in s_rev2
    assert "(!isotropic && al1)" in s_rev1
    assert "(!isotropic && al1)" in s_rev2
    assert "run_eb_facc_scan" in s_rev2 and "run_eb_ref_grid" in s_rev2

    Gs = {s: gauss_matrix(100, s) for s in SIGMA_MEAS}
    phys = check_physics()
    grid = check_fixed_grid(fixed_tasks)
    xchk = check_wave5_crosscheck(fixed_tasks, wave5)
    eb_res = check_eb_iso_aligned(eb_data, wave5, Gs)
    cl0_res = check_cluster_conv(cl0_data, 0.0, Gs)
    cl1_res = check_cluster_conv(cl1_data, 1.0, Gs)
    scan_res = check_eb_facc_scan(scan_data, eb_data)
    prof_res = check_eb_profile_kl(eb_data, ref_data, Gs)
    t_pass, t_tot, t_names = run_tamper_tests(data_dir, manifest, fixed_tasks, wave5, eb_data, cl1_data, scan_data, ref_data, Gs)

    print("PC-009011 VERIFICATION: PASS")
    print("manifest_files=%d (all SHA-256 + byte lengths verified; strict RFC 8259 JSON)" % manifest["file_count"])
    print("physics_bardeen: max_err_analytic=%.3e max_err_dt2=%.3e exact_vs_rk4=%.3e thorne_cap=0.998" % (
        phys["bardeen_max_err_analytic"], phys["bardeen_max_err_dt2"], phys["bardeen_exact_vs_rk4"]))
    print("physics_remnant: q1_chif=%.5f q1_erad=%.5f superkick_vmax=%.2f km/s fuzz20k_max_vk=%.1f km/s fuzz20k_max_erad=%.5f" % (
        phys["nr_q1_nonspin_chif"], phys["nr_q1_nonspin_erad"], phys["nr_superkick_vmax"],
        phys["fuzz_max_vk"], phys["fuzz_max_erad"]))
    print("physics_rate_identity: max_rel_err=%.3e" % phys["rate_identity_max_rel_err"])
    print("solver_patch_audit: solve.cpp unguarded sqrt((3-z1)*...) confirmed; solve_fixed.cpp + solve_rev1.cpp + solve_rev2.cpp guarded; isotropic EB + rev2 scan/ref flags present")
    print("fixed_grid: tasks=16 configs=192 raw_eb=%d raw_cl=%d tail_iw=%d nan_bad=0" % (
        grid["total_raw_eb"], grid["total_raw_cl"], grid["tail_iw_total"]))
    print("fixed_invariants: max_hist_sum_rel=%.3e max_mean_hist_diff=%.5f max_jsd_diff=%.3e min_neff_ratio_eb_dw=%.6f min_neff_ratio_cl_dw=%.6f" % (
        grid["max_hist_sum_rel"], grid["max_mean_hist_diff"], grid["max_jsd_diff"],
        grid["min_neff_ratio_eb_dw"], grid["min_neff_ratio_cl_dw"]))
    print("wave5_audit: eb_clean=192/192 cl_fully_clean=99/192 cl_kl_only_nan=38/192 cl_direct_nan=55/192")
    print("wave5_crosscheck: max_eb_uw_ce=%.5f max_eb_uw_ace=%.5f max_eb_uw_f01=%.5f max_cl_uw_ce=%.5f max_cl_uw_f01=%.5f results10_dw_overflow_frac=%.5f" % (
        xchk["max_eb_uw_mean_chieff_diff"], xchk["max_eb_uw_mean_abs_diff"], xchk["max_eb_uw_frac01_diff"],
        xchk["max_cl_uw_mean_chieff_diff"], xchk["max_cl_uw_frac01_diff"], xchk["results10_dw_overflow_frac"]))
    print("eb_iso_aligned: configs=56 trials_per_cfg=%d tail_iw=%d max_wave5_aligned_diff=%.5f" % (
        eb_data["trials_per_config"], eb_res["tail_iw_total"], eb_res["max_wave5_aligned_diff"]))
    print("gwtc4_frac_chieff_lt_0: CL_all=[%.4f, %.4f] EB_iso_all=[%.4f, %.4f] EB_al_facc0=[%.4f, %.4f] EB_al_facc0.1=[%.4f, %.4f] EB_al_facc0.3=[%.4f, %.4f] EB_al_facc1=[%.4f, %.4f]" % (
        grid["cl_lt0_min"], grid["cl_lt0_max"], eb_res["iso_lt0_min"], eb_res["iso_lt0_max"],
        eb_res["al_lt0_ranges"][0.0][0], eb_res["al_lt0_ranges"][0.0][1],
        eb_res["al_lt0_ranges"][0.1][0], eb_res["al_lt0_ranges"][0.1][1],
        eb_res["al_lt0_ranges"][0.3][0], eb_res["al_lt0_ranges"][0.3][1],
        eb_res["al_lt0_ranges"][1.0][0], eb_res["al_lt0_ranges"][1.0][1]))
    print("eb_noise_convolved_N3sigma (same, exactly known f_acc; sigma_m=0.4, sigma_meas = 0.02 / 0.05 / 0.10):")
    nt = eb_res["n3_table"]
    for ori in ("aligned", "isotropic"):
        for fa in FACCS:
            if ori == "isotropic" and fa == 0.0:
                continue
            for lab in ("maxwell_0.05", "maxwell_0.1", "maxwell_0.2", "uniform_0_1", "maxwell_0.01_null"):
                v = nt[(ori, fa, lab)]
                print("  EB_%-9s_facc%-3g_%-17s: %.1f / %.1f / %.1f" % (ori, fa, lab, v[0.02], v[0.05], v[0.10]))
    print("eb_facc_scan (aligned, facc in [0.030, 0.120] step 0.005, trials_per_cfg=%d, max_eb_diff=%.5f, max_skew_diff=%.4f, max_lt0_diff=%.6f):" % (
        scan_data["trials_per_config"], scan_res["max_eb_diff"], scan_res["max_skew_diff"], scan_res["max_lt0_diff"]))
    for sm in SIGMAS:
        parts = []
        for sp in SPIN_MODELS:
            hs = scan_res["matching"][(sm, sp)]
            if hs:
                parts.append("%s=[%.3f,%.3f]" % (sp, hs[0][0], hs[-1][0]))
            else:
                parts.append("%s=none" % sp)
        print("  match_band sigma_m=%.1f: %s" % (sm, " ".join(parts)))
    for fa in scan_res["faccs"]:
        s = scan_res["by_key"][(fa, 0.4, "maxwell_0.01")]["aligned"]
        tag = " MATCH" if (0.24 <= s["frac_chieff_lt_0"] <= 0.42 and s["skew_chieff"] > 0.0) else ""
        print("  scan_sig0.4_m0.01 facc=%.3f: mean=%+.4f lt0=%.4f skew=%+.4f%s" % (
            fa, s["mean_chieff"], s["frac_chieff_lt_0"], s["skew_chieff"], tag))
    print("eb_profile_kl_N3sigma (min over facc_ref in [0, 2.0], nref=%d, trials_per_cfg=%d, max_eb_diff=%.5f, sigma_m=0.4, sigma_meas = 0.02 / 0.05 / 0.10):" % (
        prof_res["nref"], ref_data["trials_per_config"], prof_res["max_eb_diff"]))
    for ori in ("isotropic", "aligned"):
        for fa in FACCS:
            ni = prof_res["null_info"][(ori, fa)]
            print("  PROF_%-9s_facc%-3g_null_max      : %.0f / %.0f / %.0f" % (
                ori, fa, ni[0.02]["n3_null_max"], ni[0.05]["n3_null_max"], ni[0.10]["n3_null_max"]))
            for lab in ("maxwell_0.05", "maxwell_0.1", "maxwell_0.2", "uniform_0_1", "maxwell_0.01_null"):
                cells = []
                for s in SIGMA_MEAS:
                    r = prof_res["rows"][(ori, fa, lab, s)]
                    if r["status"] == "RESOLVED":
                        cells.append("%.1f@%.3f" % (r["n3_prof"], r["f_star"]))
                    else:
                        cells.append(">%.1f(raw=%.1f@%.3f,%.1fx)" % (r["n3_lower_limit"], r["n3_prof"], r["f_star"], r["ratio_null"]))
                print("  PROF_%-9s_facc%-3g_%-17s: %s" % (ori, fa, lab, " / ".join(cells)))
    for tag, res in (("CL300_facc0", cl0_res), ("CL300_facc1", cl1_res)):
        print("cluster_conv_%s (same, exactly known f_acc; M=8192/model, K=128 blocks x 64 clusters, m001_raw=%d, null_raw=%d, B=%d):" % (
            tag, res["m001_raw"], res["null_raw"], BOOT_B))
        for s in SIGMA_MEAS:
            ni = res["null_info"][s]
            print("  sigma=%.2f NULL direct=%.0f perm_p95=%.0f (KL_direct=%.3e KL_perm_med=%.3e KL_perm_p95=%.3e)" % (
                s, ni["n3_direct"], ni["n3_perm_p95"], ni["kl_direct"], ni["kl_perm_med"], ni["kl_perm_p95"]))
            for lab in ("maxwell_0.05", "maxwell_0.1", "maxwell_0.2", "uniform_0_1"):
                r = res["results"][(lab, s)]
                if r["status"] == "RESOLVED":
                    print("    %-12s RESOLVED         N3=%.1f [%.1f, %.1f] obs/null95=%.1fx" % (
                        lab, r["n3_obs"], r["n3_lo"], r["n3_hi"], r["ratio_obs_null95"]))
                else:
                    print("    %-12s LOWER_LIMIT_ONLY N3>%.1f (raw=%.1f, obs/null95=%.1fx)" % (
                        lab, r["n3_lower_limit"], r["n3_obs"], r["ratio_obs_null95"]))
    print("tamper_tests: %d/%d rejected (%s)" % (t_pass, t_tot, ", ".join(t_names)))


if __name__ == "__main__":
    main()
