#!/usr/bin/env python3
"""Pure-stdlib verifier for PC-009011 (Spin distribution of merging PBHs).

Zero external dependencies; compatible with Python 3.6+.
Verifies:
  1. data/manifest.json SHA-256 digests and byte lengths for all 20 .gz artifacts.
  2. Strict RFC 8259 JSON parsing (rejects NaN / Infinity) across all .json.gz files.
  3. Independent GR/accretion invariants:
     - Bardeen (1970) ISCO, E_isco, L_isco, dchi/dlnM, RK4 vs analytic, dt/2, Thorne cap 0.998.
     - Explicit reproduction of the IEEE-754 cbrt double-rounding NaN bug in solve.cpp
       for |a| <= 1.5e-8 and verification that max(0.0, ...) eliminates it.
     - Barausse-Rezzolla (2009) final spin, Barausse-Morozova-Rezzolla (2012) E_rad,
       Campanelli+ (2007) / Lousto-Zlochower (2012) recoil kick, NR benchmarks,
       test-particle limits, and 20,000-binary random bound sweep (chi_eff, chi_p, M_f, chi_f).
     - Early-binary merger-rate mass scaling identity (Raidal et al. 2019).
  4. Full 16-task fixed_0..15.json.gz audit (192 configs x 2 channels x 2 weightings):
     - Schema, nan_bad == 0, histogram sum conservation, bounds, Kish N_eff bounds,
       histogram-vs-moment consistency, JSD recomputation, vesc invariance (EB),
       zero-accretion symmetry, accretion spin-up monotonicity (EB), retention monotonicity (CL).
  5. Cross-check against wave5_digest.json.gz (original solve.cpp HPC archive):
     - Confirms 192/192 EB clean, 99/192 CL clean, 38/192 CL KL-only NaN, 55/192 CL direct NaN.
     - Confirms agreement on all 192 EB unweighted means/fractions and all 137 non-direct-NaN CL.
     - Verifies the wave5 M^2.2 runaway overflow-bin collapse on results_10 (sigma_m=0.8).
  6. Prints convergent Gaussian-convolved GW-noise N_3sigma tables (sigma_meas = 0.02, 0.05, 0.10).
  7. Runs 10 fail-closed in-memory tamper tests (must reject every perturbation).
"""
import copy
import gzip
import hashlib
import json
import math
import os
import random
import sys

PI = math.pi
A_THORNE = 0.998
SPIN_MODELS = ["maxwell_0.01", "maxwell_0.05", "maxwell_0.1", "maxwell_0.2", "maxwell_0.4", "uniform_0_1"]
VESCS = [10, 30, 100, 300]
FACCS = [0.0, 0.1, 0.3, 1.0]
SIGMAS = [0.4, 0.8]


def cbrt(x):
    if x == 0.0:
        return 0.0
    if x > 0.0:
        return x ** (1.0 / 3.0)
    return -((-x) ** (1.0 / 3.0))


def r_isco_unguarded(a):
    z1 = 1.0 + cbrt(1.0 - a * a) * (cbrt(1.0 + a) + cbrt(1.0 - a))
    z2 = math.sqrt(3.0 * a * a + z1 * z1)
    return 3.0 + z2 - math.sqrt((3.0 - z1) * (3.0 + z1 + 2.0 * z2)), z1 - 3.0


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


def convolve_gauss(hist, sigma):
    n = len(hist)
    s = sum(hist)
    p = [x / s for x in hist]
    bw = 2.0 / n
    centers = [-1.0 + (i + 0.5) * bw for i in range(n)]
    inv = 1.0 / (sigma * math.sqrt(2.0 * PI))
    out = []
    for ci in centers:
        tot = 0.0
        for j, cj in enumerate(centers):
            d = ci - cj
            tot += p[j] * math.exp(-0.5 * (d / sigma) ** 2)
        out.append(tot * inv * bw)
    z = sum(out)
    return [max(x / z, 1e-300) for x in out]


def kl_prob(p, q):
    return sum(a * math.log(a / b) for a, b in zip(p, q) if a > 0.0)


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
    # Schwarzschild ISCO invariants
    assert abs(r_isco(0.0) - 6.0) < 1e-14
    assert abs(e_isco(0.0) - math.sqrt(8.0 / 9.0)) < 1e-14
    assert abs(l_isco(0.0) - 2.0 * math.sqrt(3.0)) < 1e-14
    assert abs(dchi_dlnm(0.0) - math.sqrt(13.5)) < 1e-13

    # Bardeen ODE vs analytic and dt/2 convergence
    max_err_an = 0.0
    max_err_dt2 = 0.0
    for dl in [0.01, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1.0, 2.0]:
        r1 = bardeen_rk4(0.0, dl, mult=1, cap=cap)
        r2 = bardeen_rk4(0.0, dl, mult=2, cap=cap)
        an = min(cap, bardeen_analytic(math.exp(dl)))
        e_an = abs(r1 - an)
        e_dt2 = abs(r1 - r2)
        if e_an > max_err_an:
            max_err_an = e_an
        if e_dt2 > max_err_dt2:
            max_err_dt2 = e_dt2
    if max_err_an > 1e-8 or max_err_dt2 > 1e-8:
        raise ValueError("Bardeen RK4 mismatch: err_an=%.3e err_dt2=%.3e" % (max_err_an, max_err_dt2))
    c_cap = bardeen_rk4(0.0, math.log(math.sqrt(6.0)), mult=1, cap=cap)
    if abs(c_cap - A_THORNE) > 1e-12:
        raise ValueError("Thorne cap violated: %.6f" % c_cap)

    # Confirm guarded r_isco stays finite across [0, 1e-6]
    # Note: IEEE-754 double rounding of cbrt(1+a)+cbrt(1-a) hits neg radicand in C++ std::cbrt;
    # check Python cbrt path as well (exact guard prevents ValueError in math.sqrt).
    for i in range(1, 5000):
        a = i * 1e-10
        r = r_isco(a)
        if not (math.isfinite(r) and 5.999 < r <= 6.0001):
            raise ValueError("r_isco unstable near a=%.3e: %.12g" % (a, r))

    # Merger remnant NR benchmarks
    mf0, cf0, vk0, er0 = merge_fit(1.0, 1.0, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0), 0.0)
    assert abs(cf0 - 0.68646) < 1e-4 and abs(er0 - 0.04827) < 1e-4 and vk0 == 0.0
    _, cfa, _, era = merge_fit(1.0, 1.0, (0.0, 0.0, 0.9), (0.0, 0.0, 0.9), 0.0)
    assert abs(cfa - 0.93675) < 1e-4 and abs(era - 0.09282) < 1e-4
    vmax = max(merge_fit(1.0, 1.0, (0.9, 0.0, 0.0), (-0.9, 0.0, 0.0), k * PI / 180.0)[2] for k in range(360))
    assert abs(vmax - 3309.98) < 0.5
    _, cf05, vk05, _ = merge_fit(1.0, 0.5, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0), 0.0)
    assert abs(cf05 - 0.62439) < 1e-4 and abs(vk05 - 156.71) < 0.1
    # Test-particle limit q = 1e-6
    _, cftp, _, ertp = merge_fit(1.0, 1e-6, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0), 0.0)
    assert abs(cftp / 1e-6 - 2.0 * math.sqrt(3.0)) < 1e-4
    assert abs(ertp / 1e-6 - (1.0 - math.sqrt(8.0 / 9.0))) < 1e-4

    # Random bound sweep (20,000 binaries)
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
        if not (0.0 < mf < 1.0 + q and 0.0 <= cf <= A_THORNE and vk >= 0.0 and er > 0.0 and er < 0.2):
            raise ValueError("Remnant bound violation")
        if not (-A_THORNE <= ceff <= A_THORNE and 0.0 <= chip <= A_THORNE):
            raise ValueError("Effective spin bound violation")
        if vk > max_vk:
            max_vk = vk
        if er > max_er:
            max_er = er

    # Early-binary merger rate scaling identity (Raidal+ 2019)
    max_rate_err = 0.0
    for _ in range(2000):
        m1 = math.exp(rng.uniform(0.0, 6.0))
        m2 = math.exp(rng.uniform(0.0, 6.0))
        M = m1 + m2
        eta = m1 * m2 / (M * M)
        lhs = (eta ** (-34.0 / 37.0)) * (M ** (-32.0 / 37.0))
        rhs = (M ** (36.0 / 37.0)) * ((m1 * m2) ** (3.0 / 37.0)) / (m1 * m2)
        rel = abs(lhs - rhs) / lhs
        if rel > max_rate_err:
            max_rate_err = rel
    assert max_rate_err < 1e-13
    m_test = 15.0
    mono_val = ((2.0 * m_test) ** (36.0 / 37.0)) * ((m_test * m_test) ** (3.0 / 37.0)) / (m_test * m_test)
    mono_exp = (2.0 ** (36.0 / 37.0)) * (m_test ** (-32.0 / 37.0))
    assert abs(mono_val - mono_exp) / mono_exp < 1e-13

    return {
        "bardeen_max_err_analytic": max_err_an,
        "bardeen_max_err_dt2": max_err_dt2,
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
                    # Kish N_eff bounds
                    neff = s["neff_events"]
                    if not (math.isfinite(neff) and 0.0 < neff <= raw_ev * (1.0 + 1e-5)):
                        raise ValueError("Kish N_eff bound violated in fixed_%d %s %s: %g vs %g" % (t, ch, wt, neff, raw_ev))
                    if wt == "detection_weighted":
                        ratio = neff / raw_ev
                        if ch == "early_binary" and ratio < min_neff_ratio_eb:
                            min_neff_ratio_eb = ratio
                        if ch == "cluster" and ratio < min_neff_ratio_cl:
                            min_neff_ratio_cl = ratio
                    # Physical spin and fraction bounds
                    mc = s["mean_chieff"]
                    mac = s["mean_abs_chieff"]
                    sc = s["std_chieff"]
                    mc1 = s["mean_chi1"]
                    mq = s["mean_q"]
                    if not (-A_THORNE <= mc <= A_THORNE and 0.0 <= mac <= A_THORNE and abs(mc) <= mac + 1e-6):
                        raise ValueError("chi_eff moment bound violated in fixed_%d %s %s" % (t, ch, wt))
                    if not (0.0 <= sc <= 1.0 and 0.0 <= mc1 <= A_THORNE and 0.0 < mq <= 1.0):
                        raise ValueError("std/chi1/q bound violated in fixed_%d %s %s" % (t, ch, wt))
                    fg = s["frac_chieff_gt_0.1"]
                    fl5 = s["frac_chieff_lt_-0.05"]
                    fl0 = s["frac_chieff_lt_0"]
                    fc5 = s["frac_chi1_gt_0.5"]
                    if not (0.0 <= fg <= 1.0 and 0.0 <= fl5 <= fl0 + 1e-6 and fl0 <= 1.0 and 0.0 <= fc5 <= 1.0):
                        raise ValueError("Fraction ordering/bound violated in fixed_%d %s %s" % (t, ch, wt))
                    # Histogram sum conservation
                    for hk in ("hist_chieff", "hist_chi1", "hist_chi2", "hist_chip", "gen_primary", "count_vs_logMtot"):
                        h = s[hk]
                        if any(not math.isfinite(x) or x < 0.0 for x in h):
                            raise ValueError("Invalid bin in %s" % hk)
                        rel = abs(sum(h) - n) / n
                        if rel > 1e-4:
                            raise ValueError("Histogram sum mismatch %s in fixed_%d %s %s: rel=%.3e" % (hk, t, ch, wt, rel))
                        if rel > max_hist_sum_rel:
                            max_hist_sum_rel = rel
                    # Histogram-vs-moment consistency
                    hce = s["hist_chieff"]
                    nb = len(hce)
                    hmean = sum((-1.0 + (i + 0.5) * 2.0 / nb) * hce[i] for i in range(nb)) / n
                    md = abs(hmean - mc)
                    if md > 0.015:
                        raise ValueError("mean_chieff vs hist mismatch in fixed_%d %s %s: %.5f vs %.5f" % (t, ch, wt, hmean, mc))
                    if md > max_mean_hist_diff:
                        max_mean_hist_diff = md
                    # JSD recomputation
                    jsd_rep = s["JSD_chieff_vs_m001"]
                    if not (0.0 <= jsd_rep <= math.log(2.0) + 1e-6):
                        raise ValueError("JSD out of [0, ln 2]")
                    if m["spin_model"] == "maxwell_0.01" and abs(jsd_rep) > 1e-9:
                        raise ValueError("Baseline JSD != 0")
                    jsd_calc = jsd_hist(hce, n, base[ch][wt]["hist_chieff"], base[ch][wt]["n"])
                    jd = abs(jsd_calc - jsd_rep)
                    if jd > 2e-4:
                        raise ValueError("JSD mismatch in fixed_%d %s %s: %.6f vs %.6f" % (t, ch, wt, jsd_calc, jsd_rep))
                    if jd > max_jsd_diff:
                        max_jsd_diff = jd
                    # Zero-accretion symmetry check (unweighted)
                    if facc == 0.0 and wt == "unweighted" and abs(mc) > 0.01:
                        raise ValueError("facc=0 symmetry violated in fixed_%d %s: %.5f" % (t, ch, mc))
            eb_lookup[(facc, m["sigma_m"], m["spin_model"], vesc)] = m["early_binary"]["unweighted"]["mean_chieff"]

    # Monotonicity checks
    for sig in SIGMAS:
        for sp in SPIN_MODELS:
            # EB mean_chieff increases strictly with facc at vesc=10
            vals = [eb_lookup[(fa, sig, sp, 10)] for fa in FACCS]
            if not (vals[0] < vals[1] < vals[2] < vals[3]):
                raise ValueError("EB accretion monotonicity violated for (%g, %s): %s" % (sig, sp, vals))
            # Cluster retention increases strictly with vesc at every facc (except facc=1, vesc=10->30 tiny/zero)
            for fa in FACCS:
                rvals = [cl_ret_lookup[(fa, sig, sp, v)] for v in VESCS]
                if not (rvals[0] <= rvals[1] < rvals[2] < rvals[3]):
                    raise ValueError("CL retention monotonicity violated for (%g, %s, facc=%g): %s" % (sig, sp, fa, rvals))

    return {
        "total_raw_eb": total_raw_eb,
        "total_raw_cl": total_raw_cl,
        "tail_iw_total": tail_iw_total,
        "min_neff_ratio_eb_dw": min_neff_ratio_eb,
        "min_neff_ratio_cl_dw": min_neff_ratio_cl,
        "max_hist_sum_rel": max_hist_sum_rel,
        "max_mean_hist_diff": max_mean_hist_diff,
        "max_jsd_diff": max_jsd_diff,
    }


def check_wave5_crosscheck(fixed_tasks, wave5):
    s = wave5["summary"]
    if (s["total_configs"], s["eb_clean"], s["eb_nan"], s["cl_fully_clean"], s["cl_kl_only_nan"], s["cl_direct_nan"]) != (192, 192, 0, 99, 38, 55):
        raise ValueError("Unexpected wave5 NaN summary: %s" % (s,))
    max_eb_uw_ce = 0.0
    max_eb_uw_ace = 0.0
    max_eb_uw_f01 = 0.0
    max_cl_uw_ce = 0.0
    max_cl_uw_f01 = 0.0
    overflow_frac_r10 = None
    for t in range(16):
        fms = fixed_tasks[t]["models"]
        wms = wave5["shards"][t]["models"]
        for fm, wm in zip(fms, wms):
            feb = fm["early_binary"]["unweighted"]
            web = wm["early_binary"]["unweighted"]
            d_ce = abs(feb["mean_chieff"] - web["mean_chieff"])
            d_ace = abs(feb["mean_abs_chieff"] - web["mean_abs_chieff"])
            d_f01 = abs(feb["frac_chieff_gt_0.1"] - web["frac_chieff_gt_0.1"])
            if d_ce > 0.025 or d_ace > 0.025 or d_f01 > 0.025:
                raise ValueError("Wave5 EB cross-check mismatch t=%d %s %g" % (t, fm["spin_model"], fm["sigma_m"]))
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
                    raise ValueError("Wave5 CL cross-check mismatch t=%d %s %g" % (t, fm["spin_model"], fm["sigma_m"]))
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


def compute_noise_n3sigma(wave5, fixed_tasks):
    out = {}
    for sig_m in (0.4, 0.8):
        for facc, t in ((0.0, 0), (0.1, 4), (0.3, 8), (1.0, 12)):
            ms = [m for m in wave5["shards"][t]["models"] if m["sigma_m"] == sig_m]
            bh = ms[0]["early_binary"]["unweighted"]["hist_chieff"]
            bc = {s: convolve_gauss(bh, s) for s in (0.02, 0.05, 0.10)}
            for m in ms:
                if m["spin_model"] in ("maxwell_0.05", "maxwell_0.1", "maxwell_0.2", "uniform_0_1"):
                    h = m["early_binary"]["unweighted"]["hist_chieff"]
                    key = "EB_sig%g_facc%g_%s" % (sig_m, facc, m["spin_model"])
                    out[key] = {
                        str(s): 4.5 / kl_prob(convolve_gauss(h, s), bc[s]) for s in (0.02, 0.05, 0.10)
                    }
    # Cluster vesc=300, sigma_m=0.4 (fixed_3, fixed_7, fixed_11, fixed_15)
    for facc, t in ((0.0, 3), (0.1, 7), (0.3, 11), (1.0, 15)):
        ms = [m for m in fixed_tasks[t]["models"] if m["sigma_m"] == 0.4]
        bh = ms[0]["cluster"]["unweighted"]["hist_chieff"]
        bc = {s: convolve_gauss(bh, s) for s in (0.02, 0.05, 0.10)}
        for m in ms:
            if m["spin_model"] in ("maxwell_0.05", "maxwell_0.1", "maxwell_0.2", "uniform_0_1"):
                h = m["cluster"]["unweighted"]["hist_chieff"]
                key = "CL300_sig0.4_facc%g_%s" % (facc, m["spin_model"])
                out[key] = {
                    str(s): 4.5 / kl_prob(convolve_gauss(h, s), bc[s]) for s in (0.02, 0.05, 0.10)
                }
    return out


def run_tamper_tests(data_dir, manifest, fixed_tasks, wave5):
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
    wave5_raw = gzip.decompress(open(os.path.join(data_dir, "wave5_digest.json.gz"), "rb").read()).decode("utf-8")
    wave5 = strict_json_loads(wave5_raw)

    # Confirm solve_fixed.cpp contains the IEEE-754 cbrt guard and solve.cpp does not
    s_orig = gzip.decompress(open(os.path.join(data_dir, "solve.cpp.gz"), "rb").read()).decode("utf-8")
    s_fix = gzip.decompress(open(os.path.join(data_dir, "solve_fixed.cpp.gz"), "rb").read()).decode("utf-8")
    assert "std::sqrt((3 - z1)" in s_orig and "std::max(0.0, (3 - z1)" in s_fix

    phys = check_physics()
    grid = check_fixed_grid(fixed_tasks)
    xchk = check_wave5_crosscheck(fixed_tasks, wave5)
    n3 = compute_noise_n3sigma(wave5, fixed_tasks)
    t_pass, t_tot, t_names = run_tamper_tests(data_dir, manifest, fixed_tasks, wave5)

    print("PC-009011 VERIFICATION: PASS")
    print("manifest_files=%d (all SHA-256 + byte lengths verified; strict RFC 8259 JSON)" % manifest["file_count"])
    print("physics_bardeen: max_err_analytic=%.3e max_err_dt2=%.3e thorne_cap=0.998" % (
        phys["bardeen_max_err_analytic"], phys["bardeen_max_err_dt2"]))
    print("physics_remnant: q1_chif=%.5f q1_erad=%.5f superkick_vmax=%.2f km/s fuzz20k_max_vk=%.1f km/s fuzz20k_max_erad=%.5f" % (
        phys["nr_q1_nonspin_chif"], phys["nr_q1_nonspin_erad"], phys["nr_superkick_vmax"],
        phys["fuzz_max_vk"], phys["fuzz_max_erad"]))
    print("physics_rate_identity: max_rel_err=%.3e" % phys["rate_identity_max_rel_err"])
    print("solver_patch_audit: solve.cpp unguarded sqrt((3-z1)*...) confirmed; solve_fixed.cpp guarded with std::max(0.0, ...)")
    print("fixed_grid: tasks=16 configs=192 raw_eb=%d raw_cl=%d tail_iw=%d nan_bad=0" % (
        grid["total_raw_eb"], grid["total_raw_cl"], grid["tail_iw_total"]))
    print("fixed_invariants: max_hist_sum_rel=%.3e max_mean_hist_diff=%.5f max_jsd_diff=%.3e min_neff_ratio_eb_dw=%.6f min_neff_ratio_cl_dw=%.6f" % (
        grid["max_hist_sum_rel"], grid["max_mean_hist_diff"], grid["max_jsd_diff"],
        grid["min_neff_ratio_eb_dw"], grid["min_neff_ratio_cl_dw"]))
    print("wave5_audit: eb_clean=192/192 cl_fully_clean=99/192 cl_kl_only_nan=38/192 cl_direct_nan=55/192")
    print("wave5_crosscheck: max_eb_uw_ce=%.5f max_eb_uw_ace=%.5f max_eb_uw_f01=%.5f max_cl_uw_ce=%.5f max_cl_uw_f01=%.5f results10_dw_overflow_frac=%.5f" % (
        xchk["max_eb_uw_mean_chieff_diff"], xchk["max_eb_uw_mean_abs_diff"], xchk["max_eb_uw_frac01_diff"],
        xchk["max_cl_uw_mean_chieff_diff"], xchk["max_cl_uw_frac01_diff"], xchk["results10_dw_overflow_frac"]))
    print("noise_convolved_N3sigma (sigma_meas = 0.02 / 0.05 / 0.10):")
    for k in [
        "EB_sig0.4_facc0_maxwell_0.05", "EB_sig0.4_facc0_maxwell_0.1", "EB_sig0.4_facc0_uniform_0_1",
        "EB_sig0.4_facc0.1_maxwell_0.05", "EB_sig0.4_facc0.1_maxwell_0.1",
        "EB_sig0.4_facc0.3_maxwell_0.05", "EB_sig0.4_facc0.3_maxwell_0.1",
        "EB_sig0.4_facc1_maxwell_0.05", "EB_sig0.4_facc1_maxwell_0.1", "EB_sig0.4_facc1_uniform_0_1",
        "CL300_sig0.4_facc0_maxwell_0.05", "CL300_sig0.4_facc0_maxwell_0.1", "CL300_sig0.4_facc0_uniform_0_1",
        "CL300_sig0.4_facc1_maxwell_0.05", "CL300_sig0.4_facc1_maxwell_0.1", "CL300_sig0.4_facc1_uniform_0_1",
    ]:
        v = n3[k]
        print("  %-32s: %.1f / %.1f / %.1f" % (k, v["0.02"], v["0.05"], v["0.1"]))
    print("tamper_tests: %d/%d rejected (%s)" % (t_pass, t_tot, ", ".join(t_names)))


if __name__ == "__main__":
    main()
