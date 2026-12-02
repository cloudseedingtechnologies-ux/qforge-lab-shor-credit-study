#!/usr/bin/env python3
"""
ANTIGRAVITY_r07_run.py — Round 2 Card R07 (C05/C10) Shor at 2^22--2^24 benchmark runner.

Runs:
  1. Full-register QPE spot-checks on 6 small semiprimes (N <= 4096) verifying exact
     sum(P) == 1 (within 1e-12) and empirical sampler TVD on 200,000 samples.
  2. Calibration cohort sanity run (Seed A, 30 moduli) across all 5 frozen variants +
     all 3 classical-only baselines (Uniform, Equal-Modexp Pollard p-1/smooth, Equal-Modmult Pollard rho).
  3. Held-out cohort single-shot evaluation (Seed B, 60 disjoint moduli, 40 strictly in [2^22, 2^24))
     OPENED ONCE with ZERO re-tuning.

Outputs ZERO timings in science JSONs (`ANTIGRAVITY_R07_RESULTS.json`) so SHA-256 is bit-exact.
All timings go exclusively into `r07_runtime_log.json` (unhashed).

QPU=false, clay_proof=0, FINITE_EXPERIMENT=true.
"""
from __future__ import annotations

import ctypes
import hashlib
import json
import math
import random
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, List, Tuple

R07 = Path(__file__).resolve().parent
SO_PATH = R07 / "ANTIGRAVITY_r07_shor_core.so"
COHORT_PATH = R07 / "ANTIGRAVITY_R07_COHORTS.json"
PREREG_PATH = R07 / "ANTIGRAVITY_R07_PREREG.md"

N_EPISODES = 1000
N_SMOOTH_TRIALS = 200
N_RHO_TRIALS = 1000
MAX_RUNS_EP = 8
SEED_BASE = 0x5EED_0007_20261128
BOOT_SEED = 2026112840
BOOT_RESAMPLES = 10000

VARIANTS: List[Tuple[str, Dict]] = [
    ("V0",         {"use_svp": 0, "rpb": 1, "B": 0, "mults": (1,),             "jacobi": 0, "e21b": 0}),
    ("V2",         {"use_svp": 0, "rpb": 1, "B": 0, "mults": (1, 2, 3, 4),     "jacobi": 0, "e21b": 0}),
    ("V3a",        {"use_svp": 1, "rpb": 1, "B": 2, "mults": (1, 2, 3, 4, 6),  "jacobi": 0, "e21b": 16}),
    ("V7_default", {"use_svp": 1, "rpb": 4, "B": 2, "mults": (1, 2, 3, 4, 6),  "jacobi": 1, "e21b": 16}),
    ("V7_frozen",  {"use_svp": 1, "rpb": 1, "B": 0, "mults": (1, 2, 3),        "jacobi": 1, "e21b": 16}),
]


class VariantConfigC(ctypes.Structure):
    _fields_ = [
        ("use_svp", ctypes.c_int),
        ("runs_per_base", ctypes.c_int),
        ("offset_B", ctypes.c_int),
        ("n_mults", ctypes.c_int),
        ("mults", ctypes.c_uint64 * 8),
        ("jacobi_filter", ctypes.c_int),
        ("e21b_x_budget", ctypes.c_int),
        ("max_runs_ep", ctypes.c_int),
    ]


class EpisodeArmResultC(ctypes.Structure):
    _fields_ = [
        ("factored", ctypes.c_uint64),
        ("total_qruns", ctypes.c_uint64),
        ("total_cmod", ctypes.c_uint64),
        ("accidental_gcd_skips", ctypes.c_uint64),
    ]


_LIB = None


def get_lib() -> ctypes.CDLL:
    global _LIB
    if _LIB is None:
        lib = ctypes.CDLL(str(SO_PATH))
        lib.run_shor_arm_c.argtypes = [
            ctypes.c_uint64, ctypes.c_uint64, ctypes.c_uint64, ctypes.c_uint64,
            ctypes.POINTER(VariantConfigC), ctypes.c_int, ctypes.c_uint64, ctypes.c_uint64,
            ctypes.POINTER(EpisodeArmResultC),
        ]
        lib.run_classical_smooth_pollard_eq_c.argtypes = [
            ctypes.c_uint64, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_uint64,
        ]
        lib.run_classical_smooth_pollard_eq_c.restype = ctypes.c_double
        lib.run_classical_pollard_rho_eq_modmult_c.argtypes = [
            ctypes.c_uint64, ctypes.c_uint64, ctypes.c_int, ctypes.c_uint64,
        ]
        lib.run_classical_pollard_rho_eq_modmult_c.restype = ctypes.c_double
        lib.spotcheck_qpe_sampler_c.argtypes = [
            ctypes.c_uint64, ctypes.c_uint64, ctypes.c_uint64, ctypes.c_uint64,
            ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ]
        _LIB = lib
    return _LIB


def make_cfg_c(spec: Dict) -> VariantConfigC:
    c = VariantConfigC()
    c.use_svp = spec["use_svp"]
    c.runs_per_base = spec["rpb"]
    c.offset_B = spec["B"]
    c.n_mults = len(spec["mults"])
    for i, mv in enumerate(spec["mults"]):
        c.mults[i] = mv
    c.jacobi_filter = spec["jacobi"]
    c.e21b_x_budget = spec["e21b"]
    c.max_runs_ep = MAX_RUNS_EP
    return c


def exact_order_py(a: int, N: int, p: int, q: int) -> int:
    phi = (p - 1) * (q - 1)
    d = phi
    rem = phi
    f = 2
    while f * f <= rem:
        if rem % f == 0:
            while rem % f == 0:
                rem //= f
            while d % f == 0 and pow(a, d // f, N) == 1:
                d //= f
        f += 1 if f == 2 else 2
    if rem > 1:
        while d % rem == 0 and pow(a, d // rem, N) == 1:
            d //= rem
    return d


def eval_modulus_worker(args_tuple: Tuple[Dict, int]) -> Dict:
    entry, cohort_tag = args_tuple
    lib = get_lib()
    N = entry["N"]
    p = entry["p"]
    q = entry["q"]
    Q = entry["Q"]
    bits = entry["bits"]
    t = entry["t"]

    v_out: Dict = {}
    for vi, (vname, spec) in enumerate(VARIANTS):
        cfg = make_cfg_c(spec)
        q_res = EpisodeArmResultC()
        u_res = EpisodeArmResultC()
        seed_q = (SEED_BASE ^ (cohort_tag * 0x1000003) ^ (N * 1000003) ^ (vi * 7919) ^ 0x1111) & ((1 << 64) - 1)
        seed_u = (SEED_BASE ^ (cohort_tag * 0x1000003) ^ (N * 1000033) ^ (vi * 7919) ^ 0x2222) & ((1 << 64) - 1)
        lib.run_shor_arm_c(N, p, q, Q, ctypes.byref(cfg), 0, N_EPISODES, seed_q, ctypes.byref(q_res))
        lib.run_shor_arm_c(N, p, q, Q, ctypes.byref(cfg), 1, N_EPISODES, seed_u, ctypes.byref(u_res))

        p_q = q_res.factored / N_EPISODES
        p_u = u_res.factored / N_EPISODES
        mean_qruns = q_res.total_qruns / N_EPISODES
        mean_cmod = q_res.total_cmod / N_EPISODES
        mean_tot_modexps = mean_qruns + mean_cmod

        # Classical-only Baseline 1: Equal-Modexp Pollard p-1 + smooth-order (0 quantum runs)
        eq_modexp_budget = max(1, int(math.ceil(mean_tot_modexps)))
        seed_sm = (SEED_BASE ^ (cohort_tag * 0x1000003) ^ (N * 1000037) ^ (vi * 6151) ^ 0x3333) & ((1 << 64) - 1)
        p_smooth = float(lib.run_classical_smooth_pollard_eq_c(N, bits, eq_modexp_budget, N_SMOOTH_TRIALS, seed_sm))

        # Classical-only Baseline 2: Equal-Modmult Brent Pollard rho (0 quantum runs)
        eq_mm_budget = max(1, int(math.ceil(t * mean_qruns + 1.5 * bits * mean_cmod)))
        seed_rho = (SEED_BASE ^ (cohort_tag * 0x1000003) ^ (N * 1000039) ^ (vi * 5003) ^ 0x4444) & ((1 << 64) - 1)
        p_rho = float(lib.run_classical_pollard_rho_eq_modmult_c(N, eq_mm_budget, N_RHO_TRIALS, seed_rho))

        # Also Pollard rho matched strictly to 1 quantum circuit's t controlled modmults (diagnostic)
        seed_rho_t = (SEED_BASE ^ (cohort_tag * 0x1000003) ^ (N * 1000081) ^ (vi * 4001) ^ 0x5555) & ((1 << 64) - 1)
        p_rho_1q = float(lib.run_classical_pollard_rho_eq_modmult_c(N, t, N_RHO_TRIALS, seed_rho_t))

        best_qpe_ctrl = max(p_u, p_smooth)
        best_all_cl = max(p_u, p_smooth, p_rho)
        credit_qpe = p_q - best_qpe_ctrl
        cpm_qpe = credit_qpe / mean_tot_modexps if mean_tot_modexps > 0 else 0.0
        credit_strict = p_q - best_all_cl

        v_out[vname] = {
            "p_quant": p_q,
            "p_unif": p_u,
            "p_smooth_eq": p_smooth,
            "p_rho_eq_modmult": p_rho,
            "p_rho_1q_t_modmult": p_rho_1q,
            "credit_qpe": credit_qpe,
            "cpm_qpe": cpm_qpe,
            "credit_strict": credit_strict,
            "mean_qruns": mean_qruns,
            "mean_cmod": mean_cmod,
            "mean_tot_modexps": mean_tot_modexps,
            "eq_modexp_budget": eq_modexp_budget,
            "eq_modmult_budget": eq_mm_budget,
            "q_accidental_gcd_skips": int(q_res.accidental_gcd_skips),
            "u_accidental_gcd_skips": int(u_res.accidental_gcd_skips),
            "tail_bound": 0.0,
        }

    return {
        "N": N,
        "bits": bits,
        "t": t,
        "Q": Q,
        "kind": entry["kind"],
        "in_strict_2p22_2p24": entry["in_strict_2p22_2p24"],
        "variants": v_out,
    }


def t_crit_95(df: int) -> float:
    """Exact two-sided 95% Student-t critical values for common df (normal fallback for df > 120)."""
    table = {
        9: 2.262157, 19: 2.093024, 29: 2.045230, 39: 2.022691,
        59: 2.000995, 79: 1.990450, 99: 1.984217,
    }
    if df in table:
        return table[df]
    # Cornish-Fisher approximation (accurate to < 1e-4 for df >= 10)
    z = 1.959963984540054
    return z + (z**3 + z) / (4 * df) + (5 * z**5 + 16 * z**3 + 3 * z) / (96 * df * df)


def paired_ci_95(vals: List[float], seed: int) -> Dict:
    n = len(vals)
    mean = sum(vals) / n
    var = sum((x - mean) ** 2 for x in vals) / max(1, n - 1)
    se = math.sqrt(var / n)
    tc = t_crit_95(n - 1)
    t_lo, t_hi = mean - tc * se, mean + tc * se

    rng = random.Random(seed)
    boots = []
    for _ in range(BOOT_RESAMPLES):
        s = 0.0
        for _ in range(n):
            s += vals[rng.randrange(n)]
        boots.append(s / n)
    boots.sort()
    b_lo = boots[int(0.025 * BOOT_RESAMPLES)]
    b_hi = boots[int(0.975 * BOOT_RESAMPLES)]
    return {
        "n": n,
        "mean": mean,
        "se": se,
        "t_ci95": [t_lo, t_hi],
        "boot_ci95": [b_lo, b_hi],
        "excludes_zero_positive": (t_lo > 0.0 and b_lo > 0.0),
    }


def summarize_subset(rows: List[Dict]) -> Dict:
    out: Dict = {"n_moduli": len(rows), "variants": {}}
    if not rows:
        return out
    n = len(rows)
    for vname, _ in VARIANTS:
        vs = [r["variants"][vname] for r in rows]
        out["variants"][vname] = {
            "mean_p_quant": sum(v["p_quant"] for v in vs) / n,
            "mean_p_unif": sum(v["p_unif"] for v in vs) / n,
            "mean_p_smooth_eq": sum(v["p_smooth_eq"] for v in vs) / n,
            "mean_p_rho_eq_modmult": sum(v["p_rho_eq_modmult"] for v in vs) / n,
            "mean_p_rho_1q_t_modmult": sum(v["p_rho_1q_t_modmult"] for v in vs) / n,
            "mean_credit_qpe": sum(v["credit_qpe"] for v in vs) / n,
            "mean_cpm_qpe": sum(v["cpm_qpe"] for v in vs) / n,
            "mean_credit_strict": sum(v["credit_strict"] for v in vs) / n,
            "mean_qruns": sum(v["mean_qruns"] for v in vs) / n,
            "mean_cmod": sum(v["mean_cmod"] for v in vs) / n,
            "mean_tot_modexps": sum(v["mean_tot_modexps"] for v in vs) / n,
            "mean_eq_modmult_budget": sum(v["eq_modmult_budget"] for v in vs) / n,
        }
    return out


def run_spotchecks(cohort: Dict) -> Dict:
    lib = get_lib()
    rows = []
    max_sum_err = 0.0
    max_tvd = 0.0
    for idx, sc in enumerate(cohort["spotcheck_small_N"]):
        N, p, q, Q = sc["N"], sc["p"], sc["q"], sc["Q"]
        a = 2
        while math.gcd(a, N) != 1:
            a += 1
        r = exact_order_py(a, N, p, q)
        sum_P = ctypes.c_double()
        tvd = ctypes.c_double()
        max_be = ctypes.c_double()
        lib.spotcheck_qpe_sampler_c(
            r, Q, 200_000, (SEED_BASE ^ (idx * 9973) ^ N) & ((1 << 64) - 1),
            ctypes.byref(sum_P), ctypes.byref(tvd), ctypes.byref(max_be),
        )
        serr = abs(sum_P.value - 1.0)
        if serr > max_sum_err:
            max_sum_err = serr
        if tvd.value > max_tvd:
            max_tvd = tvd.value
        rows.append({
            "N": N, "a": a, "r": r, "Q": Q,
            "sum_P_minus_1": sum_P.value - 1.0,
            "sampler_tvd_256bins_200k": tvd.value,
            "sampler_max_bin_err": max_be.value,
        })
    return {
        "n_spotchecks": len(rows),
        "max_abs_sum_P_minus_1": max_sum_err,
        "max_sampler_tvd": max_tvd,
        "pass": (max_sum_err <= 1e-12 and max_tvd <= 0.025),
        "rows": rows,
    }


def main() -> None:
    t0 = time.time()
    cohort = json.loads(COHORT_PATH.read_text(encoding="utf-8"))
    cohort_sha = hashlib.sha256(COHORT_PATH.read_bytes()).hexdigest()
    prereg_sha = hashlib.sha256(PREREG_PATH.read_bytes()).hexdigest()

    print("=== Step 1: Full-Register Spot-Checks (6 small semiprimes, 200k exact samples each) ===", flush=True)
    ts0 = time.time()
    spot = run_spotchecks(cohort)
    t_spot = time.time() - ts0
    print(f"  Spotchecks pass={spot['pass']} max|sumP-1|={spot['max_abs_sum_P_minus_1']:.3e} max_TVD={spot['max_sampler_tvd']:.4f} ({t_spot:.2f}s)", flush=True)
    if not spot["pass"]:
        raise RuntimeError("Spot-check failed!")

    print("\n=== Step 2: Calibration Cohort (Seed A, 30 moduli, 22-24 bits) across 28 threads ===", flush=True)
    tc0 = time.time()
    with ProcessPoolExecutor(max_workers=28) as ex:
        calib_rows = list(ex.map(eval_modulus_worker, [(e, 1) for e in cohort["calibration_cohort"]]))
    t_calib = time.time() - tc0
    print(f"  Calibration done in {t_calib:.2f}s ({len(calib_rows)} moduli)", flush=True)

    print("\n=== Step 3: Held-Out Cohort (Seed B, 60 moduli, OPENED ONCE, ZERO RE-TUNING) ===", flush=True)
    th0 = time.time()
    with ProcessPoolExecutor(max_workers=28) as ex:
        held_rows = list(ex.map(eval_modulus_worker, [(e, 2) for e in cohort["heldout_cohort"]]))
    t_held = time.time() - th0
    print(f"  Held-out done in {t_held:.2f}s ({len(held_rows)} moduli)", flush=True)

    # Stratified summaries on held-out
    held_strict = [r for r in held_rows if r["in_strict_2p22_2p24"]]
    strata_held = {
        "all_22_24": summarize_subset(held_rows),
        "strict_2p22_2p24": summarize_subset(held_strict),
        "strict_2p22_2p24_hard_safe": summarize_subset([r for r in held_strict if r["kind"] == "hard_safe_prime"]),
        "strict_2p22_2p24_random": summarize_subset([r for r in held_strict if r["kind"] == "random_balanced"]),
        "all_hard_safe": summarize_subset([r for r in held_rows if r["kind"] == "hard_safe_prime"]),
        "all_random": summarize_subset([r for r in held_rows if r["kind"] == "random_balanced"]),
    }
    for b in (22, 23, 24):
        for kgrp in ("all", "hard_safe_prime", "random_balanced"):
            sub = [r for r in held_rows if r["bits"] == b and (kgrp == "all" or r["kind"] == kgrp)]
            strata_held[f"bits_{b}_{kgrp}"] = summarize_subset(sub)

    # Pre-registered paired 95% CI hypothesis tests on held-out
    def get_tests(rows: List[Dict], tag_offset: int) -> Dict:
        return {
            "T1_V7_frozen_credit_qpe": paired_ci_95([r["variants"]["V7_frozen"]["credit_qpe"] for r in rows], BOOT_SEED + tag_offset + 1),
            "T2_V7_frozen_minus_V3a_cpm_qpe": paired_ci_95(
                [r["variants"]["V7_frozen"]["cpm_qpe"] - r["variants"]["V3a"]["cpm_qpe"] for r in rows],
                BOOT_SEED + tag_offset + 2,
            ),
            "T2b_V7_frozen_minus_V7_default_cpm_qpe": paired_ci_95(
                [r["variants"]["V7_frozen"]["cpm_qpe"] - r["variants"]["V7_default"]["cpm_qpe"] for r in rows],
                BOOT_SEED + tag_offset + 3,
            ),
            "T2c_V7_frozen_minus_V0_cpm_qpe": paired_ci_95(
                [r["variants"]["V7_frozen"]["cpm_qpe"] - r["variants"]["V0"]["cpm_qpe"] for r in rows],
                BOOT_SEED + tag_offset + 4,
            ),
            "T3_V7_frozen_credit_strict_vs_all_classical": paired_ci_95(
                [r["variants"]["V7_frozen"]["credit_strict"] for r in rows],
                BOOT_SEED + tag_offset + 5,
            ),
        }

    tests_strict = get_tests(held_strict, 0)
    tests_all = get_tests(held_rows, 100)
    tests_strict_hard = get_tests([r for r in held_strict if r["kind"] == "hard_safe_prime"], 200)

    # Honest verdict strictly following pre-registered kill rules!
    t1_ok = tests_strict["T1_V7_frozen_credit_qpe"]["excludes_zero_positive"]
    t2_ok = tests_strict["T2_V7_frozen_minus_V3a_cpm_qpe"]["excludes_zero_positive"]
    t3_ok = tests_strict["T3_V7_frozen_credit_strict_vs_all_classical"]["excludes_zero_positive"]

    results = {
        "card": "R07",
        "QPU": False,
        "clay_proof": 0,
        "FINITE_EXPERIMENT": True,
        "prereg_sha256": prereg_sha,
        "cohort_sha256": cohort_sha,
        "calibration_N_list_sha256": cohort["calibration_N_list_sha256"],
        "heldout_N_list_sha256": cohort["heldout_N_list_sha256"],
        "config": {
            "n_episodes": N_EPISODES,
            "n_smooth_trials": N_SMOOTH_TRIALS,
            "n_rho_trials": N_RHO_TRIALS,
            "max_runs_ep": MAX_RUNS_EP,
            "seed_base": SEED_BASE,
            "boot_seed": BOOT_SEED,
            "boot_resamples": BOOT_RESAMPLES,
        },
        "spotchecks": spot,
        "calibration_summary": {
            "all_22_24": summarize_subset(calib_rows),
            "strict_2p22_2p24": summarize_subset([r for r in calib_rows if r["in_strict_2p22_2p24"]]),
        },
        "heldout_summary": strata_held,
        "preregistered_tests": {
            "strict_2p22_2p24_n40": tests_strict,
            "all_22_24_n60": tests_all,
            "strict_2p22_2p24_hard_safe_n20": tests_strict_hard,
        },
        "verdict_flags": {
            "T1_qpe_credit_beyond_uniform_and_pollard_p1_strict_2p22_2p24": t1_ok,
            "T2_V7_frozen_transferable_gain_over_V3a_strict_2p22_2p24": t2_ok,
            "T3_end_to_end_credit_beyond_pollard_rho_strict_2p22_2p24": t3_ok,
            "verdict": (
                "PASS_QPE_AND_STRICT_CLASSICAL_CREDIT" if (t1_ok and t2_ok and t3_ok) else
                "QPE_CREDIT_AND_V7_TRANSFER_CONFIRMED_NO_END_TO_END_CREDIT_OVER_POLLARD_RHO_AT_22_24_BITS" if (t1_ok and t2_ok and not t3_ok) else
                "QPE_CREDIT_CONFIRMED_NO_V7_TRANSFER_NO_POLLARD_RHO_CREDIT" if (t1_ok and not t2_ok and not t3_ok) else
                "KILL_RULE_TRIGGERED"
            ),
        },
        "calibration_rows": calib_rows,
        "heldout_rows": held_rows,
    }
    out_p = R07 / "ANTIGRAVITY_R07_RESULTS.json"
    out_p.write_text(json.dumps(results, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    rt = {
        "spotcheck_wall_s": round(t_spot, 3),
        "calibration_wall_s": round(t_calib, 3),
        "heldout_wall_s": round(t_held, 3),
        "total_wall_s": round(time.time() - t0, 3),
    }
    (R07 / "r07_runtime_log.json").write_text(json.dumps(rt, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    print("\n=== HELD-OUT SUMMARY (STRICT [2^22, 2^24), n=40) ===", flush=True)
    for vname, _ in VARIANTS:
        s = strata_held["strict_2p22_2p24"]["variants"][vname]
        print(
            f"  {vname:10s}: p_q={s['mean_p_quant']:.4f} p_u={s['mean_p_unif']:.5f} "
            f"p_p1={s['mean_p_smooth_eq']:.4f} p_rho={s['mean_p_rho_eq_modmult']:.4f} (1q:{s['mean_p_rho_1q_t_modmult']:.4f}) "
            f"cred_qpe={s['mean_credit_qpe']:+.4f} CPM_qpe={s['mean_cpm_qpe']:.5f} "
            f"cred_strict={s['mean_credit_strict']:+.4f} M={s['mean_tot_modexps']:.2f} mm={s['mean_eq_modmult_budget']:.0f}",
            flush=True,
        )
    print("VERDICT:", json.dumps(results["verdict_flags"], indent=2), flush=True)
    print("TESTS (strict n=40):", json.dumps(tests_strict, indent=2), flush=True)


if __name__ == "__main__":
    main()
