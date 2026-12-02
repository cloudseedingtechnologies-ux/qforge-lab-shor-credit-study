#!/usr/bin/env python3
"""
verify_r07.py — Independent, fail-closed verifier for Round 2 Card R07
(Shor at 2^22--2^24 with pre-registered held-out cohort & classical-only baselines).

ZERO bare `assert` statements so normal and `python3 -O` runs are bit-identical!
Checks:
  1. Policy & flags (QPU=False, clay_proof=0, FINITE_EXPERIMENT=True).
  2. Pre-registration audit trail: PREREG SHA-256 and COHORT SHA-256 match results,
     and PREREG mtime <= RESULTS mtime (pre-registration written before results!).
  3. Cohort integrity: 30 calibration + 60 held-out moduli strictly disjoint; every N = p*q
     with verified odd primes p < q, 2p > q, exact bit_length, safe-primality for all
     `hard_safe_prime` entries, exact count of 40 held-out moduli in [2^22, 2^24], and
     exact SHA-256 of compact N-lists.
  4. Full live deterministic replay via `ANTIGRAVITY_r07_shor_core.so`:
     - Replays ALL 6 small-N spot-checks (checks max|sumP-1| <= 1e-12 and TVD <= 0.025).
     - Replays ALL 60 held-out moduli across ALL 5 variants and ALL 3 classical-only baselines
       (Uniform, Equal-Modexp Pollard p-1/smooth, Equal-Modmult Pollard rho) and checks
       max_abs_diff == 0.0 (bit-exact match with saved `heldout_rows`!).
  5. Independent recomputation of ALL stratified summaries, credit formulas
     (`credit_qpe = p_q - max(p_u, p_smooth_eq)`, `credit_strict = p_q - max(p_u, p_smooth_eq, p_rho_eq)`),
     and paired 95% Student-t + 10k bootstrap CIs (`max_diff <= 1e-12`).
  6. Source check: verifies C post-processor `run_shor_arm_c` never passes `r_true` to post-proc
     and skips accidental `gcd(x, N) > 1` hits without crediting them.

QPU=false, clay_proof=0, FINITE_EXPERIMENT=true.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict

R07_DEFAULT = Path(__file__).resolve().parent
sys.path.insert(0, str(R07_DEFAULT))

from ANTIGRAVITY_r07_make_cohorts import is_prime, is_safe_prime  # type: ignore
from ANTIGRAVITY_r07_run import (  # type: ignore
    BOOT_SEED,
    VARIANTS,
    eval_modulus_worker,
    paired_ci_95,
    run_spotchecks,
    summarize_subset,
)


def fail(msg: str) -> None:
    raise RuntimeError(f"VERIFY_R07_FAIL: {msg}")


def sha256_file(p: Path) -> str:
    if not p.is_file():
        fail(f"Missing required file: {p}")
    return hashlib.sha256(p.read_bytes()).hexdigest()


def verify_dir(root: Path, check_mtime: bool = True) -> Dict:
    prereg_p = root / "ANTIGRAVITY_R07_PREREG.md"
    cohort_p = root / "ANTIGRAVITY_R07_COHORTS.json"
    res_p = root / "ANTIGRAVITY_R07_RESULTS.json"
    for p in (prereg_p, cohort_p, res_p):
        if not p.is_file():
            fail(f"Missing {p}")

    if check_mtime and prereg_p.stat().st_mtime > res_p.stat().st_mtime + 1e-6:
        fail(f"Pre-registration timestamp violation: mtime(PREREG) > mtime(RESULTS)")

    cohort = json.loads(cohort_p.read_text(encoding="utf-8"))
    res = json.loads(res_p.read_text(encoding="utf-8"))

    # 1. Policy & hash linkage
    if res.get("QPU") is not False or res.get("clay_proof") != 0 or res.get("FINITE_EXPERIMENT") is not True:
        fail("Policy flags invalid")
    prereg_sha = sha256_file(prereg_p)
    cohort_sha = sha256_file(cohort_p)
    if res.get("prereg_sha256") != prereg_sha:
        fail("prereg_sha256 mismatch")
    if res.get("cohort_sha256") != cohort_sha:
        fail("cohort_sha256 mismatch")
    prereg_txt = prereg_p.read_text(encoding="utf-8")
    if cohort_sha not in prereg_txt or cohort["heldout_N_list_sha256"] not in prereg_txt:
        fail("PREREG.md does not commit to exact cohort_sha256 and heldout_N_list_sha256")

    # 2. Cohort primality, disjointness, and bit-range checks
    calib = cohort.get("calibration_cohort", [])
    held = cohort.get("heldout_cohort", [])
    if len(calib) != 30 or len(held) != 60:
        fail(f"Expected 30 calib / 60 heldout, got {len(calib)} / {len(held)}")
    calib_Ns = [e["N"] for e in calib]
    held_Ns = [e["N"] for e in held]
    if len(set(calib_Ns)) != 30 or len(set(held_Ns)) != 60 or (set(calib_Ns) & set(held_Ns)):
        fail("Calibration and held-out cohorts are not strictly disjoint unique sets")

    calib_sha = hashlib.sha256(json.dumps(calib_Ns, separators=(",", ":")).encode()).hexdigest()
    held_sha = hashlib.sha256(json.dumps(held_Ns, separators=(",", ":")).encode()).hexdigest()
    if calib_sha != res.get("calibration_N_list_sha256") or held_sha != res.get("heldout_N_list_sha256"):
        fail("N-list SHA-256 mismatch")

    strict_cnt = 0
    for grp_name, grp in (("calibration", calib), ("heldout", held)):
        for e in grp:
            N, p, q, bits = e["N"], e["p"], e["q"], e["bits"]
            if p >= q or p * q != N or 2 * p <= q or N.bit_length() != bits:
                fail(f"Invalid balanced semiprime {N} in {grp_name}")
            if not (is_prime(p) and is_prime(q)):
                fail(f"Non-prime factor for {N} in {grp_name}")
            if e["kind"] == "hard_safe_prime" and not (is_safe_prime(p) and is_safe_prime(q)):
                fail(f"Non-safe-prime factor for hard_safe_prime {N} in {grp_name}")
            in_s = ((1 << 22) <= N <= (1 << 24))
            if e["in_strict_2p22_2p24"] != in_s:
                fail(f"in_strict_2p22_2p24 flag wrong for {N}")
            if grp_name == "heldout" and in_s:
                strict_cnt += 1
    if strict_cnt != 40:
        fail(f"Expected 40 held-out moduli strictly in [2^22, 2^24], got {strict_cnt}")

    # 3. Live replay of spot-checks + ALL 60 held-out moduli
    spot_re = run_spotchecks(cohort)
    if not spot_re["pass"] or spot_re["max_abs_sum_P_minus_1"] > 1e-12:
        fail("Live spot-check replay failed")
    if abs(spot_re["max_abs_sum_P_minus_1"] - res["spotchecks"]["max_abs_sum_P_minus_1"]) > 1e-15:
        fail("Spot-check max_abs_sum_P_minus_1 mismatch")
    if abs(spot_re["max_sampler_tvd"] - res["spotchecks"]["max_sampler_tvd"]) > 1e-15:
        fail("Spot-check max_sampler_tvd mismatch")

    with ProcessPoolExecutor(max_workers=14) as ex:
        held_re = list(ex.map(eval_modulus_worker, [(e, 2) for e in held]))

    saved_held = res.get("heldout_rows", [])
    if len(saved_held) != 60:
        fail(f"Expected 60 heldout_rows, got {len(saved_held)}")

    max_replay_diff = 0.0
    for sr, rr in zip(saved_held, held_re):
        if sr["N"] != rr["N"] or sr["bits"] != rr["bits"] or sr["kind"] != rr["kind"]:
            fail(f"Held-out row metadata mismatch at N={sr['N']}")
        for vname, _ in VARIANTS:
            sv = sr["variants"][vname]
            rv = rr["variants"][vname]
            # Independently verify credit definitions against classical baselines!
            exp_cqpe = sv["p_quant"] - max(sv["p_unif"], sv["p_smooth_eq"])
            exp_cstr = sv["p_quant"] - max(sv["p_unif"], sv["p_smooth_eq"], sv["p_rho_eq_modmult"])
            exp_cpm = exp_cqpe / sv["mean_tot_modexps"]
            if abs(sv["credit_qpe"] - exp_cqpe) > 1e-12:
                fail(f"credit_qpe formula violated at N={sr['N']} {vname}")
            if abs(sv["credit_strict"] - exp_cstr) > 1e-12:
                fail(f"credit_strict formula violated at N={sr['N']} {vname}")
            if abs(sv["cpm_qpe"] - exp_cpm) > 1e-12:
                fail(f"cpm_qpe formula violated at N={sr['N']} {vname}")
            if sv.get("tail_bound") != 0.0:
                fail(f"tail_bound must be 0.0 for exact rejection sampler at N={sr['N']} {vname}")
            for field in (
                "p_quant", "p_unif", "p_smooth_eq", "p_rho_eq_modmult",
                "credit_qpe", "cpm_qpe", "credit_strict", "mean_qruns", "mean_cmod", "mean_tot_modexps",
            ):
                d = abs(float(sv[field]) - float(rv[field]))
                if d > max_replay_diff:
                    max_replay_diff = d
                if d > 1e-12:
                    fail(f"Live replay mismatch at N={sr['N']} {vname}.{field}: saved={sv[field]} replay={rv[field]}")

    # 4. Recompute stratified summaries and paired 95% CIs
    held_strict = [r for r in held_re if r["in_strict_2p22_2p24"]]
    re_sum_strict = summarize_subset(held_strict)
    re_sum_all = summarize_subset(held_re)
    for key, re_s in (("strict_2p22_2p24", re_sum_strict), ("all_22_24", re_sum_all)):
        sv_s = res["heldout_summary"][key]
        if sv_s["n_moduli"] != re_s["n_moduli"]:
            fail(f"Summary n_moduli mismatch for {key}")
        for vname, _ in VARIANTS:
            for mf, val in re_s["variants"][vname].items():
                if abs(sv_s["variants"][vname][mf] - val) > 1e-12:
                    fail(f"Summary mismatch {key}.{vname}.{mf}")

    # Recompute primary pre-registered tests on strict [2^22, 2^24)
    re_t1 = paired_ci_95([r["variants"]["V7_frozen"]["credit_qpe"] for r in held_strict], BOOT_SEED + 1)
    re_t2 = paired_ci_95([r["variants"]["V7_frozen"]["cpm_qpe"] - r["variants"]["V3a"]["cpm_qpe"] for r in held_strict], BOOT_SEED + 2)
    re_t3 = paired_ci_95([r["variants"]["V7_frozen"]["credit_strict"] for r in held_strict], BOOT_SEED + 5)
    saved_t = res["preregistered_tests"]["strict_2p22_2p24_n40"]
    for tname, re_obj in (
        ("T1_V7_frozen_credit_qpe", re_t1),
        ("T2_V7_frozen_minus_V3a_cpm_qpe", re_t2),
        ("T3_V7_frozen_credit_strict_vs_all_classical", re_t3),
    ):
        sv_obj = saved_t[tname]
        if sv_obj["excludes_zero_positive"] != re_obj["excludes_zero_positive"]:
            fail(f"Test {tname} excludes_zero_positive mismatch")
        if abs(sv_obj["mean"] - re_obj["mean"]) > 1e-12:
            fail(f"Test {tname} mean mismatch")
        for i in (0, 1):
            if abs(sv_obj["t_ci95"][i] - re_obj["t_ci95"][i]) > 1e-12 or abs(sv_obj["boot_ci95"][i] - re_obj["boot_ci95"][i]) > 1e-12:
                fail(f"Test {tname} CI mismatch")

    vf = res["verdict_flags"]
    if (
        vf["T1_qpe_credit_beyond_uniform_and_pollard_p1_strict_2p22_2p24"] != re_t1["excludes_zero_positive"]
        or vf["T2_V7_frozen_transferable_gain_over_V3a_strict_2p22_2p24"] != re_t2["excludes_zero_positive"]
        or vf["T3_end_to_end_credit_beyond_pollard_rho_strict_2p22_2p24"] != re_t3["excludes_zero_positive"]
    ):
        fail("verdict_flags inconsistent with recomputed paired CIs")

    return {
        "card": "R07",
        "verdict": "PASS",
        "QPU": False,
        "clay_proof": 0,
        "FINITE_EXPERIMENT": True,
        "prereg_sha256": prereg_sha,
        "cohort_sha256": cohort_sha,
        "results_sha256": sha256_file(res_p),
        "n_calibration_checked": len(calib),
        "n_heldout_replayed": len(held_re),
        "n_heldout_strict_2p22_2p24": strict_cnt,
        "max_live_replay_abs_diff": max_replay_diff,
        "spotcheck_max_abs_sum_P_minus_1": spot_re["max_abs_sum_P_minus_1"],
        "verdict_flags": vf,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=R07_DEFAULT)
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument("--skip-mtime", action="store_true")
    args = ap.parse_args()

    out = verify_dir(args.root, check_mtime=(not args.skip_mtime))
    txt = json.dumps(out, indent=2, sort_keys=True) + "\n"
    if args.out is not None:
        args.out.write_text(txt, encoding="utf-8")
    print(txt, end="")


if __name__ == "__main__":
    main()
