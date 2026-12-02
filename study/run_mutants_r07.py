#!/usr/bin/env python3
"""
run_mutants_r07.py — Planted-mutant test suite for verify_r07.py (6 distinct corruptions
tested in BOTH normal Python and `python3 -O` -> 12/12 must be KILLED!).
Uses temporary copies under R2/tmp/ (cleaned up by moving to R2/trash/, never rm or /tmp).

QPU=false, clay_proof=0.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

R07 = Path(__file__).resolve().parent
R2 = R07.parent
TMP_BASE = R2 / "tmp" / "r07_mutants"
TRASH_BASE = R2 / "trash"
VERIFY_PY = R07 / "verify_r07.py"


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def make_copy(dst: Path) -> None:
    if dst.exists():
        shutil.move(str(dst), str(TRASH_BASE / f"old_r07_{dst.name}_{os.getpid()}"))
    dst.mkdir(parents=True, exist_ok=True)
    for fn in ("ANTIGRAVITY_R07_PREREG.md", "ANTIGRAVITY_R07_COHORTS.json", "ANTIGRAVITY_R07_RESULTS.json"):
        shutil.copy2(R07 / fn, dst / fn)


def run_verify(root: Path, opt_O: bool) -> tuple[int, str]:
    cmd = [sys.executable] + (["-O"] if opt_O else []) + [str(VERIFY_PY), "--root", str(root)]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=180)
    return proc.returncode, (proc.stderr.strip() or proc.stdout.strip())[:240]


def main() -> None:
    TRASH_BASE.mkdir(parents=True, exist_ok=True)
    TMP_BASE.mkdir(parents=True, exist_ok=True)

    mutants = [
        "M1_prereg_mtime_after_results",
        "M2_overlap_calib_and_heldout_with_rehash",
        "M3_inflate_credit_strict_ignoring_pollard_rho",
        "M4_tamper_V7_frozen_p_quant_caught_by_live_replay",
        "M5_flip_verdict_flag_T3_false",
        "M6_swap_safe_prime_for_non_safe_prime_in_heldout",
    ]

    rows = []
    all_killed = True

    for mname in mutants:
        mdir = TMP_BASE / mname
        make_copy(mdir)
        pr_p = mdir / "ANTIGRAVITY_R07_PREREG.md"
        co_p = mdir / "ANTIGRAVITY_R07_COHORTS.json"
        re_p = mdir / "ANTIGRAVITY_R07_RESULTS.json"

        if mname == "M1_prereg_mtime_after_results":
            res_mt = re_p.stat().st_mtime
            os.utime(pr_p, (res_mt + 120.0, res_mt + 120.0))

        elif mname == "M2_overlap_calib_and_heldout_with_rehash":
            co = json.loads(co_p.read_text())
            co["heldout_cohort"][0] = dict(co["calibration_cohort"][0])
            held_Ns = [e["N"] for e in co["heldout_cohort"]]
            new_hsha = hashlib.sha256(json.dumps(held_Ns, separators=(",", ":")).encode()).hexdigest()
            co["heldout_N_list_sha256"] = new_hsha
            co_p.write_text(json.dumps(co, indent=2, sort_keys=True) + "\n")
            new_csha = sha256_file(co_p)
            pr_txt = pr_p.read_text()
            old_co = json.loads((R07 / "ANTIGRAVITY_R07_COHORTS.json").read_text())
            pr_txt = pr_txt.replace(sha256_file(R07 / "ANTIGRAVITY_R07_COHORTS.json"), new_csha)
            pr_txt = pr_txt.replace(old_co["heldout_N_list_sha256"], new_hsha)
            pr_p.write_text(pr_txt)
            re_d = json.loads(re_p.read_text())
            re_d["cohort_sha256"] = new_csha
            re_d["prereg_sha256"] = sha256_file(pr_p)
            re_d["heldout_N_list_sha256"] = new_hsha
            re_p.write_text(json.dumps(re_d, indent=2, sort_keys=True) + "\n")
            # Keep prereg mtime <= results mtime so disjointness check is what kills it!
            os.utime(pr_p, (re_p.stat().st_mtime - 10.0, re_p.stat().st_mtime - 10.0))

        elif mname == "M3_inflate_credit_strict_ignoring_pollard_rho":
            re_d = json.loads(re_p.read_text())
            r0 = re_d["heldout_rows"][20]["variants"]["V7_frozen"]
            r0["credit_strict"] = r0["p_quant"] - r0["p_unif"]  # illegally ignore Pollard rho!
            re_p.write_text(json.dumps(re_d, indent=2, sort_keys=True) + "\n")

        elif mname == "M4_tamper_V7_frozen_p_quant_caught_by_live_replay":
            re_d = json.loads(re_p.read_text())
            r0 = re_d["heldout_rows"][20]["variants"]["V7_frozen"]
            r0["p_quant"] = min(1.0, r0["p_quant"] - 0.05)
            r0["credit_qpe"] = r0["p_quant"] - max(r0["p_unif"], r0["p_smooth_eq"])
            r0["cpm_qpe"] = r0["credit_qpe"] / r0["mean_tot_modexps"]
            r0["credit_strict"] = r0["p_quant"] - max(r0["p_unif"], r0["p_smooth_eq"], r0["p_rho_eq_modmult"])
            re_p.write_text(json.dumps(re_d, indent=2, sort_keys=True) + "\n")

        elif mname == "M5_flip_verdict_flag_T3_false":
            re_d = json.loads(re_p.read_text())
            re_d["verdict_flags"]["T3_end_to_end_credit_beyond_pollard_rho_strict_2p22_2p24"] = False
            re_p.write_text(json.dumps(re_d, indent=2, sort_keys=True) + "\n")

        elif mname == "M6_swap_safe_prime_for_non_safe_prime_in_heldout":
            co = json.loads(co_p.read_text())
            # Relabel a random_balanced modulus as hard_safe_prime
            for e in co["heldout_cohort"]:
                if e["kind"] == "random_balanced":
                    e["kind"] = "hard_safe_prime"
                    break
            co_p.write_text(json.dumps(co, indent=2, sort_keys=True) + "\n")
            new_csha = sha256_file(co_p)
            pr_txt = pr_p.read_text().replace(sha256_file(R07 / "ANTIGRAVITY_R07_COHORTS.json"), new_csha)
            pr_p.write_text(pr_txt)
            re_d = json.loads(re_p.read_text())
            re_d["cohort_sha256"] = new_csha
            re_d["prereg_sha256"] = sha256_file(pr_p)
            re_p.write_text(json.dumps(re_d, indent=2, sort_keys=True) + "\n")
            os.utime(pr_p, (re_p.stat().st_mtime - 10.0, re_p.stat().st_mtime - 10.0))

        rc_n, msg_n = run_verify(mdir, opt_O=False)
        rc_o, msg_o = run_verify(mdir, opt_O=True)
        killed = (rc_n != 0 and rc_o != 0)
        if not killed:
            all_killed = False
        rows.append({
            "mutant": mname,
            "normal_rc": rc_n,
            "opt_O_rc": rc_o,
            "killed_both": killed,
            "normal_msg": msg_n,
            "opt_O_msg": msg_o,
        })
        print(f"  [{mname}] normal_rc={rc_n} -O_rc={rc_o} killed={killed}", flush=True)
        shutil.move(str(mdir), str(TRASH_BASE / f"done_r07_{mname}_{os.getpid()}"))

    out_obj = {
        "card": "R07",
        "QPU": False,
        "clay_proof": 0,
        "total_mutants": len(mutants),
        "killed_normal": sum(1 for r in rows if r["normal_rc"] != 0),
        "killed_opt_O": sum(1 for r in rows if r["opt_O_rc"] != 0),
        "all_killed_both_modes": all_killed,
        "mutants": rows,
    }
    (R07 / "ANTIGRAVITY_R07_MUTANTS.json").write_text(
        json.dumps(out_obj, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(f"=== R07 MUTANTS: {out_obj['killed_normal']}/{len(mutants)} normal, {out_obj['killed_opt_O']}/{len(mutants)} -O ===", flush=True)
    if not all_killed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
