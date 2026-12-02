#!/usr/bin/env python3
"""
ANTIGRAVITY_r07_make_cohorts.py — Deterministic generator for Round 2 Card R07
(Shor at 2^22--2^24 with pre-registered held-out cohort).

Generates strictly disjoint:
  - calibration_cohort (Seed A = 2026112810): 30 moduli (10 per bit stratum 22, 23, 24:
    5 hard_safe_prime + 5 random_balanced).
  - heldout_cohort (Seed B = 2026112899): 60 moduli (20 per bit stratum 22, 23, 24:
    10 hard_safe_prime + 10 random_balanced) -> 40 moduli strictly in [2^22, 2^24)
    and 60 moduli across 22--24 bits!
  - spotcheck_small_N: 10 small balanced semiprimes (N <= 4000) for exact full-register
    verification of QPE distribution & rejection sampler.

QPU=false, clay_proof=0, FINITE_EXPERIMENT=true.
"""
from __future__ import annotations

import hashlib
import json
import math
import random
from pathlib import Path
from typing import Dict, List, Set, Tuple

R07 = Path(__file__).resolve().parent
SEED_CALIB = 2026112810
SEED_HELDOUT = 2026112899
SEED_SPOT = 2026112801


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n in (2, 3, 5, 7):
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    d = 5
    while d * d <= n:
        if n % d == 0 or n % (d + 2) == 0:
            return False
        d += 6
    return True


def is_safe_prime(p: int) -> bool:
    return is_prime(p) and is_prime((p - 1) // 2)


def primes_in_range(lo: int, hi: int, safe_only: bool) -> List[int]:
    out = []
    for x in range(max(3, lo | 1), hi + 1, 2):
        if safe_only:
            if is_safe_prime(x):
                out.append(x)
        else:
            if is_prime(x):
                out.append(x)
    return out


def sample_stratum(
    rng: random.Random,
    bits: int,
    kind: str,
    count: int,
    used_N: Set[int],
) -> List[Dict]:
    """Sample `count` distinct balanced semiprimes N = p*q with N.bit_length() == bits."""
    lo_N = 1 << (bits - 1)
    hi_N = (1 << bits) - 1
    p_lo = int(math.isqrt(lo_N) * 0.72)
    p_hi = int(math.isqrt(hi_N) * 1.38)
    safe = (kind == "hard_safe_prime")
    pool = primes_in_range(p_lo, p_hi, safe_only=safe)
    if len(pool) < 5:
        raise RuntimeError(f"Prime pool too small for bits={bits} kind={kind}: {len(pool)}")

    rows: List[Dict] = []
    attempts = 0
    while len(rows) < count:
        attempts += 1
        if attempts > 500_000:
            raise RuntimeError(f"Could not sample {count} moduli for bits={bits} kind={kind}")
        p = rng.choice(pool)
        q = rng.choice(pool)
        if p == q:
            continue
        if p > q:
            p, q = q, p
        # Balanced: p/q > 0.5
        if 2 * p <= q:
            continue
        N = p * q
        if N < lo_N or N > hi_N or N.bit_length() != bits:
            continue
        if N in used_N:
            continue
        used_N.add(N)
        t = 2 * bits
        rows.append({
            "N": N,
            "p": p,
            "q": q,
            "bits": bits,
            "t": t,
            "Q": 1 << t,
            "kind": kind,
            "in_strict_2p22_2p24": ((1 << 22) <= N <= (1 << 24)),
        })
    rows.sort(key=lambda r: r["N"])
    return rows


def build_cohorts() -> Dict:
    used: Set[int] = set()
    rng_cal = random.Random(SEED_CALIB)
    rng_ho = random.Random(SEED_HELDOUT)

    calib: List[Dict] = []
    heldout: List[Dict] = []

    for bits in (22, 23, 24):
        calib.extend(sample_stratum(rng_cal, bits, "hard_safe_prime", 5, used))
        calib.extend(sample_stratum(rng_cal, bits, "random_balanced", 5, used))

    for bits in (22, 23, 24):
        heldout.extend(sample_stratum(rng_ho, bits, "hard_safe_prime", 10, used))
        heldout.extend(sample_stratum(rng_ho, bits, "random_balanced", 10, used))

    # Small spot-check semiprimes (N <= 4000) for exact full-register QPE validation
    rng_sp = random.Random(SEED_SPOT)
    used_sp: Set[int] = set()
    spot: List[Dict] = []
    for bits in (10, 11, 12):
        spot.extend(sample_stratum(rng_sp, bits, "random_balanced", 2, used_sp))

    calib_Ns = [r["N"] for r in calib]
    held_Ns = [r["N"] for r in heldout]
    if set(calib_Ns) & set(held_Ns):
        raise RuntimeError("Overlap between calibration and held-out cohorts!")

    calib_list_sha = hashlib.sha256(json.dumps(calib_Ns, separators=(",", ":")).encode()).hexdigest()
    held_list_sha = hashlib.sha256(json.dumps(held_Ns, separators=(",", ":")).encode()).hexdigest()

    return {
        "card": "R07",
        "QPU": False,
        "clay_proof": 0,
        "FINITE_EXPERIMENT": True,
        "seeds": {
            "calibration": SEED_CALIB,
            "heldout": SEED_HELDOUT,
            "spotcheck": SEED_SPOT,
        },
        "n_calibration": len(calib),
        "n_heldout": len(heldout),
        "n_heldout_strict_2p22_2p24": sum(1 for r in heldout if r["in_strict_2p22_2p24"]),
        "calibration_N_list_sha256": calib_list_sha,
        "heldout_N_list_sha256": held_list_sha,
        "calibration_cohort": calib,
        "heldout_cohort": heldout,
        "spotcheck_small_N": spot,
    }


def main() -> None:
    R07.mkdir(parents=True, exist_ok=True)
    payload = build_cohorts()
    out_p = R07 / "ANTIGRAVITY_R07_COHORTS.json"
    out_p.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    cohort_sha = hashlib.sha256(out_p.read_bytes()).hexdigest()
    print(f"WROTE {out_p}")
    print(f"COHORT_FILE_SHA256: {cohort_sha}")
    print(f"CALIB_N_LIST_SHA256: {payload['calibration_N_list_sha256']} (n={payload['n_calibration']})")
    print(f"HELDOUT_N_LIST_SHA256: {payload['heldout_N_list_sha256']} (n={payload['n_heldout']}, strict [2^22,2^24]={payload['n_heldout_strict_2p22_2p24']})")
    print("CALIB_NS:", [r["N"] for r in payload["calibration_cohort"]])


if __name__ == "__main__":
    main()
