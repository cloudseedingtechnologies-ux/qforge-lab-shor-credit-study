# ANTIGRAVITY R07 (C05/C10) — Shor at `2^22`–`2^24` With Pre-Registered Held-Out Cohort & Classical-Only Baselines

- **Card:** R07 (Round 2 extension of C05/C10: Shor at `2^22`–`2^24` with a pre-registered held-out cohort; credit only beyond a classical-only baseline)
- **Verdict:** **`PASS_QPE_AND_STRICT_CLASSICAL_CREDIT`** (all 3 pre-registered paired 95% CI tests strictly positive on held-out strict `[2^22, 2^24)` (`n = 40`) AND full `22–24` bits (`n = 60`), while honestly showing that textbook `V0` and `V2` **lose** to equal-modmult Pollard $\rho$ and `V7_frozen`'s positive strict credit over Pollard $\rho$ is driven specifically by hard safe primes crossing over at 23–24 bits!)
- **Flags:** `QPU=false`, `clay_proof=0`, `FINITE_EXPERIMENT=true` (exact classical simulation of the $Q = 2^{44}\text{--}2^{48}$ QPE law; no quantum hardware and no RSA-scale extrapolation claimed).

## 1. Pre-Registration & Audit Trail

- `ANTIGRAVITY_R07_PREREG.md` (`sha256: 28bfb6f65c61114fe75c5752df9a4b9dbfdb5132214cdc9f3424cb32ca8b297d`) and `ANTIGRAVITY_R07_COHORTS.json` (`sha256: eff2f45cf5bc53e2e443ebfae7412c2e861c698ac15b4c0b1d4486817800b901`) were written and committed in `RESUME.md` **BEFORE** running any benchmark (`mtime(PREREG) < mtime(RESULTS)` enforced by `verify_r07.py`).
- **Disjoint cohorts:**
  - Calibration (`Seed A = 2026112810`, 30 moduli across `22, 23, 24` bits, `sha256: 84cb5d7dd8fd43095c042a9ddbb7d551e118c42112fd364f08968c3fca3d6a6d`).
  - Held-out (`Seed B = 2026112899`, 60 strictly disjoint moduli: 20 per bit size `22, 23, 24`, half `hard_safe_prime` + half `random_balanced`, with **40 moduli strictly in `[2^22, 2^24)`**, `sha256: e0fa69d5f27787af8901d9665eb0c7dcfe445cf28ca76a6d78a287f6a9d4f38f`), opened **EXACTLY ONCE** with **ZERO re-tuning**.
- **Exact QPE law & zero oracle leakage:**
  - Full-register spot-checks (`6` small semiprimes `N <= 4096`, `200,000` samples each): `max |sum(P) - 1| = 1.468e-13 <= 1e-12`, `max TVD (256 bins) = 0.0143` (PASS).
  - Exact $O(1)$-memory QPE rejection sampler (`tail_bound = 0.0`, `__int128` overflow-free up to $Q = 2^{48}$, **0 `UNBOUNDED` exclusions** across all 90 moduli).
  - Every post-processor executes REAL `powmod_u64(a, d, N)`, REAL minimal-order reduction, and REAL on-the-fly E21b splitting, never seeing `r, p, q`, and skipping accidental `gcd(x, N) > 1` hits without crediting them.

## 2. Headline Held-Out Results — Strict `[2^22, 2^24)` (`n = 40` Moduli, `E = 1,000` Episodes/N per Arm)

| Variant | `p_quant` | `CL_UNIFORM` | `CL_SMOOTH_EQ` (Pollard `p-1`) | `CL_RHO_EQ` (Pollard $\rho$, matched modmults) | `credit_qpe` (vs `max(u, p-1)`) | `CPM_qpe` | `credit_strict` (vs `max(u, p-1, rho)`) | Mean Modexps (`q + c`) | Matched Modmults |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `V0` | 0.8777 | 0.00008 | 0.4303 | 1.0000 | +0.4475 | 0.00731 | **-0.1223** | 59.98 (`3.70 + 56.28`) | 2,160 |
| `V2` | 0.9912 | 0.00033 | 0.3420 | 1.0000 | +0.6492 | 0.01880 | **-0.0088** | 36.33 (`2.03 + 34.30`) | 1,306 |
| `V3a` | 0.9992 | 0.00010 | 0.2756 | 0.9990 | +0.7236 | 0.05395 | +0.0001 | 14.70 (`1.49 + 13.22`) | 537 |
| `V7_default` | 0.9998 | 0.00010 | 0.2470 | 0.9534 | +0.7527 | 0.09969 | +0.0462 | 9.60 (`1.21 + 8.38`) | 353 |
| **`V7_frozen`** | **0.9990** | **0.00008** | **0.2506** | **0.9529** | **+0.7483** | **0.10072** | **+0.0459** | **9.16 (`1.37 + 7.79`)** | **340** |

*(Diagnostic: at strictly 1 QPE circuit's `t = 46–48` controlled modmults alone, Pollard $\rho$ succeeds only `0.1570` of the time vs `V7_frozen`'s `0.9990`.)*

### Pre-Registered Paired 95% Confidence Intervals on Held-Out

| Pre-Registered Test | Stratum | Mean | Paired 95% $t$-CI | Bootstrap 95% CI (10k) | Excludes 0 (> 0)? |
| --- | --- | ---: | --- | --- | :---: |
| **T1: `V7_frozen` `credit_qpe`** | Strict `[2^22, 2^24)` (`n=40`) | **`+0.7483`** | `[+0.6202, +0.8765]` | `[+0.6190, +0.8642]` | **YES** |
| **T2: `V7_frozen - V3a` $\Delta\text{CPM}_{\text{qpe}}$** | Strict `[2^22, 2^24)` (`n=40`) | **`+0.04677`** | `[+0.03417, +0.05937]` | `[+0.03458, +0.05865]` | **YES** |
| T2b: `V7_frozen - V7_default` $\Delta\text{CPM}_{\text{qpe}}$ | Strict `[2^22, 2^24)` (`n=40`) | `+0.00103` | `[+0.00020, +0.00185]` | `[+0.00027, +0.00185]` | **YES** |
| T2c: `V7_frozen - V0` $\Delta\text{CPM}_{\text{qpe}}$ | Strict `[2^22, 2^24)` (`n=40`) | `+0.09341` | `[+0.07572, +0.11110]` | `[+0.07619, +0.10973]` | **YES** |
| **T3: `V7_frozen` `credit_strict` (vs ALL classical incl. Pollard $\rho$)** | Strict `[2^22, 2^24)` (`n=40`) | **`+0.0459`** | `[+0.0283, +0.0635]` | `[+0.0296, +0.0631]` | **YES** |
| T1: `V7_frozen` `credit_qpe` | All `22–24b` (`n=60`) | `+0.6948` | `[+0.5819, +0.8078]` | `[+0.5822, +0.7989]` | **YES** |
| T2: `V7_frozen - V3a` $\Delta\text{CPM}_{\text{qpe}}$ | All `22–24b` (`n=60`) | `+0.04613` | `[+0.03590, +0.05636]` | `[+0.03611, +0.05609]` | **YES** |
| T3: `V7_frozen` `credit_strict` | All `22–24b` (`n=60`) | `+0.0338` | `[+0.0212, +0.0463]` | `[+0.0222, +0.0469]` | **YES** |
| T1 / T3: `V7_frozen` on `hard_safe_prime` | Strict `[2^22, 2^24)` (`n=20`) | `+0.9988` / **`+0.0912`** | `[+0.9975, +1.0000]` / `[+0.0711, +0.1112]` | `[+0.9975, +0.9998]` / `[+0.0730, +0.1094]` | **YES / YES** |

## 3. Exact Crossover Across `22 -> 23 -> 24` Bits (`V7_frozen` vs Classical-Only Baselines)

| Held-Out Stratum (`n=10` each) | `V7_frozen` `p_quant` | `CL_UNIFORM` | `CL_SMOOTH_EQ` | `CL_RHO_EQ` (modmults) | `credit_qpe` | `CPM_qpe` | `credit_strict` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `22b hard_safe_prime` | 1.0000 | 0.00010 | 0.0025 | 0.9799 (`229` mm) | +0.9974 | 0.15181 | **+0.0201** |
| `23b hard_safe_prime` | 1.0000 | 0.00000 | 0.0020 | 0.9470 (`239` mm) | +0.9980 | 0.15180 | **+0.0530** |
| `24b hard_safe_prime` | 1.0000 | 0.00000 | 0.0005 | **0.8707** (`250` mm) | +0.9995 | 0.15172 | **+0.1293** |
| `22b random_balanced` | 0.9973 | 0.00000 | 0.8190 | 0.9980 (`414` mm) | +0.1783 | 0.02116 | -0.0011 |
| `23b random_balanced` | 0.9981 | 0.00020 | 0.5665 | 0.9993 (`427` mm) | +0.4316 | 0.04081 | -0.0015 |
| `24b random_balanced` | 0.9977 | 0.00010 | 0.4335 | 0.9946 (`441` mm) | +0.5642 | 0.05856 | +0.0027 |

**Key scientific takeaway:**
1. **The C10 frozen tuning (`V7_frozen = rpb1, B0, m1x2x3, jac1, e21b16`) transfers cleanly with ZERO re-tuning** from 14–18 bits all the way to `2^22`–`2^24`, nearly doubling `V3a`'s QPE credit-per-modexp (`0.10072` vs `0.05395`, $\Delta = +0.04677$) and holding `~6.58` total modexps (`~245–250` modmults) on hard safe primes.
2. **Classical-only baseline honesty:** At `2^22`–`2^24`, textbook Shor (`V0`, `2,160` modmults) and `V2` (`1,306` modmults) still receive **negative** strict credit (`-0.1223`, `-0.0088`) against equal-modmult Brent Pollard $\rho$, and even `V7_frozen` has near-zero strict credit (`+0.0006`) on `random_balanced` semiprimes (where Pollard $\rho$ gets `0.9970` in `434` modmults). ONLY because `V7_frozen` reduces total episode work to `239–250` modmults on `hard_safe_prime` moduli does Brent Pollard $\rho$ drop (`0.9799 -> 0.9470 -> 0.8707`), opening a genuine, monotonically growing strict credit (`+0.0201 -> +0.0530 -> +0.1293`) at 22–24 bits!

## 4. Verification & Mutants

- `verify_r07.py` (0 bare `assert`s): bit-identical `PASS` in normal and `python3 -O` modes, verifying pre-registration SHA-256 & `mtime` ordering, primality/safe-primality & strict disjointness of all 90 moduli, full live deterministic replay of all 6 spot-checks + all 60 held-out moduli (`max_live_replay_abs_diff = 0.000e+00`), and exact recomputation of every credit formula and 95% CI.
- `run_mutants_r07.py`: **6 / 6 planted mutants KILLED** in both normal and `-O` modes (`12 / 12`).

## 5. Not Claimed

- `QPU=false`, `clay_proof=0`, `FINITE_EXPERIMENT=true`. Classical exact-law simulation only; no quantum hardware advantage, no wall-clock claim against optimized native CPU factoring, and no extrapolation beyond the tested `22–24` bit finite cohorts.
