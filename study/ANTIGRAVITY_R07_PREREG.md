# ANTIGRAVITY_R07_PREREG.md — Round 2 Card R07 Pre-Registration: Shor at `2^22`–`2^24`

- **Card:** R07 (C05/C10: Shor at `2^22`–`2^24` with a pre-registered held-out cohort; credit only beyond a classical-only baseline)
- **Committed BEFORE compiling or running any benchmark code:** `2026-11-28T01:49 PT`
- **Flags:** `QPU=false`, `clay_proof=0`, `FINITE_EXPERIMENT=true`.

## 1. Pre-Committed Disjoint Cohorts (`22, 23, 24` Bits, Incl. Strict `[2^22, 2^24)`)

- **Cohorts file:** `R07/ANTIGRAVITY_R07_COHORTS.json`
  - `sha256: eff2f45cf5bc53e2e443ebfae7412c2e861c698ac15b4c0b1d4486817800b901`
- **Calibration / Sanity Cohort (`Seed A = 2026112810`, 30 moduli: 5 `hard_safe_prime` + 5 `random_balanced` per bit size `22, 23, 24`):**
  - `calibration_N_list_sha256: 84cb5d7dd8fd43095c042a9ddbb7d551e118c42112fd364f08968c3fca3d6a6d`
- **Held-Out Cohort (`Seed B = 2026112899`, 60 disjoint moduli: 10 `hard_safe_prime` + 10 `random_balanced` per bit size `22, 23, 24` — of which 40 moduli lie strictly in `[2^22, 2^24)`):**
  - `heldout_N_list_sha256: e0fa69d5f27787af8901d9665eb0c7dcfe445cf28ca76a6d78a287f6a9d4f38f`
  - **Held-out discipline:** Opened **EXACTLY ONCE** after spot-checks and calibration sanity check pass, with ZERO re-tuning.
- **Full-Register Spot-Check Cohort (`Seed = 2026112801`, 6 small balanced semiprimes `N <= 4096`):**
  - Exact `O(Q)` full-register QPE distribution verified (`sum(P) - 1 == 0` within `1e-12`) against `sample_qpe_exact_c` (chi-square / TVD sanity + `qpe_prob_point` exactness) BEFORE opening held-out.

## 2. Frozen Shor Variants (Carried Directly From Round 1 C05/C10 — Zero Re-Tuning)

All variants execute real `powmod(a, d, N)` order testing, real `reduce_to_minimal_order`, and real on-the-fly coprime splitting (never seeing `r, p, q`; accidental `gcd(x, N) > 1` hits skipped and NEVER credited), with register size $t = 2 \cdot \operatorname{bit\_length}(N)$ ($Q = 2^{44}, 2^{46}, 2^{48}$), episode cap $R_{\max} = 8$ runs/episode, and $E = 1{,}000$ independent episodes per modulus per arm (`seed_base = 0x5EED_R07_20261128`):

| Variant | `runs_per_base` | `offset_B` | `mult_set` | `jacobi_filter` | `e21b_x_budget` | Post-Proc Family |
| --- | ---: | ---: | --- | :---: | ---: | --- |
| `V0` | `1` | `0` | `(1,)` | `False` | `0` | Standard CF + Shor split |
| `V2` | `1` | `0` | `(1, 2, 3, 4)` | `False` | `0` | CF + small multiples of last 2 convergents + Shor split |
| `V3a` | `1` | `2` | `(1, 2, 3, 4, 6)` | `False` | `16` | Ekerå 2D Lagrange SVP + E21b split |
| `V7_default` | `4` | `2` | `(1, 2, 3, 4, 6)` | `True` | `16` | Untuned C02/C10 V7 (cross-run LCM reuse) |
| **`V7_frozen`** | **`1`** | **`0`** | **`(1, 2, 3)`** | **`True`** | **`16`** | **C10 winning config (frozen prior to R07)** |

Quantum arm uses the exact $O(1)$-memory zero-truncation-error QPE rejection sampler (`tail_bound = 0.0`, `__int128` exact arithmetic — zero overflow up to $Q = 2^{48}$, zero `UNBOUNDED` exclusions).

## 3. Classical-Only Baselines (0 Quantum Queries)

Evaluated on every modulus $N$ and every variant $\theta$:

1. **`CL_UNIFORM(theta, N)`:** Identical post-processor and episode loop ($R_{\max} = 8, E = 1{,}000$ episodes/N) fed uniform random $m \sim \text{Uniform}(0, Q-1)$.
2. **`CL_SMOOTH_POLLARD_EQ(theta, N)`:** Classical Pollard $p-1$ + smooth-order baseline with 0 quantum runs, budgeted to exact matched modexps $M = \lceil \bar{M}_{\text{quant}}(\theta, N) \rceil$ (stage-1 `e0 = lcm(1..bits)` + sequential prime exponentiations `y <- y^p mod N` up to $M$ modexps, checking `gcd(y-1, N)` and E21b split on `y == 1`, averaged over $E_{\text{cl}} = 200$ random coprime bases per $N$).
3. **`CL_POLLARD_RHO_EQ_MODMULT(theta, N)`:** Classical Brent/Floyd Pollard $\rho$ with 0 quantum runs, budgeted to **exact matched modular multiplications** against $\theta$'s total quantum + classical work:
   $$W_{\text{mm}}(\theta, N) = \left\lceil t \cdot \bar{R}_{\text{quant}}(\theta, N) + 1.5 \cdot \operatorname{bit\_length}(N) \cdot \bar{C}_{\text{modexp}}(\theta, N) \right\rceil$$
   (counting $t$ controlled modmults per quantum run + $1.5n$ modmults per classical modexp; 1 modmult per Pollard $\rho$ squaring step, batched gcd every 16 steps, averaged over $E = 1{,}000$ independent random `(x0, c)` seeds per $N$).

## 4. Pre-Registered Credit Metrics & Kill Rules

Both credit definitions are reported transparently for every stratum (`22b`, `23b`, `24b`, strict `[2^22, 2^24)`, all `22–24b`, and `hard_safe_prime` vs `random_balanced`):

1. **QPE Order-Finding Credit (beyond uniform + equal-modexp Pollard `p-1`/smooth-order):**
   $$\text{credit}_{\text{qpe}}(\theta, N) = p_{\text{quant}}(\theta, N) - \max\big(p_{\text{unif}}(\theta, N),\; p_{\text{smooth\_eq}}(\theta, N)\big)$$
   $$\text{CPM}_{\text{qpe}}(\theta, N) = \frac{\text{credit}_{\text{qpe}}(\theta, N)}{\bar{M}_{\text{quant}}(\theta, N)}$$
2. **Strict End-to-End Credit Beyond ALL Classical-Only Baselines (including equal-modmult Pollard $\rho$):**
   $$\text{credit}_{\text{strict}}(\theta, N) = p_{\text{quant}}(\theta, N) - \max\big(p_{\text{unif}}(\theta, N),\; p_{\text{smooth\_eq}}(\theta, N),\; p_{\text{rho\_eq}}(\theta, N)\big)$$

### Pre-Registered Paired 95% CI Tests (Student-$t$ + 10,000-Resample Bootstrap, Seed `2026112840`)

- **Test 1 (QPE Signal at `2^22`–`2^24`):** Paired 95% CI of $\text{credit}_{\text{qpe}}(\text{V7\_frozen})$ on strict `[2^22, 2^24)` (`n = 40`) and all `22–24b` (`n = 60`).
- **Test 2 (C10 Transferability to `2^22`–`2^24`):** Paired 95% CI of $\Delta\text{CPM}_{\text{qpe}} = \overline{\text{CPM}}_{\text{qpe}}(\text{V7\_frozen}) - \overline{\text{CPM}}_{\text{qpe}}(\text{V3a})$. **Kill rule:** If the 95% CI contains 0 or is negative, report `"no transferable gain over V3a"` and DO NOT re-tune.
- **Test 3 (Strict Classical-Only Dominance Check):** Paired 95% CI of $\text{credit}_{\text{strict}}(\text{V7\_frozen})$ beyond `max(CL_UNIFORM, CL_SMOOTH_POLLARD_EQ, CL_POLLARD_RHO_EQ_MODMULT)`. **Kill rule:** If the 95% CI is $\le 0$ (or contains 0), honestly report `"NO_END_TO_END_CREDIT_OVER_POLLARD_RHO_AT_22_24_BITS"` (no credit claimed over general-purpose classical factoring at `N <= 2^24`; only QPE order-finding credit over uniform + Pollard `p-1` is credited if Test 1 passes).
