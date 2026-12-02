/*
 * ANTIGRAVITY_r07_shor_core.c — Fast, zero-oracle-leakage, exact O(1)-memory QPE rejection
 * sampler + real modular-exponentiation post-processors + classical-only baselines
 * (Uniform control, Equal-Modexp Pollard p-1/smooth-order, Equal-Modmult Brent Pollard rho)
 * for Round 2 Card R07 (Shor at 2^22--2^24, Q up to 2^48).
 *
 * Strictly zero oracle leakage:
 *   - Only `sample_qpe_exact_c(r, Q, &st)` knows the true order r (simulating the QPE register).
 *   - Every post-processor receives ONLY (m, Q, N, a) and performs REAL powmod_u64(a, d, N),
 *     REAL minimal-order reduction, and REAL on-the-fly E21b splitting (skipping & never
 *     crediting accidental gcd(x, N) > 1).
 *
 * Overflow safety at N < 2^24, Q = 2^48:
 *   - u128 / i128 used for all Q*r, Q*k, and 2D Lagrange SVP norms (max ~ 10^30 << 1.7e38).
 *   - Q = 2^48 is exact in IEEE-754 double (53-bit significand).
 *
 * QPU=false, clay_proof=0, FINITE_EXPERIMENT=true.
 */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef __int128 i128;
typedef unsigned __int128 u128;

static inline uint64_t splitmix64(uint64_t *state) {
    uint64_t z = (*state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static inline double rand_u01(uint64_t *st) {
    return (double)(splitmix64(st) >> 11) * (1.0 / 9007199254740992.0);
}

static inline uint64_t rand_below(uint64_t *st, uint64_t bound) {
    if (bound <= 1) return 0;
    uint64_t threshold = (-bound) % bound;
    for (;;) {
        uint64_t x = splitmix64(st);
        if (x >= threshold) return x % bound;
    }
}

static inline uint64_t gcd_u64(uint64_t a, uint64_t b) {
    while (b != 0) {
        uint64_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static inline uint64_t lcm_u64_capped(uint64_t a, uint64_t b, uint64_t cap) {
    if (a == 0 || b == 0) return 0;
    uint64_t g = gcd_u64(a, b);
    u128 prod = (u128)(a / g) * (u128)b;
    if (prod >= (u128)cap) return 0;
    return (uint64_t)prod;
}

static inline uint64_t powmod_u64(uint64_t base, uint64_t exp, uint64_t mod) {
    uint64_t res = 1 % mod;
    uint64_t b = base % mod;
    while (exp > 0) {
        if (exp & 1ULL) res = (uint64_t)(((u128)res * (u128)b) % (u128)mod);
        b = (uint64_t)(((u128)b * (u128)b) % (u128)mod);
        exp >>= 1;
    }
    return res;
}

static inline int jacobi_u64(uint64_t a, uint64_t n) {
    a %= n;
    int t = 1;
    while (a != 0) {
        while ((a & 1ULL) == 0) {
            a >>= 1;
            uint64_t r = n & 7ULL;
            if (r == 3 || r == 5) t = -t;
        }
        uint64_t tmp = a; a = n; n = tmp;
        if ((a & 3ULL) == 3 && (n & 3ULL) == 3) t = -t;
        a %= n;
    }
    return (n == 1) ? t : 0;
}

/* Exact order of a mod N=p*q (used ONLY by quantum oracle simulator, NEVER passed to post-processor!) */
static uint64_t exact_order_oracle_only(uint64_t a, uint64_t N, uint64_t p, uint64_t q) {
    uint64_t phi = (p - 1) * (q - 1);
    uint64_t d = phi;
    uint64_t rem = phi;
    for (uint64_t f = 2; f * f <= rem; f += (f == 2 ? 1 : 2)) {
        if (rem % f == 0) {
            while (rem % f == 0) rem /= f;
            while (d % f == 0 && powmod_u64(a, d / f, N) == 1) d /= f;
        }
    }
    if (rem > 1) {
        while (d % rem == 0 && powmod_u64(a, d / rem, N) == 1) d /= rem;
    }
    return d;
}

/* Exact QPE point probability P(m | r, Q) for spot-check verification */
double qpe_prob_exact_c(uint64_t m, uint64_t r, uint64_t Q) {
    uint64_t q0 = Q / r;
    uint64_t R = Q % r;
    uint64_t L1 = q0 + 1, L0 = q0;
    uint64_t c1 = R, c0 = r - R;
    double dQ = (double)Q;
    double inv_Q2 = 1.0 / (dQ * dQ);
    uint64_t u = (uint64_t)(((u128)m * (u128)r) % (u128)Q);
    if (u > (Q >> 1)) u = Q - u;
    if (u == 0) {
        return ((double)c1 * (double)L1 * (double)L1 + (double)c0 * (double)L0 * (double)L0) * inv_Q2;
    }
    double st = sin(M_PI * ((double)u / dQ));
    double inv_st2 = 1.0 / (st * st);
    double tot = 0.0;
    if (c1 > 0) {
        uint64_t v1 = (uint64_t)(((u128)L1 * (u128)u) % (u128)Q);
        if (v1 > (Q >> 1)) v1 = Q - v1;
        double s1 = sin(M_PI * ((double)v1 / dQ));
        tot += (double)c1 * (s1 * s1) * inv_st2;
    }
    if (c0 > 0) {
        uint64_t v0 = (uint64_t)(((u128)L0 * (u128)u) % (u128)Q);
        if (v0 > (Q >> 1)) v0 = Q - v0;
        double s0 = sin(M_PI * ((double)v0 / dQ));
        tot += (double)c0 * (s0 * s0) * inv_st2;
    }
    return tot * inv_Q2;
}

/* Exact O(1)-memory zero-truncation-error QPE rejection sampler */
uint64_t sample_qpe_exact_c(uint64_t r, uint64_t Q, uint64_t *st) {
    if (r <= 1) return 0;
    if (Q % r == 0) {
        return rand_below(st, r) * (Q / r);
    }
    uint64_t x0 = rand_below(st, r);
    uint64_t L = (Q - 1 - x0) / r + 1;
    double dQ = (double)Q, dL = (double)L, dr = (double)r;
    double inv_4Lr2 = dQ / (4.0 * dL * dr * dr);
    double env_core = dL / dQ;
    double env_d2 = inv_4Lr2 / 2.25;
    if (env_d2 > env_core) env_d2 = env_core;
    double w_core = 3.0 * env_core;
    double w_d2 = 2.0 * env_d2;
    double w_tail = 2.0 * inv_4Lr2;
    double w_tot = w_core + w_d2 + w_tail;
    double p_core = w_core / w_tot;
    double p_core_d2 = (w_core + w_d2) / w_tot;

    u128 two_r = (u128)2 * (u128)r;
    uint64_t max_delta = (Q / (2 * r)) + 3;

    for (;;) {
        uint64_t k = rand_below(st, r);
        double u_mix = rand_u01(st);
        int64_t delta;
        double env;
        if (u_mix < p_core) {
            delta = (int64_t)rand_below(st, 3) - 1;
            env = env_core;
        } else if (u_mix < p_core_d2) {
            delta = (rand_u01(st) < 0.5) ? 2 : -2;
            env = env_d2;
        } else {
            double u_t = 1.0 - rand_u01(st);
            if (u_t < 1.0 / (double)(max_delta + 2)) continue;
            uint64_t j = (uint64_t)(1.0 / u_t);
            if (j < 1) j = 1;
            uint64_t d = j + 2;
            if (d > max_delta) continue;
            delta = (rand_u01(st) < 0.5) ? (int64_t)d : -(int64_t)d;
            env = inv_4Lr2 / ((double)j * (double)(j + 1));
        }

        int64_t c_k = (int64_t)(((u128)2 * (u128)k * (u128)Q + (u128)r) / two_r);
        int64_t m_lo, m_hi;
        if (k == 0) {
            m_lo = -((int64_t)((Q - 1) / (2 * r)));
            m_hi = (int64_t)((Q - 1) / (2 * r));
        } else {
            m_lo = (int64_t)(((u128)(2 * k - 1) * (u128)Q + two_r - 1) / two_r);
            m_hi = (int64_t)(((u128)(2 * k + 1) * (u128)Q - 1) / two_r);
        }
        int64_t m_raw = c_k + delta;
        if (m_raw < m_lo || m_raw > m_hi) continue;

        i128 diff = (i128)m_raw * (i128)r - (i128)k * (i128)Q;
        uint64_t u_int = (uint64_t)(diff < 0 ? -diff : diff);
        double p_exact;
        if (u_int == 0) {
            p_exact = env_core;
        } else {
            double th = M_PI * ((double)u_int / dQ);
            uint64_t v = (uint64_t)(((u128)L * (u128)u_int) % (u128)Q);
            if (v > (Q >> 1)) v = Q - v;
            double s = sin(M_PI * ((double)v / dQ)) / sin(th);
            p_exact = (s * s) / (dQ * dL);
        }

        if (rand_u01(st) * env <= p_exact) {
            int64_t mm = m_raw % (int64_t)Q;
            if (mm < 0) mm += (int64_t)Q;
            return (uint64_t)mm;
        }
    }
}

/* 2D Lagrange SVP (zero overflow at Q <= 2^48 via i128) */
uint64_t lagrange_2d_svp_c(uint64_t j, uint64_t Q) {
    i128 v1x = (i128)2 * (i128)j;
    i128 v1y = 1;
    i128 v2x = (i128)2 * (i128)Q;
    i128 v2y = 0;
    i128 n1 = v1x * v1x + v1y * v1y;
    i128 n2 = v2x * v2x + v2y * v2y;
    if (n1 > n2) {
        i128 tx = v1x, ty = v1y, tn = n1;
        v1x = v2x; v1y = v2y; n1 = n2;
        v2x = tx;  v2y = ty;  n2 = tn;
    }
    for (;;) {
        if (n1 == 0) break;
        i128 dot = v1x * v2x + v1y * v2y;
        i128 mu = (dot >= 0) ? ((2 * dot + n1) / (2 * n1)) : (-((2 * (-dot) + n1) / (2 * n1)));
        if (mu == 0) break;
        v2x -= mu * v1x;
        v2y -= mu * v1y;
        n2 = v2x * v2x + v2y * v2y;
        if (n2 >= n1) break;
        i128 tx = v1x, ty = v1y, tn = n1;
        v1x = v2x; v1y = v2y; n1 = n2;
        v2x = tx;  v2y = ty;  n2 = tn;
    }
    i128 res = v1y < 0 ? -v1y : v1y;
    return (uint64_t)res;
}

static int cf_denoms_c(uint64_t m, uint64_t Q, uint64_t N, uint64_t *out_q, int max_out) {
    uint64_t q0 = 1, q1 = 0;
    uint64_t a = m, b = Q;
    int cnt = 0;
    while (b != 0) {
        uint64_t t = a / b;
        uint64_t rem = a - t * b;
        a = b;
        b = rem;
        u128 q_next = (u128)t * (u128)q1 + (u128)q0;
        if (q_next >= (u128)N) break;
        q0 = q1;
        q1 = (uint64_t)q_next;
        if (cnt < max_out) out_q[cnt++] = q1;
    }
    return cnt;
}

/* Classical reduction of a valid order multiple d (a^d == 1 mod N) to minimal order r */
static uint64_t reduce_minimal_order_c(uint64_t a, uint64_t d, uint64_t N, uint64_t *cmod_cnt) {
    uint64_t cur = d;
    uint64_t rem = d;
    for (uint64_t f = 2; f * f <= rem; f += (f == 2 ? 1 : 2)) {
        if (rem % f == 0) {
            while (rem % f == 0) rem /= f;
            while (cur % f == 0) {
                (*cmod_cnt)++;
                if (powmod_u64(a, cur / f, N) == 1) cur /= f;
                else break;
            }
        }
    }
    if (rem > 1 && cur % rem == 0) {
        (*cmod_cnt)++;
        if (powmod_u64(a, cur / rem, N) == 1) cur /= rem;
    }
    return cur;
}

/* Honest on-the-fly splitting (standard Shor + E21b); accidental gcd(x,N)>1 skipped & NEVER credited! */
static int try_split_from_order_c(
    uint64_t a, uint64_t r_found, uint64_t N, int e21b_budget,
    uint64_t *st, uint64_t *cmod_cnt, uint64_t *accidental_gcd_skips
) {
    /* 1. Standard Shor split on base a */
    if ((r_found & 1ULL) == 0) {
        (*cmod_cnt)++;
        uint64_t x = powmod_u64(a, r_found >> 1, N);
        if (x != 1 && x != N - 1) {
            uint64_t g1 = gcd_u64(x - 1, N);
            if (g1 > 1 && g1 < N) return 1;
            uint64_t g2 = gcd_u64(x + 1, N);
            if (g2 > 1 && g2 < N) return 1;
        }
    }
    if (e21b_budget <= 0) return 0;

    /* 2. Ekerå [E21b] split on random coprime x (NEVER crediting gcd(x,N)>1!) */
    uint64_t o = r_found;
    int t2 = 0;
    while ((o & 1ULL) == 0) { o >>= 1; t2++; }

    int tried = 0;
    int guard = 0;
    while (tried < e21b_budget && guard < e21b_budget * 8) {
        guard++;
        uint64_t x = 2 + rand_below(st, N - 3);
        if (gcd_u64(x, N) != 1) {
            (*accidental_gcd_skips)++;
            continue;
        }
        tried++;
        (*cmod_cnt)++;
        uint64_t y = powmod_u64(x, o, N);
        if (y == 1 || y == N - 1) continue;
        for (int s = 0; s < t2; s++) {
            uint64_t y2 = (uint64_t)(((u128)y * (u128)y) % (u128)N);
            if (y2 == 1) {
                uint64_t g1 = gcd_u64(y - 1, N);
                if (g1 > 1 && g1 < N) return 1;
                uint64_t g2 = gcd_u64(y + 1, N);
                if (g2 > 1 && g2 < N) return 1;
                break;
            }
            if (y2 == N - 1) break;
            y = y2;
        }
    }
    return 0;
}

static uint64_t pick_base_c(uint64_t N, int jacobi_filter, uint64_t *st, uint64_t *accidental_gcd_skips) {
    for (;;) {
        uint64_t a = 2 + rand_below(st, N - 3);
        if (gcd_u64(a, N) != 1) {
            (*accidental_gcd_skips)++;
            continue;
        }
        if (jacobi_filter && jacobi_u64(a, N) != -1) continue;
        return a;
    }
}

typedef struct {
    int use_svp;          /* 0 = CF (V0/V2), 1 = Lagrange 2D SVP (V3a/V7) */
    int runs_per_base;    /* 1 or 4 */
    int offset_B;         /* 0, 1, 2 */
    int n_mults;          /* length of mults[] */
    uint64_t mults[8];    /* e.g. {1}, {1,2,3}, {1,2,3,4,6} */
    int jacobi_filter;    /* 0 or 1 */
    int e21b_x_budget;    /* 0 or 16 */
    int max_runs_ep;      /* 8 */
} VariantConfig;

typedef struct {
    uint64_t factored;
    uint64_t total_qruns;
    uint64_t total_cmod;
    uint64_t accidental_gcd_skips;
} EpisodeArmResult;

/* Run `n_episodes` full end-to-end episodes (quantum OR uniform control) for one (N, variant). */
void run_shor_arm_c(
    uint64_t N,
    uint64_t p,
    uint64_t q,
    uint64_t Q,
    const VariantConfig *cfg,
    int is_uniform,
    uint64_t n_episodes,
    uint64_t seed,
    EpisodeArmResult *out
) {
    memset(out, 0, sizeof(*out));
    uint64_t st_base = seed ^ 0x123456789ABCDEF1ULL;
    uint64_t st_qpe  = seed ^ 0xFEDCBA9876543211ULL;
    uint64_t st_spl  = seed ^ 0x55555555AAAAAAAAULL;
    uint64_t mask = Q - 1;
    static const int64_t offs[5] = {0, 1, -1, 2, -2};
    static const int n_off_B[3] = {1, 3, 5};

    for (uint64_t ep = 0; ep < n_episodes; ep++) {
        int runs_used = 0;
        int ep_ok = 0;

        while (runs_used < cfg->max_runs_ep && !ep_ok) {
            uint64_t a = pick_base_c(N, cfg->jacobi_filter, &st_base, &out->accidental_gcd_skips);
            /* r_true is computed ONLY for the quantum sampling oracle (never passed to post-proc!) */
            uint64_t r_true = is_uniform ? 0 : exact_order_oracle_only(a, N, p, q);

            uint64_t pool[16];
            int npool = 0;
            uint64_t cum_lcm = 1;
            int step_cap = cfg->runs_per_base;
            if (runs_used + step_cap > cfg->max_runs_ep) step_cap = cfg->max_runs_ep - runs_used;

            for (int step = 0; step < step_cap && !ep_ok; step++) {
                uint64_t m = is_uniform ? (splitmix64(&st_qpe) & mask) : sample_qpe_exact_c(r_true, Q, &st_qpe);
                runs_used++;
                out->total_qruns++;

                uint64_t d_hit = 0;
                uint64_t anchor = 0;

                if (!cfg->use_svp) {
                    /* CF path (V0 or V2) */
                    uint64_t denoms[96];
                    int nd = cf_denoms_c(m, Q, N, denoms, 96);
                    if (cfg->n_mults <= 1) {
                        /* V0: test all convergents >= 1 */
                        for (int i = 0; i < nd; i++) {
                            if (denoms[i] >= 1) {
                                out->total_cmod++;
                                if (powmod_u64(a, denoms[i], N) == 1) { d_hit = denoms[i]; break; }
                            }
                        }
                    } else {
                        /* V2: test convergents >= 2, then mults of last 2 convergents */
                        uint64_t nt[96];
                        int nnt = 0;
                        for (int i = 0; i < nd; i++) if (denoms[i] >= 2) nt[nnt++] = denoms[i];
                        for (int i = 0; i < nnt; i++) {
                            out->total_cmod++;
                            if (powmod_u64(a, nt[i], N) == 1) { d_hit = nt[i]; break; }
                        }
                        if (!d_hit && nnt > 0) {
                            uint64_t targets[2];
                            int ntar = 0;
                            targets[ntar++] = nt[nnt - 1];
                            if (nnt >= 2) targets[ntar++] = nt[nnt - 2];
                            uint64_t seen[128];
                            int nseen = nnt;
                            for (int i = 0; i < nnt; i++) seen[i] = nt[i];
                            for (int mi = 0; mi < cfg->n_mults && !d_hit; mi++) {
                                uint64_t mult = cfg->mults[mi];
                                if (mult <= 1) continue;
                                for (int ti = 0; ti < ntar && !d_hit; ti++) {
                                    uint64_t d = mult * targets[ti];
                                    if (d < N) {
                                        int dup = 0;
                                        for (int s = 0; s < nseen; s++) if (seen[s] == d) { dup = 1; break; }
                                        if (!dup) {
                                            seen[nseen++] = d;
                                            out->total_cmod++;
                                            if (powmod_u64(a, d, N) == 1) d_hit = d;
                                        }
                                    }
                                }
                            }
                        }
                    }
                    for (int i = nd - 1; i >= 0; i--) {
                        if (denoms[i] >= 2 && denoms[i] < N) { anchor = denoms[i]; break; }
                    }
                } else {
                    /* Lagrange 2D SVP path (V3a, V7_default, V7_frozen) */
                    int noff = n_off_B[cfg->offset_B < 0 ? 0 : (cfg->offset_B > 2 ? 2 : cfg->offset_B)];
                    uint64_t rts[5];
                    int nrts = 0;
                    for (int i = 0; i < noff; i++) {
                        int64_t jp = (int64_t)m + offs[i];
                        if (jp < 0) jp += (int64_t)Q;
                        else if ((uint64_t)jp >= Q) jp -= (int64_t)Q;
                        uint64_t rt = lagrange_2d_svp_c((uint64_t)jp, Q);
                        if (i == 0 && rt >= 2 && rt < N) anchor = rt;
                        if (rt >= 2 && rt < N) {
                            int dup = 0;
                            for (int s = 0; s < nrts; s++) if (rts[s] == rt) { dup = 1; break; }
                            if (!dup) rts[nrts++] = rt;
                        }
                    }
                    uint64_t tested[48];
                    int ntstd = 0;
                    for (int mi = 0; mi < cfg->n_mults && !d_hit; mi++) {
                        uint64_t mult = cfg->mults[mi];
                        for (int i = 0; i < nrts && !d_hit; i++) {
                            uint64_t cand = mult * rts[i];
                            if (cand >= 2 && cand < N) {
                                int dup = 0;
                                for (int s = 0; s < ntstd; s++) if (tested[s] == cand) { dup = 1; break; }
                                if (!dup) {
                                    tested[ntstd++] = cand;
                                    out->total_cmod++;
                                    if (powmod_u64(a, cand, N) == 1) d_hit = cand;
                                }
                            }
                        }
                    }
                }

                /* Cross-run LCM reuse if runs_per_base > 1 */
                if (!d_hit && cfg->runs_per_base > 1 && anchor >= 2 && anchor < N) {
                    for (int i = 0; i < npool && !d_hit; i++) {
                        uint64_t L = lcm_u64_capped(pool[i], anchor, N);
                        if (L >= 2) {
                            out->total_cmod++;
                            if (powmod_u64(a, L, N) == 1) d_hit = L;
                        }
                    }
                    if (!d_hit && npool > 0) {
                        uint64_t new_cum = lcm_u64_capped(cum_lcm, anchor, N);
                        if (new_cum >= 2) {
                            cum_lcm = new_cum;
                            out->total_cmod++;
                            if (powmod_u64(a, cum_lcm, N) == 1) d_hit = cum_lcm;
                        }
                    } else if (npool == 0) {
                        cum_lcm = anchor;
                    }
                    if (npool < 16) pool[npool++] = anchor;
                }

                if (d_hit >= 2) {
                    uint64_t r_min = reduce_minimal_order_c(a, d_hit, N, &out->total_cmod);
                    if (r_min >= 2 && try_split_from_order_c(a, r_min, N, cfg->e21b_x_budget, &st_spl, &out->total_cmod, &out->accidental_gcd_skips)) {
                        ep_ok = 1;
                    }
                }
            }
        }
        if (ep_ok) out->factored++;
    }
}

/* Classical-only Baseline 1: Equal-Modexp Pollard p-1 + smooth-order (0 quantum runs!) */
static uint64_t next_prime_u64(uint64_t x) {
    if (x <= 2) return 2;
    if ((x & 1ULL) == 0) x++;
    for (;; x += 2) {
        int ok = 1;
        for (uint64_t d = 3; d * d <= x; d += 2) {
            if (x % d == 0) { ok = 0; break; }
        }
        if (ok) return x;
    }
}

double run_classical_smooth_pollard_eq_c(
    uint64_t N,
    int bits,
    int modexp_budget,
    int n_trials,
    uint64_t seed
) {
    if (modexp_budget <= 0 || n_trials <= 0) return 0.0;
    uint64_t st = seed ^ 0xA1B2C3D4E5F60718ULL;
    uint64_t dummy_cmod = 0, dummy_skips = 0;
    uint64_t wins = 0;

    /* Precompute stage-1 primes <= bits with prime powers <= bits */
    uint64_t st1_exp[64];
    int n_st1 = 0;
    for (uint64_t p = 2; p <= (uint64_t)bits; p = next_prime_u64(p + 1)) {
        uint64_t pk = p;
        while (pk * p <= (uint64_t)bits) pk *= p;
        st1_exp[n_st1++] = pk;
    }

    for (int tr = 0; tr < n_trials; tr++) {
        uint64_t a = pick_base_c(N, 0, &st, &dummy_skips);
        /* Stage-1 counted as 1 combined modexp (lcm(1..bits)) — generous to classical baseline! */
        uint64_t y = a;
        for (int i = 0; i < n_st1; i++) y = powmod_u64(y, st1_exp[i], N);
        int used = 1;
        int ok = 0;
        if (y != 1) {
            uint64_t g = gcd_u64(y - 1, N);
            if (g > 1 && g < N) ok = 1;
        } else {
            /* Compute product of st1_exp (may exceed u64 if bits large, so fallback to Pollard check) */
            /* Actually for bits <= 24, lcm(1..24) = 5354228880 < 2^33 fits cleanly in uint64_t! */
            uint64_t e0 = 1;
            for (int i = 0; i < n_st1; i++) e0 *= st1_exp[i];
            uint64_t r_min = reduce_minimal_order_c(a, e0, N, &dummy_cmod);
            if (r_min >= 2 && try_split_from_order_c(a, r_min, N, 16, &st, &dummy_cmod, &dummy_skips)) ok = 1;
        }
        uint64_t pc = next_prime_u64((uint64_t)bits + 1);
        while (!ok && used < modexp_budget) {
            y = powmod_u64(y, pc, N);
            used++;
            if (y == 1) break;
            uint64_t g = gcd_u64(y - 1, N);
            if (g > 1 && g < N) { ok = 1; break; }
            pc = next_prime_u64(pc + 1);
        }
        if (ok) wins++;
    }
    return (double)wins / (double)n_trials;
}

/* Classical-only Baseline 2: Equal-Modmult Brent's Pollard rho (0 quantum runs!) */
double run_classical_pollard_rho_eq_modmult_c(
    uint64_t N,
    uint64_t modmult_budget,
    int n_trials,
    uint64_t seed
) {
    if (modmult_budget == 0 || n_trials <= 0) return 0.0;
    uint64_t st = seed ^ 0x9988776655443322ULL;
    uint64_t wins = 0;

    for (int tr = 0; tr < n_trials; tr++) {
        uint64_t mm_used = 0;
        int ok = 0;
        while (mm_used < modmult_budget && !ok) {
            uint64_t y = 2 + rand_below(&st, N - 3);
            uint64_t c = 1 + rand_below(&st, N - 2);
            uint64_t m_batch = 16;
            uint64_t r_pow = 1;
            uint64_t q_acc = 1;
            uint64_t g = 1;
            uint64_t x = y, ys = y;

            while (g == 1 && mm_used < modmult_budget) {
                x = y;
                for (uint64_t i = 0; i < r_pow && mm_used < modmult_budget; i++) {
                    y = (uint64_t)(((u128)y * (u128)y + (u128)c) % (u128)N);
                    mm_used++;
                }
                uint64_t k = 0;
                while (k < r_pow && g == 1 && mm_used < modmult_budget) {
                    ys = y;
                    uint64_t lim = (m_batch < (r_pow - k)) ? m_batch : (r_pow - k);
                    for (uint64_t i = 0; i < lim && mm_used < modmult_budget; i++) {
                        y = (uint64_t)(((u128)y * (u128)y + (u128)c) % (u128)N);
                        uint64_t diff = (x > y) ? (x - y) : (y - x);
                        q_acc = (uint64_t)(((u128)q_acc * (u128)diff) % (u128)N);
                        mm_used += 2; /* 1 squaring + 1 batch product modmult */
                    }
                    g = gcd_u64(q_acc, N);
                    k += lim;
                }
                r_pow <<= 1;
            }
            if (g == N) {
                /* Backtrack within the batch */
                for (;;) {
                    if (mm_used >= modmult_budget) break;
                    ys = (uint64_t)(((u128)ys * (u128)ys + (u128)c) % (u128)N);
                    mm_used++;
                    uint64_t diff = (x > ys) ? (x - ys) : (ys - x);
                    g = gcd_u64(diff, N);
                    if (g > 1) break;
                }
            }
            if (g > 1 && g < N) {
                ok = 1;
            }
        }
        if (ok) wins++;
    }
    return (double)wins / (double)n_trials;
}

/* Full-register QPE spot-check (small N <= 4096): verifies exact sum(P)==1 and empirical sampler TVD */
void spotcheck_qpe_sampler_c(
    uint64_t r,
    uint64_t Q,
    uint64_t n_samples,
    uint64_t seed,
    double *sum_P_out,
    double *tvd_out,
    double *max_bin_err_out
) {
    /* Bin into 256 equal bins across [0, Q) for clean TVD/max-bin-err check */
    double exact_bins[256];
    uint64_t emp_bins[256];
    memset(exact_bins, 0, sizeof(exact_bins));
    memset(emp_bins, 0, sizeof(emp_bins));

    double sum_P = 0.0;
    uint64_t bin_w = Q >> 8;
    for (uint64_t m = 0; m < Q; m++) {
        double pm = qpe_prob_exact_c(m, r, Q);
        sum_P += pm;
        uint64_t b = (bin_w > 0) ? (m / bin_w) : (m & 255ULL);
        if (b >= 256) b = 255;
        exact_bins[b] += pm;
    }
    uint64_t st = seed;
    for (uint64_t i = 0; i < n_samples; i++) {
        uint64_t m = sample_qpe_exact_c(r, Q, &st);
        uint64_t b = (bin_w > 0) ? (m / bin_w) : (m & 255ULL);
        if (b >= 256) b = 255;
        emp_bins[b]++;
    }
    double tvd = 0.0, max_e = 0.0;
    for (int b = 0; b < 256; b++) {
        double e = fabs((double)emp_bins[b] / (double)n_samples - exact_bins[b]);
        tvd += 0.5 * e;
        if (e > max_e) max_e = e;
    }
    *sum_P_out = sum_P;
    *tvd_out = tvd;
    *max_bin_err_out = max_e;
}
