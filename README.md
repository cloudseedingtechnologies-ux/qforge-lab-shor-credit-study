# qforge-lab-shor-credit-study

A **pre-registered, classical-simulation** study of how much "credit" a quantum-order-finding (QPE/Shor) pipeline deserves once it is compared to
matched classical baselines, for 22-24-bit semiprimes (N up to 2^24, QPE register Q up to 2^48).

**This is an exact classical simulation. No quantum hardware (QPU=false), no cryptographic-scale claim, no extrapolation to RSA sizes, no Clay-problem claim.**

## What it does
* Exact O(1)-memory sampler for the ideal QPE output law (C, `study/ANTIGRAVITY_r07_shor_core.c`), real modular exponentiation and real order recovery in the post-processors (post-processors never see r, p or q).
* Pre-registered calibration (30) and held-out (60) moduli; cohort hashes fixed before the run.
* Baselines: uniform control, equal-modexp Pollard p-1, and equal-modmult Pollard rho.
* Credit = P(success quantum pipeline) - max(P(success of each matched classical baseline)).

## Headline result (held-out, 40 moduli in [2^22, 2^24), 1000 episodes per modulus)
Against the *strict* baseline (Pollard rho at matched modular multiplications) the textbook variants **lose**: V0 -0.122, V2 -0.009.
The tuned variants only just win: V7_frozen +0.046 (95% CI strictly positive). Against Pollard p-1 alone the credit looks large (+0.45 to +0.75) -- which is exactly why the matched strongest baseline matters.

## Independent replay (done before staging)
Compiled the C source from scratch with `gcc -O2 -shared -fPIC`, ran `verify_r07.py --skip-mtime`: **PASS**, 60/60 held-out moduli replayed bit-exactly (`max_abs_diff = 0.0`) with a freshly built library.
A planted error in the C modular-exponentiation routine made the verifier fail (replay mismatch, rc=1).

```
cd study
gcc -O2 -shared -fPIC -o ANTIGRAVITY_r07_shor_core.so ANTIGRAVITY_r07_shor_core.c -lm
python3 verify_r07.py --root . --out VERIFY.json --skip-mtime        # Python stdlib only (also replayed on a second machine)
```
(`verify_r07.py` uses a 14-worker process pool; the replay takes a few seconds.)

## Caveats
* `--skip-mtime` is needed because file modification times do not survive a git clone; the pre-registration hashes (PREREG / COHORTS) are still checked.
* Finite classical experiment: statements are about simulated success probabilities at these sizes only.
* `ANTIGRAVITY_R07_MUTANTS.json`: absolute paths were rewritten to placeholders for publication (the only edit to any original file).
* File names keep their original lane prefix so hashes and cross-references stay traceable.

MIT licensed.
