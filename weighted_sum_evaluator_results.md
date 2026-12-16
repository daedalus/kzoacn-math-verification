# Weighted-sum evaluator: validation results and cost measurements

Implementation: `ec_wse_core.py` + `ec_wse_run.py` (independent, stdlib-only).
Subject: the weighted-sum evaluator of `kzoacn/math` preprint
`ec-dlog-sqrt12` ('Elliptic Curve Discrete Logarithms in L[1/2] Time'), sections 3-4.

## 1. Correctness validation (all PASS)

| Layer | Check | Result |
| --- | --- | --- |
| Net (3.4) | axioms, rank 1+2 | PASS |
| Net | support W_v=0 <=> R_v=O vs group law (hundreds of indices) | PASS |
| Net | Ward cyclic identity + polar identity (150 random triples) | PASS |
| Net (4.14) | halving recursion == determinant (100 indices incl. hits) | PASS |
| Quotient (3.9) | W_{bv}=W_v*C_{b,v}, b in {3,5,7,9,15,17}, det-anchored | PASS |
| Quotient | composition (3.10) and chain form (4.12) | PASS |
| Quotient | hit property C=b*X^l at zeros of W (3.12) | PASS |
| Weight (3.13) | **paper Example 3.3 F13 table reproduced exactly** | PASS |
| Weight | gate identity Prop 3.2 incl. vanishing partial products | PASS |
| Weight | Omega support exhaustive, rank 1 and 2 (digit chains) | PASS |
| Search 4.2 | Lemma 4.1 isolation (unique shortest rep, margin >= 2) | PASS |
| Search 4.2 | end-to-end order finding + discrete logs vs brute force | PASS |
| Search 4.2 | negative control: Q outside <P> => all sphere sums vanish | PASS |

The repo's own `check_net.py` was also executed independently: its output
reproduces the recorded `finite-tests.txt` exactly (F13 table and all
F_p case/hit counts), giving a three-way agreement: paper table = their
code = this independent implementation.

## 2. End-to-end runs (direct evaluation)

12-bit: y^2=x^3+1291x+3949 over F_4099, #E=4073 (prime), a=4, B=17, Y=17, chain 5 steps.

| Task | Result | Time | Sphere queries | Omega evals |
| --- | --- | --- | --- | --- |
| ORDER (sphere search) | r = 4073 = #E (correct) | 30.3s | 34458 | 9013 |
| DLP, secret 1079 | recovered (correct) | 5.4s | 4177 | 1090 |
| DLP, secret 811 | recovered (correct) | 3.9s | 3147 | 828 |
| DLP, secret 3164 | recovered (correct) | 17.2s | 12100 | 3169 |
| No-solution control (Q outside <P>) | NO SOLUTION (all sums vanish) | 4.3s | 3250 | 850 |

14-bit: y^2=x^3+10933x+1262 over F_16411, #E=16481 (prime), a=5, B=17, k0=2
(multi-digit boxes; digit-restriction extraction walk exercised).

| Task | Result | Time | Sphere queries | Omega evals |
| --- | --- | --- | --- | --- |
| DLP, secret 16450 | recovered (correct) | 0.3s | 23 | 51 |
| DLP, secret 5643 | recovered (correct) | 43.5s | 2648 | 5996 |

## 3. Measured cost structure

The measured Omega count matches the model *(#centers swept) x B^k0* exactly
(e.g. secret 3164 at 12-bit: ~187 centers x 17 = 3179 vs 3169 measured;
secret 5643 at 14-bit: ~20 centers x 289 = 5780 vs 5996 measured). A full
sweep therefore costs ~r Omega evaluations -- i.e. **the direct evaluator is
brute force at constant-factor scale**: each Omega is ~2-3k field mults
(measured 5-7 ms each) vs ~30 mults per scalar multiplication.

## 4. Extrapolation to 256-bit parameters (paper's own (4.4), n = 259)

- a = 17, B = 65537, Y = 65537, J* ~ 2^34.1, k0* = 15
- log-search centers ~ 2^16.0; sphere queries ~ 2^50.1
- DIRECT evaluation: ~ 2^240.0 digit vectors per query; the
  sweep enumerates each center's box once -> total ~ 2^256.0 Omega
  evals ~ brute-force scale (2^256), at ~2^11 field ops each -> ~ 2^267.0 field ops.
- Paper's CLAIMED total: ~ 2^158 transitions (L[1/2, sqrt(12)]).
- Pollard rho for comparison: 2^128 group ops.

## 5. Research boundary

Everything above validates the evaluator's *correctness*: the weight Omega,
its support property, the gate identity, and the sphere-search semantics all
work exactly as the preprint specifies, end-to-end on real curves.

The claimed subexponential *cost* depends on sections 5-9 (Tate/theta expansions
with quadratic exponents, Gaussian sums, lattice rounding), which are not
implemented here nor in the source repository (its own check scripts validate
only bounded-degree component identities, e.g. theta series through t^7 and
two lifting levels). Evaluated directly, each sphere sum costs as much as its
digit box; a 256-bit query would need ~2^240.0 terms compressed to
~2^108 operations each for the claimed bound to hold.

Conclusion: the weighted-sum evaluator is implementable and correct as far as
it goes, and it does solve ECDLP instances -- at brute-force cost. Nothing
measured here threatens secp256k1 or P-256; the entire claim rests on the
unimplemented compression layers.
