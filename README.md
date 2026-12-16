# Independent verification of kzoacn/math ECDLP claims

Independent verification (December 2026) of the discrete-logarithm claims made in
[kzoacn/math](https://github.com/kzoacn/math):

* the preprint **ec-dlog-sqrt12** — *"Elliptic Curve Discrete Logarithms in L[1/2] Time"*
  (16 Dec 2026) — claiming a deterministic single-tape Turing machine that solves the
  **general** elliptic-curve discrete logarithm problem in worst-case time
  `log2 T <= (sqrt(12) + o(1)) * sqrt(n * log2 n)` with `n = 3 + ceil(log2 q)`;
* its machine-checked companions **ec-dlog-lean** (existential constant) and
  **binary-dlog** (deterministic polynomial time over F_2^n);
* the practical consequences for standard curves such as secp256k1 and P-256.

Everything here was produced independently: the Lean artifacts were re-checked with
external kernels downloaded from the official Lean release, and the claimed
algorithm's core was re-implemented from scratch (Python, standard library only) and
tested against brute force.

## Headline results

### 1. The packed Lean proofs check out — but prove less than the headlines

The release artifacts `ec-dlog-lean-v1` (95,397,336 bytes) and `binary-dlog-v1.3`
(84,625,275 bytes) were unpacked, verified against the repository's own checksum
records, and re-checked with independent external kernels (`nanoda`, `con-leche`)
from the official Lean 4.36.0 release:

| artifact | checker | result |
| --- | --- | --- |
| ec-dlog-lean | nanoda | exit 0, "Checked 81097 declarations with no errors" (87.6 s); axioms: `propext`, `Classical.choice`, `Quot.sound` |
| ec-dlog-lean | con-leche --verified | exit 0, "accepted 78383 declarations" (4 m 26 s) |
| binary-dlog | nanoda | exit 0, "Checked 79692 declarations with no errors" (107.9 s) |

However, the **proven statements are strictly weaker than the advertised claims**:
`ec-dlog-lean` proves `exists c > 0` with no explicit constant (the repository itself
states the checked implications "do not establish `SearchAt sqrt(12)`"); the
`sqrt(12)` constant of ec-dlog-sqrt12 is not formalized end-to-end; and the general
finite-field `L_q[1/2, 2*sqrt(6)]` bound remains partly prose. Full details,
checksums and a statement-level review:
[kzoacn-math-verification.md](kzoacn-math-verification.md).

### 2. The claimed algorithm's core is implementable and correct — and costs brute force

`scripts/ec_wse_core.py` is a from-scratch implementation of sections 3-4 of the
ec-dlog-sqrt12 preprint (elliptic nets in the paper's normalization, the regularized
multiplication quotient, the weight Omega, and the sphere search).
`scripts/ec_wse_run.py` validates it:

* the paper's **Example 3.3 (F13) table is reproduced exactly**;
* every component identity validates: support property vs. the group law, Ward and
  polar identities, halving recursion vs. determinant, quotient composition and
  chain form, the hit property, the gate identity (including vanishing partial
  products), and Lemma 4.1 isolation;
* the full pipeline **solves ECDLP end-to-end**: on a 12-bit prime-order curve
  (F_4099, #E = 4073: order recovered = #E, all test discrete logs recovered, correct
  NO SOLUTION on a negative control with Q outside the subgroup) and on a 14-bit
  prime-order curve (F_16411, #E = 16481, multi-digit boxes);
* three-way agreement: paper table = the repository's own `check_net.py` = this
  implementation.

Measured costs, however, show that **direct evaluation is brute force at
constant-factor scale**: a full sweep costs ~r Omega evaluations. Extrapolated to the
paper's own 256-bit parameters (n = 259: a = 17, B = Y = 65537, J* ~ 2^34.1,
k0* = 15), direct evaluation needs ~2^256 Omega evaluations, i.e. **~2^267 field
operations**, against the paper's claimed ~2^158 transitions and Pollard rho's ~2^128
group operations. The claimed bound therefore rests entirely on the compression
layers of preprint sections 5-9 (Tate/theta expansions with quadratic exponents,
Gaussian sums, lattice rounding), which are implemented neither here nor in the
source repository. Details:
[weighted_sum_evaluator_results.md](weighted_sum_evaluator_results.md).

### 3. Even taken at face value, sqrt(12) loses to Pollard rho at 256 bits

`scripts/check_secp_attack.py` (output captured in `results/`): with c = sqrt(12) =
3.4641 and X_n(259) = 45.567, the claimed bound gives **2^157.8 transitions on
256-bit fields**, while Pollard rho needs 2^127.8 group operations. Rho stays the
better attack up to ~418-bit fields; the constant would have to be c < 2.809 to beat
rho at 256 bits. Constants on the repository's roadmap evaluate to: sqrt(10) ->
2^144.1, 3 -> 2^136.7, 2*sqrt(2) -> 2^128.9, sqrt(6) -> 2^111.6.

### 4. secp256k1 and P-256 are unaffected

* Nothing implemented anywhere — here or in the source repository — beats
  brute force / rho on these curves. The sphere-oracle prototype
  (`prototype/ec_dlog_sphere_prototype.py`, audited by
  `scripts/verify_ec_prototype.py`) enumerates a digit box of ~2^259 points at
  256-bit parameters — about 8x the entire scalar space.
* secp256k1 (j = 0, p = 1 mod 3, CM discriminant -3) nominally falls into the
  unproven "small CM discriminant" family targeted by the roadmap constant sqrt(6) —
  but that reduction requires conductor-smoothness premises that a generic
  ~2^128-scale conductor fails with overwhelming probability. P-256 (discriminant
  ~ -4p) belongs to no special family. Both curves are prime-order with cofactor 1,
  non-anomalous, with huge embedding degree — no classical shortcut applies.
* Conclusion: **both curves remain at their generic ~2^128 (Pollard rho) security
  level**; the burden of proof for anything faster sits with the unimplemented
  compression layers of the preprint.

## Repository layout

| path | description |
| --- | --- |
| [kzoacn-math-verification.md](kzoacn-math-verification.md) | Lean-artifact verification report: external kernels, checksums, statement review, trust gaps |
| [weighted_sum_evaluator_results.md](weighted_sum_evaluator_results.md) | validation and cost report of the independent evaluator |
| `prototype/ec_dlog_sphere_prototype.py` | the sphere-oracle prototype under audit (reference model; explicit about its own limits) |
| `scripts/ec_wse_core.py` | independent implementation of the ec-dlog-sqrt12 weighted-sum evaluator (preprint sections 3-4) |
| `scripts/ec_wse_run.py` | validation battery and cost study (stages 0/1/2/3) |
| `scripts/ref_check_net.py` | elliptic-net identity sweep across small prime fields + Example 3.3 |
| `scripts/check_secp_attack.py` | L[1/2, c] vs. Pollard rho parameter study |
| `scripts/verify_ec_prototype.py` | audit of the sphere-oracle prototype |
| `scripts/make_report.py` | regenerates `weighted_sum_evaluator_results.md` from `results/` |
| `scripts/untar_zst.py` | helper used to unpack the Lean release / artifact archives (needs `python-zstandard`) |
| `results/` | run logs, JSON results and captured outputs (stages 0-3, parameter study, prototype audit) |

## Reproducing

Python 3.10+ (developed on 3.12), standard library only; `python-zstandard` is only
needed for `untar_zst.py`. Curve selection and test secrets are seed-deterministic,
so the tables in the report regenerate identically (timings excepted).

```bash
python3 scripts/ec_wse_run.py --stage 0                       # identity battery
python3 scripts/ec_wse_run.py --stage 1                       # Example 3.3 + toy end-to-end
python3 scripts/ec_wse_run.py --stage 2 --json results/stage2_results.json   # 12-bit curve (~1 min)
python3 scripts/ec_wse_run.py --stage 3 --json results/stage3_results.json   # 14-bit curve (~45 s)
python3 scripts/ref_check_net.py                              # net identities over small fields
python3 scripts/verify_ec_prototype.py                        # prototype audit
python3 scripts/check_secp_attack.py                          # parameter study
python3 scripts/make_report.py                                # regenerates the results report
```

The Lean-artifact checks of `kzoacn-math-verification.md` require the upstream
release assets (~95 MB and ~85 MB) and the external kernels from the official Lean
4.36.0 release; they cannot be re-run from this repository alone — the report records
every checksum and command used.

## Trust gaps

As recorded in [kzoacn-math-verification.md](kzoacn-math-verification.md): the packed
proofs were checked against their own checksums with external kernels, but were **not
rebuilt from source** by this effort (a third-party from-source rebuild of
ec-dlog-lean exists — repository issue #2; none is known yet for binary-dlog). The
statement-level review is careful but single-pass, and the preprint's sections 5-9
compression strategy has not been implemented or validated at all — nothing here
confirms or refutes the sqrt(12) claim itself.

## Sources

* kzoacn/math — https://github.com/kzoacn/math (preprints ec-dlog-sqrt12, ec-dlog-lean, binary-dlog)
* Lean 4.36.0 official release (external kernels `nanoda`, `con-leche`, `leanchecker`)
* SEC 2 / NIST SP 800-186 for the secp256k1 / P-256 domain parameters
