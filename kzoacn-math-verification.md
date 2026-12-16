# Independent check of kzoacn/math (ec-dlog-lean & binary-dlog proofs)

Date: 2026-12-16 (UTC). Checker environment: Linux x86_64 sandbox, Python 3.12, 8 GB disk.
External kernels: downloaded by me directly from the official Lean 4.36.0 release
(`lean-4.36.0-linux.tar.zst`, sha256 of `bin/nanoda_bin`:
`8241c5e6baa29490aa118d382f97961b208ae730fdb96545c2abed74c9ece5a8`).
The Lean release bundle contains `nanoda_bin`, `con-leche`, `con-ron`, `leanchecker`,
`leanchecker-paranoid`, `lean4lean` as external proof checkers.

## 1. Project `ec-dlog-lean` (ECDLP in L_q[1/2, c], c existential)

Artifact: release `ec-dlog-lean-v1`, asset `ec-dlog-lean-proof.zip` (95,397,336 bytes).

1. Unpacked. `sha256sum -c archives.sha256` inside the zip: all OK.
   - `statement.ndjson.zst` = `93f009a9...28ff1`, `solve.ndjson.zst` = `0b29e4f9...2faec` —
     identical to the values recorded in the git repo
     (`lean/ec-dlog-lean/checks/logs/archives.sha256`).
2. Decompressed with python-zstandard; `sha256sum -c exports.sha256` OK
   (`statement.ndjson` = `a0a9ca9b...ef79`, `solve.ndjson` = `9ec8e4e7...bdf9`).
3. `cmp` verified `statement.ndjson` (169,758,701 B) is an exact byte prefix of
   `solve.ndjson` (678,749,903 B).
4. **nanoda** (my own binary, config `nanoda-linked.json` from the repo):
   - exit 0, `Checked 81097 declarations with no errors`, runtime 87.6 s.
   - Permitted axioms only: `propext`, `Classical.choice`, `Quot.sound`.
   - Pretty-printed target declarations confirm the statements are exactly:
     `ECSolve.elliptic_discrete_logarithm : ∃ c > 0, ECSolve.Specification.SearchAt c` and
     `ECSolve.single_tape` (same statement plus t(q)/q^ε → 0 for all ε > 0).
5. **con-leche** `--verified`: exit 0, `accepted 78383 declarations`, runtime 4m26s.
6. Statement review (my reading of the elaborated exports and the repo sources):
   - `SearchAt`: ∃ single fixed mathlib `TM0.Machine`, ∃ t : ℕ → ℕ with
     log t(q)/√(log q · log log q) → c and t(q) ≤ exp((c+ε)√(log q · log log q))
     eventually; ∀ `CurveInput` (prime p, monic irreducible f of degree d over F_p,
     smooth long Weierstrass curve over F_p[Z]/(f), two points P, Q), the machine halts
     within t(p^d) steps and outputs the least nonnegative i with [i]P = Q, or a
     distinct failure word when none exists.
   - `n • P` resolves to mathlib's `WeierstrassCurve.Affine.Point` group law
     (`instAddCommGroup`; checked at pinned mathlib commit `5450b53e`); points carry
     incidence proofs; the field has `Fintype.card K = p^d` proven in Lean;
     input encoding is binary of length Θ(log q). No unary padding, no promises
     beyond validity of the presentation, no advice.
7. Pinned mathlib commits exist in the genuine `leanprover-community/mathlib4`
   repository (`5450b53e` = "chore: bump toolchain to v4.30.0-rc2 (#38167)", 2026-04-18).
8. Corroboration: GitHub issue #2 (jacobalansussman, 2026-12-16) independently rebuilt
   all 522 modules from source on macOS ARM64 and re-verified with nanoda, con-leche,
   leanchecker and leanchecker-paranoid (from Lean 4.37.0-rc2): all accepted, zero
   project axioms, finite tests pass.

**Result: the packed proof of `ECSolve.single_tape` is accepted by two independent
external kernels run by me, with checksums matching the repo's records.**

## 2. Project `binary-dlog` (deterministic polynomial time, F_2^n)

Artifact: release `binary-dlog-v1.3`, asset `binary-logarithms-complete.zip`
(84,625,275 bytes), `output/proof/`.

1. `sha256sum -c archives.sha256`: OK; decompressed `solve.ndjson` (696,379,908 B)
   has sha256 `c8c4166a...1a9bf`, matching both the zip manifest and the git repo's
   `lean/binary-dlog/checks/exports.sha256`.
2. `cmp` verified `statement.ndjson` (26,989,268 B) is an exact prefix of `solve.ndjson`.
3. **nanoda** (my own binary, repo config with the statement/proof paths adjusted):
   - exit 0, `Checked 79692 declarations with no errors`, runtime 107.9 s.
   - Target: `theorem BinaryDLP.polynomial_time : BinaryDLP.PolynomialTime` —
     no hypotheses, no parameters.
4. Pretty-printed `BinaryDLP.PolynomialTime` from the export matches
     `lean/binary-dlog/formal/BinaryPT/PublicStatement.lean` byte-for-byte in meaning:
     ∃ a, s, k, ∃ single TM0 machine M, ∀ words w, M halts within (|w|+2)^k steps with
     output `out` satisfying `Correct w out` — for valid inputs (monic irreducible f of
     degree n over F_2, nonzero g, h ∈ F_2^n): the least period e of g together with
     the least j such that g^j = h, or a certified non-membership witness
     (h^e ≠ 1); invalid inputs rejected. The claimed Õ(n^14) exponent is derived in
     prose, not in the Lean statement.

**Result: the packed proof of `BinaryDLP.polynomial_time` is accepted by an independent
external kernel run by me.**

## 3. What is NOT established by the machine checks (per the repo's own disclosures)

- The explicit constant √12 for ECDLP (`ec-dlog-sqrt12`): Lean checks are conditional
  (parameter arithmetic + implications); the repo states the checked implications
  "do not establish `SearchAt √12`".
- The general finite-field bound L_q[1/2, 2√6] (`dlog`): Lean proves solver correctness
  and a weighted cost model; the bit-time translation and space bounds remain prose
  with partial formalization.
- The existential constants c (ECDLP) and k (binary) are not given numerically.
- No practical-performance claim is made anywhere; the theorems are asymptotic.

## 4. Residual trust gaps

- I verified the packed exports against their own checksums and re-ran external
  kernels on them; I did **not** rebuild the Lean projects from source with the pinned
  Mathlib revisions (too heavy for this sandbox). For ec-dlog-lean this gap is closed
  by the third-party from-source rebuild in issue #2; for binary-dlog I am not aware
  of an independent from-source rebuild yet (the repo ships rebuild logs and scripts).
- The formal statements match the advertised claims under my review of every
  definition in the statement chains (Specification/PublicStatement, CurveInput,
  mathlib WeierstrassCurve.Affine.Point + TM0 + Real). This review, while careful,
  is not a substitute for multiple expert human reviews of the statements and of the
  mathematical strategy — which the papers themselves say has not yet happened.
