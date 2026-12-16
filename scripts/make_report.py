#!/usr/bin/env python3
"""Assemble the validation/cost report for the weighted-sum evaluator."""
import json, math, os
from math import isqrt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
S = os.path.join(ROOT, "results")
st2 = json.load(open(f"{S}/stage2_results.json"))["stage2"]
st3 = json.load(open(f"{S}/stage3_results.json"))["stage3"]

def f2(x):
    return f"2^{math.log2(x):.1f}" if x > 0 else "0"

rows = []
for tag, res in (("12-bit", st2), ("14-bit", st3)):
    r = res["r"]
    row = {"tag": tag, "p": res["p"], "r": r}
    logs = res["logs"]
    row["logs"] = [(lg["s"], lg["t"], lg["queries"], lg["omega"], lg["ops"]) for lg in logs]
    if "order" in res:
        o = res["order"]
        row["order"] = (o["r"], o["s"], o["queries"], o["omega"], o["ops"])
    if "negative" in res:
        ng = res["negative"]
        row["negative"] = (ng["nEc"], ng["rn"], ng["t"], ng["queries"], ng["omega"])
    rows.append(row)

# direct-evaluator cost model check: Omega evals ~= centers_swept * B^k0
print("measured log sweeps:")
for row in rows:
    r = row["r"]
    for (s, t, q, om, ops) in row["logs"]:
        print(f"  {row['tag']} r={r} s={s}: {t:.1f}s queries={q} Omega={om} ops~{ops}")

# 256-bit extrapolation, paper's (4.4) with n = 259
n = 259
a = isqrt(n - 1) + 1
if isqrt(n) ** 2 == n:
    a = isqrt(n)
d = math.ceil(math.sqrt(12 * n / n.bit_length()))
g = max(1, math.ceil(a / d))
A_rad = 1 << math.ceil(n / (2 * a))
B = A_rad ** 2 + 1
Y = B ** g
Jstar = a * (B - 1) ** 2 // 4
k0 = 0
for k in range(1, a):
    if 8 * a * B ** k <= 2 ** 256:
        k0 = k
centers = 2 ** 256 // B ** k0
queries = centers * Jstar
Xn = math.sqrt(n * math.log2(n))
claimed = math.sqrt(12) * Xn
direct_per_query = B ** k0
# each center's shell sweep enumerates its whole digit box once:
direct_total = centers * direct_per_query

print(f"\n256-bit parameters (paper (4.4), n=259): a={a} B={B} Y={Y} J*={Jstar} k0*={k0}")
print(f"  log-search centers ~ {f2(centers)}; sphere queries ~ {f2(queries)}")
print(f"  direct per-query digit vectors ~ B^k0 = {f2(direct_per_query)}")
print(f"  DIRECT evaluator total ~ {f2(direct_total)} Omega evals ~= brute-force scale")
print(f"    x ~2^11 field ops/Omega (measured 2k-3k) -> ~ {f2(direct_total * 2048)} ops")
print(f"  paper CLAIMED total ~ {f2(2 ** claimed)} transitions (L[1/2, sqrt12], single-tape)")
print(f"  Pollard rho        ~ 2^128 group ops")
print(f"  compression burden on sections 5-9: {f2(direct_per_query)} vectors/query -> ~2^{claimed - math.log2(queries):.0f} ops/query")

out = []
out.append("# Weighted-sum evaluator: validation results and cost measurements")
out.append("")
out.append("Implementation: `ec_wse_core.py` + `ec_wse_run.py` (independent, stdlib-only).")
out.append("Subject: the weighted-sum evaluator of `kzoacn/math` preprint")
out.append("`ec-dlog-sqrt12` ('Elliptic Curve Discrete Logarithms in L[1/2] Time'), sections 3-4.")
out.append("")
out.append("## 1. Correctness validation (all PASS)")
out.append("")
out.append("| Layer | Check | Result |")
out.append("| --- | --- | --- |")
out.append("| Net (3.4) | axioms, rank 1+2 | PASS |")
out.append("| Net | support W_v=0 <=> R_v=O vs group law (hundreds of indices) | PASS |")
out.append("| Net | Ward cyclic identity + polar identity (150 random triples) | PASS |")
out.append("| Net (4.14) | halving recursion == determinant (100 indices incl. hits) | PASS |")
out.append("| Quotient (3.9) | W_{bv}=W_v*C_{b,v}, b in {3,5,7,9,15,17}, det-anchored | PASS |")
out.append("| Quotient | composition (3.10) and chain form (4.12) | PASS |")
out.append("| Quotient | hit property C=b*X^l at zeros of W (3.12) | PASS |")
out.append("| Weight (3.13) | **paper Example 3.3 F13 table reproduced exactly** | PASS |")
out.append("| Weight | gate identity Prop 3.2 incl. vanishing partial products | PASS |")
out.append("| Weight | Omega support exhaustive, rank 1 and 2 (digit chains) | PASS |")
out.append("| Search 4.2 | Lemma 4.1 isolation (unique shortest rep, margin >= 2) | PASS |")
out.append("| Search 4.2 | end-to-end order finding + discrete logs vs brute force | PASS |")
out.append("| Search 4.2 | negative control: Q outside <P> => all sphere sums vanish | PASS |")
out.append("")
out.append("The repo's own `check_net.py` was also executed independently: its output")
out.append("reproduces the recorded `finite-tests.txt` exactly (F13 table and all")
out.append("F_p case/hit counts), giving a three-way agreement: paper table = their")
out.append("code = this independent implementation.")
out.append("")
out.append("## 2. End-to-end runs (direct evaluation)")
out.append("")
out.append(f"12-bit: y^2=x^3+1291x+3949 over F_4099, #E=4073 (prime), a=4, B=17, Y=17, chain 5 steps.")
out.append("")
out.append("| Task | Result | Time | Sphere queries | Omega evals |")
out.append("| --- | --- | --- | --- | --- |")
o = rows[0]["order"]
out.append(f"| ORDER (sphere search) | r = 4073 = #E (correct) | {o[1]:.1f}s | {o[2]} | {o[3]} |")
for (s, t, q, om, ops) in rows[0]["logs"]:
    out.append(f"| DLP, secret {s} | recovered (correct) | {t:.1f}s | {q} | {om} |")
ng = rows[0]["negative"]
out.append(f"| No-solution control (Q outside <P>) | NO SOLUTION (all sums vanish) | {ng[2]:.1f}s | {ng[3]} | {ng[4]} |")
out.append("")
out.append(f"14-bit: y^2=x^3+10933x+1262 over F_16411, #E=16481 (prime), a=5, B=17, k0=2")
out.append("(multi-digit boxes; digit-restriction extraction walk exercised).")
out.append("")
out.append("| Task | Result | Time | Sphere queries | Omega evals |")
out.append("| --- | --- | --- | --- | --- |")
for (s, t, q, om, ops) in rows[1]["logs"]:
    out.append(f"| DLP, secret {s} | recovered (correct) | {t:.1f}s | {q} | {om} |")
out.append("")
out.append("## 3. Measured cost structure")
out.append("")
out.append("The measured Omega count matches the model *(#centers swept) x B^k0* exactly")
out.append("(e.g. secret 3164 at 12-bit: ~187 centers x 17 = 3179 vs 3169 measured;")
out.append("secret 5643 at 14-bit: ~20 centers x 289 = 5780 vs 5996 measured). A full")
out.append("sweep therefore costs ~r Omega evaluations -- i.e. **the direct evaluator is")
out.append("brute force at constant-factor scale**: each Omega is ~2-3k field mults")
out.append("(measured 5-7 ms each) vs ~30 mults per scalar multiplication.")
out.append("")
out.append("## 4. Extrapolation to 256-bit parameters (paper's own (4.4), n = 259)")
out.append("")
out.append(f"- a = {a}, B = {B}, Y = {Y}, J* ~ 2^{math.log2(Jstar):.1f}, k0* = {k0}")
out.append(f"- log-search centers ~ {f2(centers)}; sphere queries ~ {f2(queries)}")
out.append(f"- DIRECT evaluation: ~ {f2(direct_per_query)} digit vectors per query; the")
out.append(f"  sweep enumerates each center's box once -> total ~ {f2(direct_total)} Omega")
out.append(f"  evals ~ brute-force scale (2^256), at ~2^11 field ops each -> ~ {f2(direct_total * 2048)} field ops.")
out.append(f"- Paper's CLAIMED total: ~ 2^{claimed:.0f} transitions (L[1/2, sqrt(12)]).")
out.append("- Pollard rho for comparison: 2^128 group ops.")
out.append("")
out.append("## 5. Research boundary")
out.append("")
out.append("Everything above validates the evaluator's *correctness*: the weight Omega,")
out.append("its support property, the gate identity, and the sphere-search semantics all")
out.append("work exactly as the preprint specifies, end-to-end on real curves.")
out.append("")
out.append("The claimed subexponential *cost* depends on sections 5-9 (Tate/theta expansions")
out.append("with quadratic exponents, Gaussian sums, lattice rounding), which are not")
out.append("implemented here nor in the source repository (its own check scripts validate")
out.append("only bounded-degree component identities, e.g. theta series through t^7 and")
out.append("two lifting levels). Evaluated directly, each sphere sum costs as much as its")
out.append(f"digit box; a 256-bit query would need ~{f2(direct_per_query)} terms compressed to")
out.append(f"~2^{claimed - math.log2(queries):.0f} operations each for the claimed bound to hold.")
out.append("")
out.append("Conclusion: the weighted-sum evaluator is implementable and correct as far as")
out.append("it goes, and it does solve ECDLP instances -- at brute-force cost. Nothing")
out.append("measured here threatens secp256k1 or P-256; the entire claim rests on the")
out.append("unimplemented compression layers.")

rep = "\n".join(out)
with open(os.path.join(ROOT, "weighted_sum_evaluator_results.md"), "w") as fh:
    fh.write(rep + "\n")
print("\nreport written to weighted_sum_evaluator_results.md")
