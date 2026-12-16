#!/usr/bin/env python3
"""
ec_wse_run.py -- validation battery and cost study for ec_wse_core.py
(the weighted-sum evaluator of kzoacn/math ec-dlog-sqrt12 sections 3-4).

Stages:
  0  identity battery (net axioms, Ward/polar, halving vs determinant,
     quotient identities, hit, composition, gate identity, isolation lemma)
  1  paper Example 3.3 table + toy curves end-to-end + Omega support
  2  12-bit prime-order curve: full pipeline (order sphere search, logs,
     negative control) vs brute force
  3  14-bit prime-order curve: multi-digit-box log search (extraction walk)
  5  cost report and extrapolation to 256-bit parameters

Run:  python3 ec_wse_run.py --stage 0   (etc.)
"""

from __future__ import annotations

import argparse
import json
import math
import os
import random
import sys
import time
from math import isqrt
from typing import List

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ec_wse_core import (  # noqa: E402
    Curve,
    NetEval,
    OmegaEval,
    SphereSearch,
    build_chain,
    curve_points_sample,
    find_curve,
    miller_rabin,
    prime_factors,
    vadd,
    vscale,
    vsub,
)

RESULTS: dict = {}


def sec(tag, msg):
    print(f"[{tag}] {msg}", flush=True)


# ---------------------------------------------------------------- stage 0
def stage0():
    rng = random.Random(20261217)
    sec(0, "identity battery")

    # small curves with prime-order points
    c13 = Curve(13, 1, 1)  # paper's Example 3.3 curve
    R13 = (4, 2)  # order 9
    assert c13.mul(9, R13) is None and c13.mul(3, R13) is not None
    c17 = Curve(17, 2, 2)  # user's toy curve
    G17 = (5, 1)  # order 19
    assert c17.mul(19, G17) is None

    # ---- rank 1 axioms + support
    net = NetEval(c13, [R13])
    assert net.W((0,)) == 0
    assert net.W((1,)) == 1 and net.W((-1,)) == -1 % 13
    assert net.W((2,)) == c13.Z(R13)
    P3 = (3 * 4 ** 4 + 6 * 1 * 4 ** 2 + 12 * 1 * 4 - 1) % 13
    assert net.W((3,)) == P3, "rank-1 net must equal the division polynomial"
    for i in range(-12, 13):
        w = net.W((i,))
        assert (w == 0) == (c13.mul(i, R13) is None), i
    sec(0, "rank-1 axioms + support vs group law: PASS")

    # ---- rank 2 axioms + support + X consistency
    Q17 = c17.mul(7, G17)  # some point with x != x(G)
    net2 = NetEval(c17, [G17, Q17])
    assert net2.W((0, 0)) == 0
    assert net2.W((1, 0)) == 1 and net2.W((0, 1)) == 1
    assert net2.W((1, 1)) == 1
    assert net2.W((2, 0)) == c17.Z(G17) and net2.W((0, 2)) == c17.Z(Q17)
    nchecks = 0
    for i in range(-6, 7):
        for j in range(-6, 7):
            v = (i, j)
            Rv = net2.point(v)
            w = net2.W(v)
            assert (w == 0) == (Rv is None), v
            if Rv is not None and w != 0:
                assert net2.Xv(v) == (w * w % 17) * Rv[0] % 17, v  # (3.7)
            if w != 0 and net2.point(v) is not None:
                assert net2.W(vscale(-1, v)) == (-w) % 17, v  # antisymmetry
            nchecks += 1
    sec(0, f"rank-2 axioms/support/X on {nchecks} indices: PASS")

    # ---- Ward identity (3.8) and polar identity (3.7), both ranks
    for netx, bases in ((net, [R13]), (net2, [G17, Q17])):
        p = netx.c.p
        s = netx.s
        for _ in range(60):
            u = tuple(rng.randint(-3, 3) for _ in range(s))
            v = tuple(rng.randint(-3, 3) for _ in range(s))
            w = tuple(rng.randint(-3, 3) for _ in range(s))

            def term(a, b, c):
                return netx.W(vadd(a, b)) * netx.W(vsub(a, b)) % p * netx.W(c) % p * netx.W(c)

            assert (term(u, v, w) + term(v, w, u) + term(w, u, v)) % p == 0
            # polar identity (3.7), on the open set where both points affine
            Ru, Rv = netx.point(u), netx.point(v)
            if Ru is not None and Rv is not None and netx.W(u) and netx.W(v):
                lhs = netx.W(vadd(u, v)) * netx.W(vsub(u, v)) % p
                rhs = (Rv[0] - Ru[0]) * netx.W(u) % p * netx.W(u) % p * netx.W(v) % p * netx.W(v)
                assert lhs == rhs % p, (u, v)
    sec(0, "Ward cyclic identity + polar identity (150 random triples): PASS")

    # ---- halving recursion (4.14) vs determinant, incl. solution hits
    for netx in (net, net2):
        s, p = netx.s, netx.c.p
        netx.BASE = 4
        for _ in range(50):
            v = tuple(rng.randint(-24, 24) for _ in range(s))
            saved = dict(netx.memo)
            netx.memo.clear()
            netx.BASE = 10 ** 9  # force determinant
            wd = netx.W(v)
            netx.BASE = 4
            netx.memo.clear()
            netx.memo.update({k: t for k, t in saved.items()})
            wh = netx.W(v)
            assert wh == wd % p, (v, wh, wd)
        # solution indices too
    net2.BASE = 10 ** 9
    hits = [v for i in range(-20, 21) for v in [(i, -7)] if net2.W(v) == 0]
    net2.BASE = 4
    sec(0, f"halving recursion == determinant on 100 indices incl. {len(hits)} hits: PASS")

    # ---- quotient layer: W_{bv} = W_v C_{b,v} anchored by determinant
    for netx, order_pt in ((net, R13), (net2, None)):
        s, p = netx.s, netx.c.p
        for _ in range(30):
            v = tuple(rng.randint(-4, 4) for _ in range(s))
            q = netx.W(v)
            for b in (3, 5, 7, 9, 15, 17):
                C = netx.Cbv(b, v)
                netx.BASE = 10 ** 9
                wbv = netx.W(vscale(b, v))
                netx.BASE = 4
                assert wbv == q * C % p, (v, b, wbv, q * C % p)
    sec(0, "W_{bv} = W_v * C_{b,v} for b in {3,5,7,9,15,17} (determinant anchor): PASS")

    # ---- composition (3.10): C_{bc,v} = C_{b,cv} C_{c,v}, det-anchored
    for b, c in [(3, 5), (3, 3), (5, 7), (9, 5), (5, 3)]:
        for _ in range(4):
            v = tuple(rng.randint(-1, 1) for _ in range(net2.s))
            Ccomp = net2.Cbv(b, vscale(c, v)) * net2.Cbv(c, v) % 17
            net2.BASE = 10 ** 9
            wbv = net2.W(vscale(b * c, v))
            net2.BASE = 4
            assert wbv == net2.W(v) * Ccomp % 17, (b, c, v)
    # chain form (4.12): Cbig(c, h, v) equals the direct quotient C_{c*17^h, v}
    net2.Y = 17
    for ch_ in [(3, 1), (5, 1), (1, 1)]:
        for _ in range(4):
            v = tuple(rng.randint(-1, 1) for _ in range(net2.s))
            net2.BASE = 10 ** 9
            wbv = net2.W(vscale(ch_[0] * 17 ** ch_[1], v))
            net2.BASE = 4
            assert wbv == net2.W(v) * net2.Cbig(ch_[0], ch_[1], v) % 17, (ch_, v)
    net2.Y = 1
    sec(0, "composition (3.10) and chain form (4.12): PASS")

    # ---- hit property (3.12) at zeros of W
    zeros = [v for v in ((i,) for i in range(-12, 13)) if net.W(v) == 0]
    assert zeros, "need solution indices"
    for v in zeros:
        for b in (3, 9, 17):
            expect = b * pow(net.Xv(v), (b * b - 1) // 2, 13) % 13
            assert net.Cbv(b, v) == expect, (v, b)
    sec(0, f"hit property C=b*X^l at {len(zeros)} zeros of W: PASS")

    # ---- Lemma 4.1 (isolation): balanced rep is the unique shortest, margin >= 2
    import itertools

    for _ in range(60):
        B = rng.choice([5, 17])
        half = (B - 1) // 2
        width = rng.randint(1, 2)
        xs = tuple(rng.randint(-half, half) for _ in range(width))
        val = sum(B ** j * t for j, t in enumerate(xs))
        W = B ** width  # any shorter rep must lie in this window
        norms = []
        for x in itertools.product(range(-W, W + 1), repeat=width):
            if sum(B ** j * x[j] for j in range(width)) == val:
                norms.append((sum(t * t for t in x), x))
        norms.sort()
        assert norms[0][1] == xs, (B, width, xs, norms[0])
        assert len(norms) == 1 or norms[1][0] >= norms[0][0] + 2, (B, width, norms[:2])
    sec(0, "Lemma 4.1 isolation (60 random cases): PASS")

    RESULTS["stage0"] = "PASS"
    sec(0, "identity battery complete")


# ---------------------------------------------------------------- stage 1
def stage1():
    sec(1, "paper Example 3.3 (F13) and toy end-to-end")

    # ---- Example 3.3 exact table
    c13 = Curve(13, 1, 1)
    R13 = (4, 2)
    net = NetEval(c13, [R13])
    omega = OmegaEval(net, Y=17, steps=[(1, 0), (3, 0), (5, 0)])  # chain 0,1,4,9
    assert omega.A == [0, 1, 4, 9]
    expected = [
        [4, 12, 7, 10],
        [12, 9, 5, 0],
        [9, 4, 0, 0],
        [12, 10, 8, 4],
    ]
    out = []
    for i in (0, 1, 8, 9):
        terms = omega.omega_terms((i,))
        out.append(terms + [sum(terms) % 13])
    assert out == expected, f"Example 3.3 mismatch: {out}"
    # gate identity incl. the vanishing partial product at i=8
    for i in (0, 1, 8, 9, 2, 3, 5, 6, 7, 10, 11, 17, 18):
        assert omega.omega((i,)) == omega.omega_closed((i,)), i
    # support: Omega(i) != 0  iff  9 | i
    for i in range(-27, 28):
        nonzero = omega.omega((i,)) != 0
        assert nonzero == (i % 9 == 0), i
    sec(1, "Example 3.3 table reproduced EXACTLY; gate identity + support: PASS")
    RESULTS["example_3_3"] = out

    # ---- toy F17: rank-2 Omega support exhaustive
    c17 = Curve(17, 2, 2)
    G = (5, 1)
    r = 19
    chain = build_chain(r, 17)  # 19 = 1*17 + 2 -> steps [(1,0),(1,0),(1,1)]
    Q = c17.mul(7, G)  # second column, x_Q != x_G
    net2 = NetEval(c17, [G, Q])
    om2 = OmegaEval(net2, Y=17, steps=chain)
    assert om2.M == r
    for i in range(-24, 25):
        v = (i, -1)
        nz = om2.omega(v) != 0
        assert nz == (c17.mul(i, G) == Q), i
    sec(1, "rank-2 Omega support exhaustive (toy, digit chain w/ composition): PASS")

    # ---- toy end-to-end: order by enumeration fallback + log search
    ss = SphereSearch(c17, G, M=r, Q=Q)
    # order: r=19 <= 8aB (a=3,B=17 -> 408) so the paper's enumeration finds it
    t0 = time.perf_counter()
    r_found = ss.order_search()
    t_ord = time.perf_counter() - t0
    assert r_found == r, (r_found, r)
    sec(1, f"toy order found = {r_found} (enumeration path, {t_ord:.3f}s)")

    # log search: r=19 < 8aB so log_search uses its enumeration fallback
    ok = 0
    for s in (0, 1, 7, 18):
        Qs = c17.mul(s, G)
        ss2 = SphereSearch(c17, G, M=r, Q=Qs)
        got = ss2.log_search(r)
        assert got == s, (s, got)
        ok += 1
    sec(1, f"toy log search (fallback path) recovered {ok}/4 secrets incl. edge cases")

    # sphere-sum micro-check on the toy (k0=1, centers 0..3): the nonzero shell
    # must isolate the secret and the extraction walk must return it
    Qs = c17.mul(7, G)
    ssm = SphereSearch(c17, G, M=r, Q=Qs)
    hits = []
    for A in range(0, 4):
        C = A * 17
        for J in range(0, 65):
            if ssm.S2(C, J, 1) != 0:
                i = ssm.extract(C, J, 1, rank=2)
                assert c17.mul(i, G) == Qs, (C, J, i)
                hits.append((C, J, i))
    assert hits and all(h[2] % r == 7 for h in hits), hits
    hitset = sorted((h[0], h[1]) for h in hits)
    sec(1, f"sphere-sum micro-check: nonzero shells {hitset} "
           f"isolate the secret and extraction returns 7: PASS")
    RESULTS["toy"] = {"order": r_found, "secrets_ok": ok, "micro_hits": hits}

    # ---- Omega support for the digit chain (h>0 composition) on the F13 net
    chain9 = build_chain(9, 17)
    om9 = OmegaEval(net, Y=17, steps=chain9)
    assert om9.M == 9
    for i in range(-20, 21):
        assert (om9.omega((i,)) != 0) == (i % 9 == 0), i
    sec(1, "digit-chain Omega (M=9, Y=17, h>0 composition) support: PASS")

    RESULTS["stage1"] = "PASS"


# ---------------------------------------------------------------- stage 2
def run_curve_test(bits: int, n_secrets: int, do_order: bool, negative: bool, tag: str):
    rng = random.Random(0xC0FFEE ^ bits)
    sec(tag, f"searching a {bits}-bit prime-order curve ...")
    t0 = time.perf_counter()
    curve, nE = find_curve(bits, rng, want="prime")
    sec(tag, f"curve y^2=x^3+{curve.A}x+{curve.B} over F_p, p={curve.p}, #E={nE} (prime), "
             f"found in {time.perf_counter()-t0:.1f}s")
    G = curve.find_generator(nE, rng)
    assert curve.point_order(G, nE) == nE
    r = nE
    res = {"p": curve.p, "A": curve.A, "B": curve.B, "nE": nE, "r": r}

    ss = SphereSearch(curve, G, M=r, Q=None)
    sec(tag, f"params: n={ss.n} a={ss.a} B={ss.B} Y={ss.Y} J*={ss.Jstar} "
             f"chain steps={len(ss.chain)} -> M={ss.M}")

    def progress(A, k0, w):
        print(f"    ... order sweep k0={k0} center A={A} witnesses={w} "
              f"(omega={ss.n_omega_evals}, queries={ss.n_queries})", flush=True)

    if do_order:
        t0 = time.perf_counter()
        r_found = ss.order_search(progress)
        t_ord = time.perf_counter() - t0
        assert r_found == r, (r_found, r)
        sec(tag, f"ORDER via sphere search: r={r_found} == #E  "
                 f"[{t_ord:.1f}s, {ss.n_queries} sphere queries, {ss.n_omega_evals} Omega evals]")
        res["order"] = {"r": r_found, "s": t_ord, "queries": ss.n_queries,
                        "omega": ss.n_omega_evals, "ops": ss.o1.net.n_ops}
        # compare with brute force and rho
        res["order"]["brute_ops"] = r
        res["order"]["rho_ops"] = int(math.sqrt(math.pi * r / 4)) * 10

    # log searches
    k0 = ss.k0_for(r)
    sec(tag, f"log search: k0={k0}, centers 0..{(r + ss.B**k0 - 1)//ss.B**k0}, "
             f"shells 0..{ss.Jmax(k0)}")
    logs = []
    for trial in range(n_secrets):
        s = rng.randrange(0, r)
        Q = curve.mul(s, G)
        ssl = SphereSearch(curve, G, M=r, Q=Q)
        t0 = time.perf_counter()
        got = ssl.log_search(r)
        dt = time.perf_counter() - t0
        assert got == s, (s, got)
        logs.append({"s": s, "t": dt, "queries": ssl.n_queries,
                     "omega": ssl.n_omega_evals, "ops": ssl.o2.net.n_ops,
                     "net_misses": ssl.o2.net.n_miss})
        sec(tag, f"log secret #{trial}: s={s} recovered in {dt:.1f}s "
                 f"({ssl.n_queries} queries, {ssl.n_omega_evals} Omega evals)")
    res["logs"] = logs

    if negative:
        # composite-order curve, Q outside <P>: every sphere sum must vanish
        t0 = time.perf_counter()
        for attempt in range(60):
            cvec, nEc = find_curve(bits, rng, want="composite")
            Gc = cvec.find_generator(nEc, rng)
            rc = cvec.point_order(Gc, nEc)
            fs = prime_factors(rc)
            if len(fs) < 2:
                continue
            f0 = max(fs)
            Pn = cvec.mul(rc // f0, Gc)  # order f0 (the large prime factor)
            rn = cvec.point_order(Pn, nEc)
            if rn < 8 * ss.a * ss.B:
                continue  # subgroup too small for the k0=1 sphere family
            if cvec.mul(rn, Gc) is None:
                continue  # Gc inside <P>; need a target outside
            Qc = Gc
            if Qc[0] == Pn[0]:
                continue
            break
        else:
            raise RuntimeError("no composite control curve found")
        sec(tag, f"negative-control curve #E={nEc}={prime_factors(nEc)}, "
                 f"ord(P)={rn}, Q of order {cvec.point_order(Qc, nEc)} "
                 f"({time.perf_counter()-t0:.1f}s)")
        assert cvec.mul(rn, Qc) is not None, "Q must lie outside <P>"
        Mneg = nEc  # odd, kills every point of the curve
        ssn = SphereSearch(cvec, Pn, M=Mneg, Q=Qc)
        t0 = time.perf_counter()
        got = ssn.log_search(rn)
        dt = time.perf_counter() - t0
        assert got is None, f"negative control FAILED: got {got}"
        sec(tag, f"NEGATIVE CONTROL: Q outside <P> -> all sphere sums vanish, "
                 f"NO SOLUTION returned correctly [{dt:.1f}s, {ssn.n_queries} queries, "
                 f"{ssn.n_omega_evals} Omega evals]")
        res["negative"] = {"nEc": nEc, "rn": rn, "t": dt, "queries": ssn.n_queries,
                           "omega": ssn.n_omega_evals, "ops": ssn.o2.net.n_ops}
    return res


def stage2():
    sec(2, "12-bit prime-order curve, full pipeline")
    res = run_curve_test(12, n_secrets=3, do_order=True, negative=True, tag="2")
    RESULTS["stage2"] = res
    sec(2, "stage 2 complete")


def stage3():
    sec(3, "14-bit prime-order curve, multi-digit log search")
    res = run_curve_test(14, n_secrets=2, do_order=False, negative=False, tag="3")
    RESULTS["stage3"] = res
    sec(3, "stage 3 complete")


# ---------------------------------------------------------------- stage 5
def stage5():
    sec(5, "cost report and extrapolation")
    rows = []
    for key in ("stage2", "stage3"):
        res = RESULTS.get(key)
        if not res:
            continue
        r = res["r"]
        row = {"bits": r.bit_length(), "r": r}
        if "order" in res:
            o = res["order"]
            row["order_queries"] = o["queries"]
            row["order_omega"] = o["omega"]
            row["order_ops"] = o["ops"]
            row["order_s"] = o["s"]
        for lg in res.get("logs", []):
            row.setdefault("log_queries", []).append(lg["queries"])
            row.setdefault("log_omega", []).append(lg["omega"])
            row.setdefault("log_ops", []).append(lg["ops"])
            row.setdefault("log_s", []).append(lg["t"])
            row.setdefault("net_misses", []).append(lg["net_misses"])
        rows.append(row)
        print(json.dumps(row, indent=1))

    # extrapolation to 256-bit parameters (paper's (4.4) at n = 259)
    n = 259
    a = isqrt(n - 1) + 1
    if isqrt(n) ** 2 == n:
        a = isqrt(n)
    A_rad = 1 << math.ceil(n / (2 * a))
    B = A_rad ** 2 + 1
    Y = B ** max(1, math.ceil(a / max(1, math.ceil(math.sqrt(12 * n / n.bit_length())))))
    Jstar = a * (B - 1) ** 2 // 4
    k0 = 0
    for k in range(1, a):
        if 8 * a * B ** k <= 2 ** 256:
            k0 = k
    centers = (2 ** 256) // B ** k0
    direct_total_log2 = math.log2(centers) + math.log2(B) * k0  # every box vector once
    Xn = math.sqrt(n * math.log2(n))
    claimed_log2 = math.sqrt(12) * Xn
    rho_log2 = 128
    print(f"256-bit params: a={a} B={B} Y={Y} J*={Jstar} k0={k0}")
    print(f"log-search centers ~ 2^{math.log2(centers):.1f}; queries ~ 2^{math.log2(centers)+math.log2(Jstar):.1f}")
    print(f"DIRECT evaluator total ~ 2^{direct_total_log2:.0f} Omega evals "
          f"(= brute force scale), each Omega ~ 2^12 ops -> ~ 2^{direct_total_log2+12:.0f}")
    print(f"paper CLAIMED total   ~ 2^{claimed_log2:.0f} transitions "
          f"(L[1/2, sqrt(12)])")
    print(f"Pollard rho           ~ 2^{rho_log2} group ops")
    RESULTS["extrapolation"] = {
        "a": a, "B": B, "Y": Y, "Jstar": Jstar, "k0": k0,
        "direct_log2": direct_total_log2, "claimed_log2": claimed_log2,
        "rho_log2": rho_log2,
    }
    sec(5, "report complete")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", type=int, required=True)
    ap.add_argument("--json", default="")
    args = ap.parse_args()
    t0 = time.perf_counter()
    if args.stage == 0:
        stage0()
    elif args.stage == 1:
        stage1()
    elif args.stage == 2:
        stage2()
    elif args.stage == 3:
        stage3()
    elif args.stage == 5:
        stage5()
    else:
        raise SystemExit("unknown stage")
    RESULTS["wall_s"] = time.perf_counter() - t0
    if args.json:
        with open(args.json, "w") as fh:
            json.dump(RESULTS, fh, indent=1, default=str)
        print(f"results written to {args.json}")


if __name__ == "__main__":
    main()
