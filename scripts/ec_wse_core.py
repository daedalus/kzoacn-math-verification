#!/usr/bin/env python3
"""
ec_wse_core.py -- faithful, independent implementation of the *weighted-sum
evaluator* of the preprint "Elliptic Curve Discrete Logarithms in L[1/2] Time"
(kzoacn/math, ec-dlog-sqrt12, 16 Dec 2026), sections 3-4.

Layers implemented (equation/section numbers refer to that preprint):
  L1  Elliptic net W_v (rank 1 or 2), Stange normalization:
      - confluent Frobenius-Stickelberger determinant, eq. (3.4) / Lemma 3.1
      - halving recursion for large indices, eq. (4.14)
      - support property  W_v = 0  <=>  R_v = sum_j [v_j] R_j = O   (Lemma 3.1)
  L2  Regularized multiplication quotient C_{b,v}, eq. (3.9)-(3.10):
      X_v = x1*W_v^2 - W_{v+e} W_{v-e};  C built from division polynomials
      via the section 3.2 recurrence tower, with composition
      C_{bc,v} = C_{b,cv} C_{c,v}  and the chain form (4.12):
      C_{c*Y^h, v} = C_{c, Y^h v} * prod_{i<h} C_{Y, Y^i v}.
      Includes the "hit" property (3.12):  W_v = 0  =>  C_{b,v} = b * X_v^{l_b}.
  L3  The weight Omega(v), eq. (3.13), and the gate identity of
      Proposition 3.2 (telescoping sum form = closed form, even when
      partial products vanish).  Under an odd annihilator M (prime to p)
      of all base points:  Omega(v) != 0  <=>  R_v = O.
  L4  Sphere search, section 4.2: parameters (4.4), direct-multiples fallback
      up to 8aB, order search over centers C = A*B^{k0} and shells
      ||x||^2 = J, logarithm search, digit-restriction extraction walk.

Research boundary (same as the user's prototype and the source repository):
  every sphere sum  sum_{||x||^2=J} Omega(v(x))  is evaluated by DIRECT
  enumeration of the digit vectors.  The paper's sections 5-9
  (Tate/theta expansions with quadratic exponents, Gaussian sums, lattice
  rounding) -- the claimed source of the subexponential cost -- are NOT
  implemented here, nor anywhere in the source repo (its check scripts
  validate only bounded-degree component identities).  Costs are counted.

Validation anchors (run in ec_wse_run.py):
  * the paper's Example 3.3 table on y^2 = x^3+x+1 over F_13, chain 0,1,4,9
  * net axioms, Ward/polar identities, support vs the group law
  * halving recursion vs determinant, quotient identities vs determinant
  * gate identity incl. vanishing partial products, Omega support
  * end-to-end order finding and discrete logs vs brute force
  * negative control: Q not in <P> => all sphere sums vanish

Python 3.10+, standard library only.
"""

from __future__ import annotations

import math
from collections import defaultdict
from dataclasses import dataclass
from itertools import product
from math import comb, isqrt
from typing import Dict, List, Optional, Sequence, Tuple

Point = Optional[Tuple[int, int]]
Vec = Tuple[int, ...]


def vadd(u: Vec, v: Vec) -> Vec:
    return tuple(a + b for a, b in zip(u, v))


def vsub(u: Vec, v: Vec) -> Vec:
    return tuple(a - b for a, b in zip(u, v))


def vscale(m: int, v: Vec) -> Vec:
    return tuple(m * a for a in v)


def det_mod(M: Sequence[Sequence[int]], p: int) -> int:
    """Determinant of a square matrix over F_p (Gaussian elimination)."""
    n = len(M)
    M = [list(row) for row in M]
    d = 1
    for i in range(n):
        piv = next((j for j in range(i, n) if M[j][i] % p), None)
        if piv is None:
            return 0
        if piv != i:
            M[i], M[piv] = M[piv], M[i]
            d = -d
        d = d * M[i][i] % p
        inv = pow(M[i][i], -1, p)
        Mi = M[i]
        for j in range(i + 1, n):
            f = M[j][i] * inv % p
            if f:
                Mj = M[j]
                for h in range(i + 1, n):
                    Mj[h] = (Mj[h] - f * Mi[h]) % p
    return d % p


def prime_factors(n: int) -> List[int]:
    out, m = [], n
    d = 2
    while d * d <= m:
        if m % d == 0:
            out.append(d)
            while m % d == 0:
                m //= d
        d += 1
    if m > 1:
        out.append(m)
    return out


def miller_rabin(n: int, rounds: int = 40) -> bool:
    import random

    if n < 2:
        return False
    for sp in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % sp == 0:
            return n == sp
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    rng = random.Random(n ^ 0x5F3759DF)
    for _ in range(rounds):
        a = rng.randrange(2, n - 1)
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


# --------------------------------------------------------------------------
# Curve arithmetic (short Weierstrass y^2 = x^3 + A x + B over F_p, p >= 5)
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class Curve:
    p: int
    A: int
    B: int

    def contains(self, P: Point) -> bool:
        if P is None:
            return True
        x, y = P
        return (y * y - (x * x * x + self.A * x + self.B)) % self.p == 0

    def Z(self, P: Point) -> int:
        assert P is not None
        return (2 * P[1]) % self.p

    def neg(self, P: Point) -> Point:
        if P is None:
            return None
        return (P[0], (-P[1]) % self.p)

    def add(self, P: Point, Q: Point) -> Point:
        p = self.p
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            lam = (3 * x1 * x1 + self.A) * pow(2 * y1, -1, p) % p
        else:
            lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        R = (x3, y3)
        assert self.contains(R), "group law left the curve"
        return R

    def mul(self, k: int, P: Point) -> Point:
        if P is None or k == 0:
            return None
        if k < 0:
            return self.mul(-k, self.neg(P))
        out = None
        addend = P
        while k:
            if k & 1:
                out = self.add(out, addend)
            addend = self.add(addend, addend)
            k >>= 1
        return out

    def point_order(self, P: Point, nE: Optional[int] = None) -> int:
        """Exact order of P (nE = #E if known, else found by walking)."""
        if P is None:
            return 1
        if nE:
            m = nE
            for q in prime_factors(m):
                while m % q == 0 and self.mul(m // q, P) is None:
                    m //= q
            assert self.mul(m, P) is None
            return m
        R, k = P, 1
        while R is not None:
            R = self.add(R, P)
            k += 1
        return k - 1

    def order_count(self) -> int:
        """#E(F_p) = p + 1 + sum_x legendre(x^3+Ax+B)."""
        p = self.p
        e = (p - 1) // 2
        s = p + 1
        A, B = self.A, self.B
        for x in range(p):
            t = (x * x * x + A * x + B) % p
            if t:
                chi = pow(t, e, p)
                s += 1 if chi == 1 else -1
        return s


def find_curve(bits: int, rng, want: str = "prime") -> Tuple[Curve, int]:
    """Find a curve with #E odd and (prime | composite) near 2^bits."""
    p = (1 << bits) + 1
    while not miller_rabin(p):
        p += 1
    while True:
        A = rng.randrange(1, p)
        B = rng.randrange(1, p)
        if (4 * pow(A, 3, p) + 27 * pow(B, 2, p)) % p == 0:
            continue
        nE = Curve(p, A, B).order_count()
        if nE % 2 == 0:
            continue
        if want == "prime" and miller_rabin(nE):
            return Curve(p, A, B), nE
        if want == "composite" and not miller_rabin(nE) and len(prime_factors(nE)) >= 2:
            return Curve(p, A, B), nE
        # else keep looking


def _first_point(curve: Curve) -> Point:
    p = curve.p
    for x in range(p):
        for y in range(1, p):
            if curve.contains((x, y)):
                return (x, y)
    return None


# attach helpers as methods via monkey-free wrappers
def curve_points_sample(curve: Curve, n_want: int) -> List[Point]:
    out = []
    p = curve.p
    for x in range(p):
        for y in range(1, p):
            if curve.contains((x, y)):
                out.append((x, y))
                if len(out) >= n_want:
                    return out
    return out


def _find_generator(self: Curve, nE: int, rng) -> Point:
    pts = curve_points_sample(self, 64)
    for R in pts:
        if self.point_order(R, nE) == nE:
            return R
    return pts[0]


Curve.find_generator = _find_generator


# --------------------------------------------------------------------------
# L1+L2: elliptic net evaluator
# --------------------------------------------------------------------------


class NetEval:
    """Elliptic net W_v in the paper's normalization, rank 1 or 2.

    Base points must be affine, have pairwise distinct x-coordinates and
    Z = 2y != 0 (the paper's admissibility; the searches guarantee it).
    """

    BASE = 4  # |v|_inf <= BASE -> confluent determinant directly

    def __init__(self, curve: Curve, bases: Sequence[Point]):
        self.c = curve
        self.bases = tuple(bases)
        self.s = len(bases)
        assert 1 <= self.s <= 2
        xs = [P[0] for P in self.bases]
        assert len(set(xs)) == self.s, "columns need distinct x"
        for P in self.bases:
            assert P is not None and curve.contains(P) and curve.Z(P) != 0
        self.e: Vec = tuple([1] + [0] * (self.s - 1))
        self.memo: Dict[Vec, int] = {}
        self._tower: Dict[Tuple[int, int], List[int]] = {}
        self.Y = 1  # set by OmegaEval for the composition (4.12)
        # cost counters
        self.n_calls = 0
        self.n_miss = 0
        self.n_ops = 0  # ~ field multiplications

    # ---- group law on the index lattice -------------------------------
    def point(self, v: Vec) -> Point:
        P = None
        for k, R in zip(v, self.bases):
            P = self.c.add(P, self.c.mul(k, R))
        return P

    # ---- L1a: confluent determinant, paper (3.4) -----------------------
    def _mono(self, x: int, n: int, d: int) -> int:
        p = self.c.p
        return 0 if d > n else comb(n, d) * pow(x, n - d, p) % p

    def _W_det(self, v: Vec) -> int:
        p, A, Bc = self.c.p, self.c.A, self.c.B
        u = sum(abs(t) for t in v)
        if u == 0:
            return 0
        rows: List[List[int]] = []
        z = 1
        for i, vi in enumerate(v):
            if vi == 0:
                continue
            x, y = self.bases[i]
            m = abs(vi)
            eps = 1 if vi > 0 else -1
            h = m * (m - 1) // 2
            Z = (2 * y) % p
            z *= (-1) ** h * eps ** (m * u + sum(m * abs(vj) for vj in v[i + 1:]))
            z %= p
            z = z * pow((-eps * Z) % p, h, p) % p
            for j in range(i + 1, len(v)):
                if v[j] * vi > 0:
                    z = z * pow((self.bases[j][0] - x) % p, -m * abs(v[j]), p) % p
            # ordinate branch at eps*R_i:  eta(w) = sum b_d w^d  (paper 3.1)
            b = [y % p] if eps == 1 else [(-y) % p]
            for d in range(1, m):
                nd = {1: 3 * x * x + A, 2: 3 * x, 3: 1}.get(d, 0) % p
                acc = (nd - sum(b[j] * b[d - j] for j in range(1, d))) % p
                b.append(acc * pow((eps * Z) % p, -1, p) % p)
            for d in range(m):
                row = [1 if d == 0 else 0]
                for j in range(2, u + 1):
                    if j % 2 == 0:
                        row.append(self._mono(x, j // 2, d))
                    else:
                        n2 = (j - 3) // 2
                        row.append(
                            sum(b[l] * self._mono(x, n2, d - l) for l in range(d + 1)) % p
                        )
                rows.append(row)
        self.n_ops += (u * u * u) // 3 + 20 * u
        return det_mod(rows, p) * z % p

    # ---- L1b: memoized W with halving recursion (4.14) -------------------
    def W(self, v: Vec) -> int:
        v = tuple(v)
        self.n_calls += 1
        got = self.memo.get(v)
        if got is not None:
            return got
        self.n_miss += 1
        if max(abs(t) for t in v) <= self.BASE:
            val = self._W_det(v)
        else:
            p = self.c.p
            b = tuple(t % 2 for t in v)  # residues, in {0,1}
            if not any(b):
                b = tuple([2] + [0] * (self.s - 1))  # 2 e_1
            Wb = self.W(b)
            uu = tuple((vi + bi) // 2 for vi, bi in zip(v, b))
            ww = tuple((vi - bi) // 2 for vi, bi in zip(v, b))
            ue, um = vadd(uu, self.e), vsub(uu, self.e)
            we, wm = vadd(ww, self.e), vsub(ww, self.e)
            val = (
                self.W(ue) * self.W(um) % p * self.W(ww) % p * self.W(ww)
                - self.W(we) * self.W(wm) % p * self.W(uu) % p * self.W(uu)
            ) % p
            val = val * pow(Wb, -1, p) % p
            self.n_ops += 8
        self.memo[v] = val
        return val

    # ---- L2: regularized quotient ---------------------------------------
    def Xv(self, v: Vec) -> int:
        p = self.c.p
        return (
            self.bases[0][0] * self.W(v) % p * self.W(v)
            - self.W(vadd(v, self.e)) * self.W(vsub(v, self.e))
        ) % p

    def ptower(self, t: int, bmax: int) -> List[int]:
        """Division-polynomial values P_1..P_bmax at t, in F_p.

        Uses the section 3.2 recurrences (Stange/Silverman):
          P_1 = P_2 = 1, F = 4t^3 + b2 t^2 + 2 b4 t + b6
          P_{2k+1} = F^{2 eps} P_{k+2} P_k^3 - F^{2(1-eps)} P_{k-1} P_{k+1}^3
          P_{2k}   = P_k (P_{k+2} P_{k-1}^2 - P_{k-2} P_{k+1}^2)
        with eps = [k even], over Z coefficients reduced mod p.
        """
        key = (t, bmax)
        got = self._tower.get(key)
        if got is not None:
            return got
        p, A, Bc = self.c.p, self.c.A, self.c.B
        b2, b4, b6, b8 = 0, 2 * A, 4 * Bc, -(A * A)
        t2 = t * t % p
        t3 = t2 * t % p
        t4 = t3 * t % p
        t5 = t4 * t % p
        t6 = t5 * t % p
        P = [0] * (max(bmax, 5) + 2)
        P[1] = P[2] = 1
        P[3] = (3 * t4 + b2 * t3 + 3 * b4 * t2 + 3 * b6 * t + b8) % p
        P[4] = (
            2 * t6
            + b2 * t5
            + 5 * b4 * t4
            + 10 * b6 * t3
            + 10 * b8 * t2
            + (b2 * b8 - b4 * b6) * t
            + (b4 * b8 - b6 * b6)
        ) % p
        F = (4 * t3 + b2 * t2 + 2 * b4 * t + b6) % p
        F2 = F * F % p
        k = 2
        while 2 * k + 1 <= bmax or 2 * k <= bmax:
            if 2 * k + 1 <= bmax:
                eps = (k % 2 == 0)
                P[2 * k + 1] = (
                    (F2 if eps else 1) * P[k + 2] % p * pow(P[k], 3, p)
                    - (1 if eps else F2) * P[k - 1] % p * pow(P[k + 1], 3, p)
                ) % p
            if 2 * k <= bmax and k >= 3:
                P[2 * k] = (
                    P[k]
                    * (
                        P[k + 2] * P[k - 1] % p * P[k - 1]
                        - P[k - 2] * P[k + 1] % p * P[k + 1]
                    )
                ) % p
            self.n_ops += 5
            k += 1
        self._tower[key] = P
        return P

    def Cbv(self, b: int, v: Vec) -> int:
        """C_{b,v} for odd b (eq. 3.9), including the hit property (3.12)."""
        assert b >= 1 and b % 2 == 1
        if b == 1:
            return 1
        p = self.c.p
        q2 = self.W(v) ** 2 % p
        l = (b * b - 1) // 2
        X = self.Xv(v)
        if q2 == 0:
            # (3.12): W_v = 0  =>  C_{b,v} = b * X_v^{l_b}
            return b * pow(X, l, p) % p
        t = X * pow(q2, -1, p) % p
        P = self.ptower(t, b)
        self.n_ops += 2 * l.bit_length() + 4
        return P[b] * pow(q2, l, p) % p

    def Cbig(self, c: int, h: int, v: Vec) -> int:
        """C_{c*Y^h, v} by the chain composition (4.12)."""
        Y = self.Y
        if h == 0:
            return self.Cbv(c, v)
        out = self.Cbv(c, vscale(Y ** h, v))
        Yi = 1
        for _ in range(h):
            out = out * self.Cbv(Y, vscale(Yi, v)) % self.c.p
            Yi *= Y
        return out

    # ---- cache/admin ------------------------------------------------------
    def clear_caches(self):
        self.memo.clear()
        self._tower.clear()


# --------------------------------------------------------------------------
# L3: the weight Omega (eq. 3.13) and the gate identity (Prop 3.2)
# --------------------------------------------------------------------------


class OmegaEval:
    """Weight Omega for one net, with a fixed odd-step chain 0=A0<...<At=M.

    steps: list of (c_j, h_j) meaning b_j = c_j * Y^{h_j} (odd differences).
    """

    def __init__(self, net: NetEval, Y: int, steps: Sequence[Tuple[int, int]]):
        assert Y % 2 == 1
        net.Y = Y
        self.net = net
        self.Y = Y
        self.steps = list(steps)
        self.A = [0]
        for c, h in self.steps:
            assert c % 2 == 1 and c >= 1
            self.A.append(self.A[-1] + c * Y ** h)
        self.t = len(self.steps)
        self.M = self.A[-1]
        self.n_omega = 0
        self.n_terms = 0

    def omega_terms(self, v: Vec) -> List[int]:
        """The t summands of eq. (3.13) (validation; Example 3.3 table)."""
        net = self.net
        e = net.e
        out = []
        for j in range(self.t):
            c, h = self.steps[j]
            term = net.Cbig(c, h, v)
            term = term * net.W(vadd(vscale(self.A[j + 1] + self.A[j], v), vscale(2, e))) % net.c.p
            for hh in range(self.t + 1):
                if hh in (j, j + 1):
                    continue
                w = net.W(vadd(vscale(self.A[hh], v), e))
                term = term * w % net.c.p * w % net.c.p
            out.append(term)
        return out

    def omega(self, v: Vec) -> int:
        self.n_omega += 1
        self.n_terms += self.t
        return sum(self.omega_terms(v)) % self.net.c.p

    def omega_closed(self, v: Vec) -> int:
        """Prop 3.2 closed form.  Needs tower to M: only for small M."""
        net = self.net
        e = net.e
        r = net.Cbv(self.M, v)
        r = r * net.W(vadd(vscale(self.M, v), vscale(2, e))) % net.c.p
        for h in range(1, self.t):
            w = net.W(vadd(vscale(self.A[h], v), e))
            r = r * w % net.c.p * w % net.c.p
        return r % net.c.p


def build_chain(M: int, Y: int) -> List[Tuple[int, int]]:
    """Odd-step chain 0 -> M from the base-Y digits (paper section 4.3)."""
    assert M % 2 == 1 and Y % 2 == 1
    steps = []
    m, h = M, 0
    while m:
        d = m % Y
        m //= Y
        if d == 0:
            h += 1
            continue
        if d % 2 == 1:
            steps.append((d, h))
        else:
            steps.extend([(d - 1, h), (1, h)])
        h += 1
    total = sum(c * Y ** h for c, h in steps)
    assert total == M
    return steps


# --------------------------------------------------------------------------
# L4: sphere search (paper section 4.2), direct evaluation
# --------------------------------------------------------------------------


class SphereSearch:
    def __init__(self, curve: Curve, P: Point, M: int, Q: Point = None):
        assert M % 2 == 1 and math.gcd(M, curve.p) == 1
        assert curve.mul(M, P) is None, "M must annihilate P"
        self.curve = curve
        self.P = P
        self.Q = Q
        self.M = M
        n = 3 + curve.p.bit_length()  # n = 3 + ceil(log2 q), q = p
        self.n = n
        # parameters (4.4)
        self.a = max(2, isqrt(n - 1) + 1)  # ceil(sqrt(n))
        if isqrt(n) ** 2 == n:
            self.a = isqrt(n)
        self.d = max(1, math.ceil(math.sqrt(12 * n / max(1, n.bit_length()))))
        self.g = max(1, math.ceil(self.a / self.d))
        self.A_rad = 1 << math.ceil(n / (2 * self.a))
        self.B = self.A_rad ** 2 + 1
        self.Y = self.B ** self.g
        self.Jstar = self.a * (self.B - 1) ** 2 // 4
        self.half = (self.B - 1) // 2
        self.chain = build_chain(M, self.Y)
        self.o1 = OmegaEval(NetEval(curve, [P]), self.Y, self.chain)
        self.o2 = None
        if Q is not None:
            assert curve.contains(Q)
            # rank-2 net is only admissible when x_Q != x_P (i.e. Q != +-P);
            # the edge cases are answered directly in log_search.
            if Q[0] != P[0]:
                self.o2 = OmegaEval(NetEval(curve, [P, Q]), self.Y, self.chain)
            self.Q = Q
        self._groups: Dict[int, Dict[int, List[Vec]]] = {}
        # cost counters
        self.n_queries = 0  # sphere sums evaluated
        self.n_omega_evals = 0  # Omega evaluations (per digit vector)

    # ---- sphere bookkeeping ----------------------------------------------
    def groups(self, k0: int) -> Dict[int, List[Vec]]:
        got = self._groups.get(k0)
        if got is None:
            g: Dict[int, List[Vec]] = defaultdict(list)
            if k0 == 0:
                g[0] = [()]
            else:
                half = self.half
                for x in product(range(-half, half + 1), repeat=k0):
                    g[sum(t * t for t in x)].append(x)
            got = dict(g)
            self._groups[k0] = got
        return got

    def Jmax(self, k0: int) -> int:
        return min(self.Jstar, k0 * self.half * self.half)

    @staticmethod
    def val(x: Vec, B: int) -> int:
        out = 0
        for j in range(len(x)):
            out += B ** j * x[j]
        return out

    # ---- sphere sums (direct evaluation) -----------------------------------
    def S1(self, C: int, J: int, k0: int) -> int:
        """sum_{||x||^2=J} Omega_1(C + val(x))  -- order search (rank 1)."""
        p = self.curve.p
        B = self.B
        total = 0
        for x in self.groups(k0).get(J, ()):  # type: ignore
            self.n_omega_evals += 1
            total += self.o1.omega((C + self.val(x, B),))
        self.n_queries += 1
        return total % p

    def S2(self, C: int, J: int, k0: int) -> int:
        """sum_{||x||^2=J} Omega_2((C + val(x), -1))  -- log search (rank 2)."""
        p = self.curve.p
        B = self.B
        total = 0
        for x in self.groups(k0).get(J, ()):  # type: ignore
            self.n_omega_evals += 1
            total += self.o2.omega((C + self.val(x, B), -1))
        self.n_queries += 1
        return total % p

    # ---- digit-restriction extraction (paper 4.2) ---------------------------
    def extract(self, C: int, J: int, k0: int, rank: int) -> int:
        S = self.S1 if rank == 1 else self.S2
        B = self.B
        while k0 > 0:
            found = None
            Bk = B ** (k0 - 1)
            for xt in range(-isqrt(J), isqrt(J) + 1):
                Jp = J - xt * xt
                if Jp < 0:
                    continue
                if S(C + xt * Bk, Jp, k0 - 1) != 0:
                    found = (xt, Jp)
                    break
            assert found is not None, "a nonzero sum must have a nonzero subsum"
            C += found[0] * Bk
            J = found[1]
            k0 -= 1
        assert J == 0
        return C

    # ---- order search ------------------------------------------------------
    def _is_exact_order(self, w: int) -> bool:
        if self.curve.mul(w, self.P) is not None:
            return False
        for q in prime_factors(w):
            if self.curve.mul(w // q, self.P) is None:
                return False
        return True

    def order_search(self, progress=None) -> int:
        """Find r = ord(P) per section 4.2 ('Order')."""
        c = self.curve
        # direct multiples up to 8aB (paper's fallback)
        # invariant: R == [k]P; return the first k with [k]P == O
        k = 1
        R = self.P
        while R is not None and k < 8 * self.a * self.B:
            R = c.add(R, self.P)
            k += 1
        if R is None:
            return k  # [k]P == O first
        witnesses: List[int] = []
        for k0 in range(1, self.a):
            Amax = 8 * self.a * self.B + 1
            for A in range(4 * self.a, Amax + 1):
                C = A * self.B ** k0
                for J in range(0, self.Jmax(k0) + 1):
                    if self.S1(C, J, k0) != 0:
                        i = self.extract(C, J, k0, rank=1)
                        assert c.mul(i, self.P) is None, "witness must kill P"
                        witnesses.append(i)
                self.o1.net.clear_caches()
                if progress and A % 64 == 0:
                    progress(A, k0, min(witnesses) if witnesses else None)
            if witnesses:
                w = min(witnesses)
                if self._is_exact_order(w):
                    return w
                # proper multiple: keep sweeping other k0
        if witnesses:
            w = min(witnesses)
            assert self._is_exact_order(w), "least witness should be the order"
            return w
        raise RuntimeError("order search failed (no witness found)")

    # ---- logarithm search ----------------------------------------------------
    def k0_for(self, r: int) -> int:
        k0 = 0
        for k in range(1, self.a):
            if 8 * self.a * self.B ** k <= r:
                k0 = k
        assert k0 >= 1, "r too small for the sphere family; use enumeration"
        return k0

    def log_search(self, r: int, progress=None):
        """Least i in [0,r) with [i]P = Q, or None.

        Edge targets are answered directly (paper section 4.2: "test Q=O,+-P
        first"); the sphere machinery is used only for the generic case.
        """
        c = self.curve
        if self.Q is None:
            return 0  # zero target has logarithm zero
        if self.P == self.Q:
            return 1
        if c.neg(self.P) == self.Q:
            return r - 1
        if r <= 8 * self.a * self.B:
            # bounded sizes: enumeration fallback (paper: repeated point addition)
            R = self.P
            i = 1
            while R is not None:
                if R == self.Q:
                    return i
                R = c.add(R, self.P)
                i += 1
            return None
        assert self.o2 is not None, "rank-2 net must be admissible here"
        k0 = self.k0_for(r)
        Amax = (r + self.B ** k0 - 1) // self.B ** k0
        for A in range(0, Amax + 1):
            C = A * self.B ** k0
            for J in range(0, self.Jmax(k0) + 1):
                if self.S2(C, J, k0) != 0:
                    i = self.extract(C, J, k0, rank=2)
                    assert c.mul(i, self.P) == self.Q, "extracted witness must solve"
                    return i % r
            self.o2.net.clear_caches()
            if progress and A % 16 == 0:
                progress(A, k0, None)
        return None  # every sphere sum vanished: no solution
