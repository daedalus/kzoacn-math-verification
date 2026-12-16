#!/usr/bin/env python3
"""Compare a confluent determinant to the group law in small prime fields."""

from functools import cache
from itertools import product
from math import comb, prod
from random import Random

rng = Random(347)


def addv(v, w):
    return tuple(a + b for a, b in zip(v, w))


def scale(m, v):
    return tuple(m * a for a in v)


def cross(u, v):
    return addv(u, v), addv(u, scale(-1, v))


def det(M, p):
    d = 1
    for i in range(len(M)):
        j = next((j for j in range(i, len(M)) if M[j][i] % p), None)
        if j is None:
            return 0
        if i != j:
            M[i], M[j] = M[j], M[i]
            d = -d
        d = d * M[i][i] % p
        inv = pow(M[i][i], -1, p)
        for j in range(i + 1, len(M)):
            u = M[j][i] * inv % p
            if u:
                for h in range(i + 1, len(M)):
                    M[j][h] = (M[j][h] - u * M[i][h]) % p
    return d


def factory(p, a1, a2, a3, a4, a6):
    def Z(x, y):
        return (2 * y + a1 * x + a3) % p

    def N(x):
        return (x**3 + a2 * x * x + a4 * x + a6) % p

    b2, b4, b6, b8 = (
        a1 * a1 + 4 * a2,
        2 * a4 + a1 * a3,
        a3 * a3 + 4 * a6,
        a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4,
    )
    if (-b2 * b2 * b8 - 8 * b4**3 - 27 * b6 * b6 + 9 * b2 * b4 * b6) % p == 0:
        return

    def P3(x):
        return (3 * x**4 + b2 * x**3 + 3 * b4 * x**2 + 3 * b6 * x + b8) % p

    def P4(x):
        return (
            2 * x**6
            + b2 * x**5
            + 5 * b4 * x**4
            + 10 * b6 * x**3
            + 10 * b8 * x**2
            + (b2 * b8 - b4 * b6) * x
            + b4 * b8
            - b6**2
        ) % p

    points = [
        (x, y)
        for x, y in product(range(p), repeat=2)
        if (y * y + (a1 * x + a3) * y - N(x)) % p == 0 and Z(x, y)
    ]

    def neg(P):
        if not P:
            return
        x, y = P
        return x, (-y - a1 * x - a3) % p

    def plus(P, Q):
        if not P:
            return Q
        if not Q:
            return P
        x, y = P
        u, v = Q
        if x == u:
            if P == neg(Q):
                return
            l = (3 * x * x + 2 * a2 * x + a4 - a1 * y) * pow(Z(x, y), -1, p) % p
        else:
            l = (v - y) * pow(u - x, -1, p) % p
        r = (l * l + a1 * l - a2 - x - u) % p
        return neg((r, (l * (r - x) + y) % p))

    def mul(n, P):
        if n < 0:
            return mul(-n, neg(P))
        if n == 0:
            return
        return plus(P, mul(n - 1, P))

    def net(bases):
        assert len({P[0] for P in bases}) == len(bases)

        @cache
        def point(v):
            P = None
            for n, Q in zip(v, bases):
                P = plus(P, mul(n, Q))
            return P

        @cache
        def W(v):
            u = sum(map(abs, v))
            if not u:
                return 0
            M = []
            z = 1
            for i, vi in enumerate(v):
                if not vi:
                    continue
                x, y = bases[i]
                m = abs(vi)
                eps = 1 if vi > 0 else -1
                h = m * (m - 1) // 2
                z *= (
                    (-1) ** h
                    * eps ** (m * u + sum(m * abs(vj) for vj in v[i + 1 :]))
                    * (-eps * Z(x, y)) ** h
                )
                for j in range(i + 1, len(v)):
                    if v[j] * vi > 0:
                        z *= pow(bases[j][0] - x, -m * abs(v[j]), p)
                b = [y if eps == 1 else neg(bases[i])[1]]
                for d in range(1, m):
                    nd = [N(x), 3 * x * x + 2 * a2 * x + a4, 3 * x + a2, 1][d] if d <= 3 else 0
                    b.append(
                        (nd - a1 * b[-1] - sum(b[j] * b[d - j] for j in range(1, d)))
                        * pow(eps * Z(x, y), -1, p)
                        % p
                    )

                def mono(n, d):
                    return 0 if d > n else comb(n, d) * pow(x, n - d, p) % p

                for d in range(m):
                    row = [int(d == 0)] + [
                        (
                            mono(j // 2, d)
                            if j % 2 == 0
                            else sum(b[l] * mono((j - 3) // 2, d - l) for l in range(d + 1)) % p
                        )
                        for j in range(2, u + 1)
                    ]
                    M.append(row)
            return det(M, p) * z % p

        e = (1,) + (0,) * (len(bases) - 1)

        def X(v):
            vp, vm = cross(v, e)
            return (bases[0][0] * W(v) ** 2 - W(vp) * W(vm)) % p

        def C(m, v):
            assert m in [1, 3, 5]
            q = W(v)
            l = (m * m - 1) // 2
            if q == 0:
                return m * pow(X(v), l, p) % p
            x = X(v) * pow(q, -2, p) % p
            F = ((a1 * x + a3) ** 2 + 4 * N(x)) % p
            r = {1: 1, 3: P3(x), 5: F * F * P4(x) - P3(x) ** 3}[m]
            return r * pow(q, 2 * l, p) % p

        return point, W, X, C

    return points, net, mul, Z


def example():
    p = 13
    points, net, mul, Z = factory(13, 0, 0, 0, 1, 1)
    point, W0, X, C = net([(4, 2)])
    W = cache(lambda n: W0((n,)))
    assert (point((9,)) is None) and point((3,)) is not None
    out = []
    A = [0, 1, 4, 9]
    for i in [0, 1, 8, 9]:
        row = [
            (
                C(A[j + 1] - A[j], (i,))
                * W((A[j + 1] + A[j]) * i + 2)
                * prod(W(t * i + 1) ** 2 for h, t in enumerate(A) if h not in [j, j + 1])
            )
            % p
            for j in range(3)
        ]
        out.append(row + [sum(row) % p])
    assert out == [[4, 12, 7, 10], [12, 9, 5, 0], [9, 4, 0, 0], [12, 10, 8, 4]]
    print("F13", out, flush=True)


def verify():
    for p in [2, 3, 5, 7, 11, 13, 17, 19, 23, 31]:
        cases = hits = 0
        for c in (
            product(range(p), repeat=5)
            if p <= 3
            else (tuple(rng.randrange(p) for _ in range(5)) for _ in range(50))
        ):
            result = factory(p, *c)
            if not result:
                continue
            points, net, mul, Z = result
            bases = list({P[0]: P for P in points}.values())
            if len(bases) < 2:
                continue
            rng.shuffle(bases)
            bases = bases[:3]
            s = len(bases)
            point, W, X, C = net(bases)
            for _ in range(45):
                randomv = lambda: tuple(rng.randint(-2, 2) for _ in range(s))
                u, v, w = randomv(), randomv(), randomv()
                P = point(v)
                if not P:
                    hits += 1
                assert (P is None) == (W(v) == 0)
                if P is None:
                    assert X(v) != 0
                else:
                    assert (X(v) - W(v) ** 2 * P[0]) % p == 0
                assert (W(scale(-1, v)) + W(v)) % p == 0
                for m in [1, 3, 5]:
                    assert (W(scale(m, v)) - W(v) * C(m, v)) % p == 0, (p, c, bases, v, m)

                def term(u, v, w):
                    a, b = cross(u, v)
                    return W(a) * W(b) * W(w) ** 2

                assert (term(u, v, w) + term(v, w, u) + term(w, u, v)) % p == 0
                cases += 1
            if cases >= 270:
                break
        print("F", p, "cases", cases, "hits", hits, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    example()
    verify()
