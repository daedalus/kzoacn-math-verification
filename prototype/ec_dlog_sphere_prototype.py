#!/usr/bin/env python3
"""
Research prototype: elliptic-curve DLP sphere isolation.

Implemented:
  - Pure-Python affine arithmetic for secp256k1 and secp256r1.
  - Validation of each standard base point and its claimed order.
  - A small, exact "sphere query" reference model on a toy curve.
  - Exhaustive tests of the toy DLP recovery for every scalar.

Important research boundary:
  The toy sphere query below evaluates [i]P == Q directly. It is an oracle
  reference model for the integer/sphere-isolation layer, NOT the paper's
  elliptic-net weighted-sum evaluator. It therefore does not implement the
  proposed subexponential algorithm and cannot recover secp256k1/P-256 keys.

Python 3.10+, standard library only.
"""

from __future__ import annotations

import argparse
import itertools
import secrets
import time
from dataclasses import dataclass
from typing import Optional

Point = Optional[tuple[int, int]]  # None is the point at infinity


@dataclass(frozen=True)
class Curve:
    name: str
    p: int
    a: int
    b: int
    gx: int
    gy: int
    n: int

    @property
    def G(self) -> Point:
        return (self.gx, self.gy)


SECP256K1 = Curve(
    "secp256k1",
    0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F,
    0,
    7,
    0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798,
    0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8,
    0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141,
)

SECP256R1 = Curve(
    "secp256r1",
    0xFFFFFFFF00000001000000000000000000000000FFFFFFFFFFFFFFFFFFFFFFFF,
    0xFFFFFFFF00000001000000000000000000000000FFFFFFFFFFFFFFFFFFFFFFFF - 3,
    0x5AC635D8AA3A93E7B3EBBD55769886BC651D06B0CC53B0F63BCE3C3E27D2604B,
    0x6B17D1F2E12C4247F8BCE6E563A440F277037D812DEB33A0F4A13945D898C296,
    0x4FE342E2FE1A7F9B8EE7EB4A7C0F9E162BCE33576B315ECECBB6406837BF51F5,
    0xFFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551,
)


def inv(x: int, p: int) -> int:
    x %= p
    if x == 0:
        raise ZeroDivisionError("inverse of zero")
    return pow(x, -1, p)


def on_curve(c: Curve, P: Point) -> bool:
    if P is None:
        return True
    x, y = P
    return (
        0 <= x < c.p
        and 0 <= y < c.p
        and (y * y - (x * x * x + c.a * x + c.b)) % c.p == 0
    )


def add(c: Curve, P: Point, Q: Point) -> Point:
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    p = c.p

    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        if y1 % p == 0:
            return None
        lam = (3 * x1 * x1 + c.a) * inv(2 * y1, p) % p
    else:
        lam = (y2 - y1) * inv(x2 - x1, p) % p

    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    R = (x3, y3)
    if not on_curve(c, R):
        raise ArithmeticError("addition left the curve")
    return R


def mul(c: Curve, k: int, P: Point) -> Point:
    if P is None or k == 0:
        return None
    if k < 0:
        assert P is not None
        return mul(c, -k, (P[0], (-P[1]) % c.p))
    if not on_curve(c, P):
        raise ValueError("invalid input point")
    out = None
    addend = P
    while k:
        if k & 1:
            out = add(c, out, addend)
        addend = add(c, addend, addend)
        k >>= 1
    return out


def validate_standard_curve(c: Curve, trials: int = 2) -> None:
    disc = (4 * pow(c.a, 3, c.p) + 27 * pow(c.b, 2, c.p)) % c.p
    assert disc != 0, "singular curve"
    assert on_curve(c, c.G), "base point not on curve"

    start = time.perf_counter()
    assert mul(c, c.n, c.G) is None, "claimed generator order failed"
    order_seconds = time.perf_counter() - start

    for _ in range(trials):
        k = secrets.randbelow(c.n - 1) + 1
        Q = mul(c, k, c.G)
        assert Q is not None and on_curve(c, Q)
        assert add(c, Q, mul(c, -1, Q)) is None

    print(f"{c.name}: curve, G, nG=O and {trials} random scalar tests PASS "
          f"(order check {order_seconds:.3f}s)")


def balanced_digits(value: int, base: int, width: int) -> tuple[int, ...]:
    """Unique balanced-base representation in the requested width, if it fits."""
    if base < 3 or base % 2 == 0:
        raise ValueError("base must be odd and at least 3")
    half = base // 2
    digits = []
    x = value
    for _ in range(width):
        r = x % base
        if r > half:
            r -= base
        digits.append(r)
        x = (x - r) // base
    if x:
        raise OverflowError("value does not fit in the requested balanced width")
    return tuple(digits)


def digit_value(digits: tuple[int, ...], base: int) -> int:
    return sum(d * base**j for j, d in enumerate(digits))


def sphere_vectors(width: int, half_base: int):
    """Enumerate the finite balanced digit box, grouped by squared norm."""
    groups: dict[int, list[tuple[int, ...]]] = {}
    for digits in itertools.product(range(-half_base, half_base + 1), repeat=width):
        J = sum(d * d for d in digits)
        groups.setdefault(J, []).append(digits)
    return groups


def sphere_oracle_dlog(
    c: Curve, Q: Point, *, center: int = 0, base: int = 5, width: int = 3
) -> tuple[int, int, int]:
    """
    Toy reference implementation of the sphere-isolation search.

    For each squared-norm shell J, directly test every represented integer i:
        i = center + sum(base**j * digit[j])
    and count those satisfying [i]G == Q.

    This direct point test substitutes for the paper's sophisticated elliptic-
    net weighted sum. It is intentionally only a small-instance oracle.
    Returns (least recovered scalar mod n, shell J, number of oracle calls).
    """
    half = base // 2
    shells = sphere_vectors(width, half)
    calls = 0
    for J in sorted(shells):
        hits = []
        for digits in shells[J]:
            exponent = center + digit_value(digits, base)
            calls += 1
            if mul(c, exponent, c.G) == Q:
                hits.append(exponent % c.n)
        if hits:
            # Independently verify candidates, then return the least residue.
            candidates = sorted(set(hits))
            for k in candidates:
                if mul(c, k, c.G) == Q:
                    return k, J, calls
    raise ValueError("no logarithm found inside the represented interval")


def toy_curve() -> Curve:
    # y^2 = x^3 + 2x + 2 over F_17; G=(5,1) has prime order 19.
    return Curve("toy-F17", 17, 2, 2, 5, 1, 19)


def run_toy_exhaustive_test() -> None:
    c = toy_curve()
    assert on_curve(c, c.G)
    assert mul(c, c.n, c.G) is None
    # Base 5, width 3 represents every integer from -62 through 62.
    # Every residue 0..18 is therefore represented around center zero.
    total_calls = 0
    max_shell = 0
    for secret in range(c.n):
        Q = mul(c, secret, c.G)
        recovered, shell, calls = sphere_oracle_dlog(c, Q)
        assert recovered == secret, (secret, recovered)
        total_calls += calls
        max_shell = max(max_shell, shell)
    print("toy-F17: recovered all 19 possible scalars with sphere-oracle model PASS")
    print(f"  base=5, width=3, max squared shell={max_shell}")
    print(f"  total direct point-oracle calls across 19 tests={total_calls}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trials", type=int, default=2)
    parser.add_argument("--skip-toy", action="store_true")
    args = parser.parse_args()
    if args.trials < 1:
        parser.error("--trials must be >= 1")

    print("ECC research prototype — NOT a production cryptographic implementation")
    validate_standard_curve(SECP256K1, args.trials)
    validate_standard_curve(SECP256R1, args.trials)
    if not args.skip_toy:
        run_toy_exhaustive_test()

    print("\nBoundary: no secp256k1 or secp256r1 discrete logarithm was attempted.")
    print("The paper's elliptic-net / weighted-sum evaluator remains unimplemented.")


if __name__ == "__main__":
    main()
