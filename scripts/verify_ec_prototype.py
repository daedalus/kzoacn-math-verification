"""Independent verification of ec_dlog_sphere_prototype.py claims."""
import importlib.util, math, os, random, sys

_PROTO = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      "..", "prototype", "ec_dlog_sphere_prototype.py")
spec = importlib.util.spec_from_file_location("proto", _PROTO)
m = importlib.util.module_from_spec(spec)
sys.modules["proto"] = m
spec.loader.exec_module(m)

k1, r1 = m.SECP256K1, m.SECP256R1

# 1. Constants vs authoritative closed forms (SEC 2 / NIST SP 800-186)
assert k1.p == 2**256 - 2**32 - 977 and (k1.a, k1.b) == (0, 7)
assert r1.p == 2**256 - 2**224 + 2**192 + 2**96 - 1 and r1.a == r1.p - 3
print("1. domain parameters match SEC2/NIST closed forms: PASS")

# 2. Are the claimed orders actually prime? (script never checks this)
def miller_rabin(n, rounds=48):
    if n < 2: return False
    for sp in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % sp == 0: return n == sp
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for _ in range(rounds):
        a = random.randrange(2, n - 1)
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True
print(f"2. secp256k1 n prime: {miller_rabin(k1.n)}, secp256r1 n prime: {miller_rabin(r1.n)}"
      " (probabilistic MR, 48 bases)")

# 3. Toy curve: 19 distinct multiples => order of G is exactly 19
c = m.toy_curve()
Qs = [m.mul(c, s, c.G) for s in range(19)]
print(f"3. toy-F17: {len(set(Qs))} distinct multiples of G (expect 19)")

# 4. balanced_digits: defined but NEVER called in the file (dead code).
#    Verify its documented claim anyway: unique balanced rep over [-62, 62].
for v in range(-62, 63):
    ds = m.balanced_digits(v, 5, 3)
    assert all(-2 <= d <= 2 for d in ds) and m.digit_value(ds, 5) == v
try:
    m.balanced_digits(63, 5, 3)
    print("4. balanced_digits roundtrip PASS, overflow guard FAIL")
except OverflowError:
    print("4. balanced_digits roundtrip over [-62,62] PASS, overflow guard PASS (but it is dead code)")

# 5. Edge case: secret 0 -> Q is the point at infinity
rec, J, calls = m.sphere_oracle_dlog(c, None)
print(f"5. secret 0 (Q = infinity) recovered as {rec} at shell J={J} with {calls} call(s)")

# 6. What this oracle model costs at secp256k1 scale (paper's own parameters)
nbits = 259                      # n = 3 + ceil(log2 q)
alpha = math.sqrt(12)
d = alpha * math.sqrt(nbits / math.log2(nbits))   # paper: d ~ alpha*sqrt(n/log n)
logY = nbits / d                  # paper cost.tex: log2 Y = n/d + O(sqrt n)
box = d * logY
print(f"6. paper params at q~2^256: d ~= {d:.1f} blocks, log2 Y ~= {logY:.1f}, "
      f"full digit box ~= 2^{box:.0f} points")
print(f"   i.e. oracle enumeration ~= {2**box / 2**256:.0f}x exhaustive scalar search; "
      f"Pollard rho is 2^128 -- the oracle layer alone is not an attack")
