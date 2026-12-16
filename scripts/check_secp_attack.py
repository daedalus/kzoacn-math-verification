import math

def X(n):  # the paper's scale X_n = sqrt(n log2 n), n = 3 + ceil(log2 q)
    return math.sqrt(n * math.log2(n))

def attack_bits(c, field_bits):  # log2 of claimed time bound
    return c * X(3 + field_bits)

sqrt12 = math.sqrt(12)
print(f"sqrt12 = {sqrt12:.4f}")

# 256-bit fields (secp256k1 / P-256: q = p ~ 2^256)
n256 = 3 + 256
Xn = X(n256)
print(f"X_n(n=259) = {Xn:.3f}")
print(f"claimed attack, c=sqrt12, 256-bit field: 2^{attack_bits(sqrt12, 256):.1f} transitions")

# Pollard rho for prime-order group ~ 2^256: sqrt(pi/4 * n)
rho_bits = 256/2 + 0.5*math.log2(math.pi/4)
print(f"Pollard rho on 256-bit prime-order group: 2^{rho_bits:.1f} group ops")

# what constant c would match rho (2^128) at 256 bits
print(f"c needed to beat rho at 256 bits: {128/Xn:.3f}")

# crossover field size where c=sqrt12 beats rho (sqrt12*sqrt(m log2 m) = m/2)
f = lambda m: sqrt12*math.sqrt(m*math.log2(m)) - m/2
lo, hi = 100, 2000
for _ in range(200):
    mid = (lo+hi)/2
    if f(mid) > 0: lo = mid
    else: hi = mid
print(f"crossover: rho is better below ~{(lo+hi)/2:.0f}-bit fields")

# roadmap constants evaluated at 256 bits
for c, name in [(math.sqrt(10), "sqrt10 (their first target)"),
                (3, "3 (their primary target)"),
                (2*math.sqrt(2), "2sqrt2"),
                (math.sqrt(6), "sqrt6 (CM/j=0 companion claim)")]:
    print(f"c={c:.4f} [{name}]: 2^{attack_bits(c, 256):.1f}")

# other standard curves for context
for m, name in [(384, "P-384"), (521, "P-521")]:
    print(f"{name}: attack 2^{attack_bits(sqrt12, m):.1f} vs rho 2^{m/2:.1f}")

# secp256k1 structure checks
p = 2**256 - 2**32 - 977
print(f"\nsecp256k1: p ~ 2^{p.bit_length()}, p mod 3 = {p % 3} (curve y^2=x^3+7 has j=0, CM disc -3)")

# absolute magnitudes for feasibility context
print(f"\n2^128 ~ {2**128:.2e}, 2^158 ~ {2**158:.2e}")
