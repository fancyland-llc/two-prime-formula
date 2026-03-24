"""
CHEBYSHEV COOLING LAW: BULLETPROOF

Prediction: deficit retreats when and only when I(k) = |n+ - n-| = 0.

k=9:  p=23≡3mod4, I goes 1→2. Prediction: NO retreat (deficit ≤ k=8).
k=10: p=29≡1mod4, I goes 2→1. Prediction: plunge (deficit < k=9).

k=9 has φ=36.5M — too large for exhaustive. Use Monte Carlo.
k=10 has φ=1B — definitely Monte Carlo.
"""
import random
from math import gcd

PRIMES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29]

def primorial(k):
    m = 1
    for i in range(k): m *= PRIMES[i]
    return m

def inv_disp_mc(m, samples=5_000_000):
    """Monte Carlo estimate of var(r^{-1} - r) / (m^2/12)."""
    total_sq = 0
    count = 0
    half = m // 2
    while count < samples:
        r = random.randint(1, m - 1)
        if gcd(r, m) != 1:
            continue
        r_inv = pow(r, -1, m)
        delta = r_inv - r
        if delta > half: delta -= m
        elif delta < -half: delta += m
        total_sq += delta * delta
        count += 1
    var = total_sq / count
    return var / (m * m / 12.0)

def inv_disp_exact(m):
    """Exact computation for small m."""
    total_sq = 0
    count = 0
    half = m // 2
    for r in range(1, m):
        if gcd(r, m) != 1: continue
        r_inv = pow(r, -1, m)
        delta = r_inv - r
        if delta > half: delta -= m
        elif delta < -half: delta += m
        total_sq += delta * delta
        count += 1
    return total_sq / count / (m * m / 12.0)

print("=" * 78)
print("CHEBYSHEV COOLING LAW: BULLETPROOF VERIFICATION")
print("=" * 78)
print()

# Exact for k=3..8 (reconfirm), MC for k=9,10
for k in range(3, 11):
    m = primorial(k)
    odd_p = [p for p in PRIMES[:k] if p > 2]
    n_plus = sum(1 for p in odd_p if p % 4 == 1)
    n_minus = sum(1 for p in odd_p if p % 4 == 3)
    I = abs(n_plus - n_minus)
    bal = "TIED" if I == 0 else f"I={I}"

    if k <= 8:
        ratio = inv_disp_exact(m)
        method = "exact"
    else:
        ratio = inv_disp_mc(m, samples=5_000_000)
        method = "MC 5M"

    deficit = 1.0 - ratio
    print(f"k={k:>2d}  m={m:>12d}  (n+,n-)=({n_plus},{n_minus})  {bal:>6s}  "
          f"deficit={deficit:+.6f}  [{method}]")

print()
print("=" * 78)
print("VERDICT")
print("=" * 78)
print()
print("Prediction k=9 (I=2): deficit should NOT retreat → deficit ≤ 0.000624")
print("Prediction k=10 (I=1): deficit should plunge further → deficit < k=9")
print()
print("If k=9 deficit > 0.000624: RETREAT → Chebyshev Law WRONG")
print("If k=9 deficit ≤ 0.000624: Chebyshev Law holds for k=9")
