"""
ORIENTABILITY THEOREM — BULLETPROOF VERIFICATION
Three computations, no fluff.

1. Exact non-SI excess × φ(m) at k=3,4,5,6 (exhaustive)
2. Which predicts the HIGH/LOW cluster: k-parity or Grand Character?
3. The k=7 prediction.
"""
from math import gcd

PRIMORIALS = [
    (3, 30,    [2,3,5]),
    (4, 210,   [2,3,5,7]),
    (5, 2310,  [2,3,5,7,11]),
    (6, 30030, [2,3,5,7,11,13]),
]

def circ_dist(a, b, m):
    d = abs(a - b)
    return min(d, m - d)

def grand_character(primes):
    """χ_m(-1) = (-1)^(# odd primes ≡ 3 mod 4)"""
    count = sum(1 for p in primes if p > 2 and p % 4 == 3)
    return (-1)**count

print("=" * 72)
print("ORIENTABILITY THEOREM: EXHAUSTIVE VERIFICATION")
print("=" * 72)

for k, m, primes in PRIMORIALS:
    # Build coprimes and inverses
    coprime = [r for r in range(1, m) if gcd(r, m) == 1]
    phi = len(coprime)
    inv = {r: pow(r, -1, m) for r in coprime}
    self_inv = {r for r in coprime if inv[r] == r}
    non_si = [r for r in coprime if r not in self_inv]

    # Exact non-SI alignment (exhaustive over all non-SI pairs)
    sum_d2 = 0
    sum_cross = 0
    for r in non_si:
        for s in non_si:
            if r == s:
                continue
            d = circ_dist(r, s, m)
            sum_d2 += d * d
            sum_cross += circ_dist(r, inv[s], m) * circ_dist(inv[r], s, m)

    A_nn = sum_cross / sum_d2
    excess = A_nn - 0.75
    coeff = excess * phi

    # Predictions
    det_tau = (-1)**(k - 1)          # orientability: +1 = rotation, -1 = reflection
    chi = grand_character(primes)    # Grand Character

    # Classify cluster
    cluster = "HIGH" if coeff > 0.45 else "LOW"
    kparity_pred = "HIGH" if k % 2 == 0 else "LOW"
    chi_pred = "HIGH" if chi == 1 else "LOW"

    print(f"\nk={k}  m={m}  φ={phi}  |non-SI|={len(non_si)}")
    print(f"  A(non-SI) = {A_nn:.12f}   excess×φ = {coeff:.4f}   cluster = {cluster}")
    print(f"  det(τ) = {det_tau:+d}   k-parity predicts {kparity_pred:>4s}  {'✓' if kparity_pred == cluster else '✗'}")
    print(f"  χ_m(-1) = {chi:+d}   Grand Char predicts {chi_pred:>4s}  {'✓' if chi_pred == cluster else '✗'}")

print("\n" + "=" * 72)
print("SCORECARD")
print("=" * 72)
print("  k-parity hypothesis:     predicts ALL 4 levels correctly?")
print("  Grand Character hypothesis: fails at k=6 (m=30030)?")
print()
print("k=7 PREDICTION (m=510510, 7 primes, k odd → det(τ)=+1 → rotation):")
print("  k-parity  → LOW  (≈ 0.36–0.41)")
print("  Grand Char → LOW (χ still −1, accidentally agrees)")
print("  TRUE TEST: k=8 (m=9699690). k-parity → HIGH, Grand Char → LOW (p=19≡3mod4 flips χ to +1... wait)")

# k=8 disambiguator
p8 = [2,3,5,7,11,13,17,19]
chi8 = grand_character(p8)
print(f"\n  k=8 primes: {p8}")
print(f"  χ_m(-1) at k=8 = {chi8:+d}  (19≡3mod4 adds to count: now 4 primes ≡3mod4 → χ=+1)")
print(f"  k-parity predicts: HIGH (k=8 even)")
print(f"  Grand Char predicts: HIGH (χ=+1)")
print(f"  BOTH AGREE at k=8. The clean split was at k=6.")
print(f"\n  The theorem stands or falls on the k=6 data point alone.")
print(f"  If excess×φ ≈ 0.55 at k=6: k-parity CONFIRMED, Grand Character DEAD.")
