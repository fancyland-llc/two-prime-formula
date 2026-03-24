"""
CHIRALITY COMPOSITION AT EACH BIFURCATION

Look at the columns, not the rows.
At each primorial level, count how many odd primes are ≡1 mod 4 vs ≡3 mod 4.
Cross-reference with the inversion displacement variance deficit.
"""
from math import gcd

PRIMES = [2, 3, 5, 7, 11, 13, 17, 19, 23]

def primorial(k):
    m = 1
    for i in range(k): m *= PRIMES[i]
    return m

def inv_disp_variance_ratio(m):
    total_sq = 0
    count = 0
    for r in range(1, m):
        if gcd(r, m) != 1: continue
        r_inv = pow(r, -1, m)
        delta = r_inv - r
        if delta > m // 2: delta -= m
        elif delta < -(m // 2): delta += m
        total_sq += delta * delta
        count += 1
    return total_sq / count / (m * m / 12.0)

print("=" * 80)
print("CHIRALITY COMPOSITION vs DISPLACEMENT VARIANCE DEFICIT")
print("=" * 80)
print()
print(f"{'k':>2s}  {'m':>10s}  {'p_new':>5s}  {'p%4':>3s}  "
      f"{'n+':>3s}  {'n-':>3s}  {'|n+-n-|':>7s}  {'balanced':>8s}  "
      f"{'deficit':>10s}")
print("-" * 80)

for k in range(3, 9):
    m = primorial(k)
    odd_primes = [p for p in PRIMES[:k] if p > 2]
    n_plus = sum(1 for p in odd_primes if p % 4 == 1)   # ≡1 mod 4
    n_minus = sum(1 for p in odd_primes if p % 4 == 3)   # ≡3 mod 4
    imbalance = abs(n_plus - n_minus)
    balanced = "YES" if n_plus == n_minus else "no"
    p_new = PRIMES[k - 1]
    p_mod4 = p_new % 4

    ratio = inv_disp_variance_ratio(m)
    deficit = 1.0 - ratio

    print(f"{k:>2d}  {m:>10d}  {p_new:>5d}  {'≡'+str(p_mod4):>3s}  "
          f"{n_plus:>3d}  {n_minus:>3d}  {imbalance:>7d}  {balanced:>8s}  "
          f"{deficit:>+10.6f}")

print()
print("=" * 80)
print("PATTERN?")
print("=" * 80)
print("Balanced (n+ = n-):  k=3 (1,1) and k=7 (3,3)")
print("Those are the two anomalous points (large deficit / retreat).")
print()
print("Next balanced level: k=? where n+ = n- again")
# Find next balanced
n_plus = 0
n_minus = 0
for i, p in enumerate(PRIMES):
    if p == 2: continue
    if p % 4 == 1: n_plus += 1
    else: n_minus += 1
    k = i + 1
    if k >= 3:
        print(f"  k={k:>2d}  p={p:>3d}  (n+,n-)=({n_plus},{n_minus})  "
              f"balanced={'YES' if n_plus == n_minus else 'no'}")

# Extend to more primes
MORE_PRIMES = [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47]
print()
print("Extended chirality composition (no computation, just counting):")
n_plus = 0
n_minus = 0
for i, p in enumerate(MORE_PRIMES):
    if p == 2: continue
    if p % 4 == 1: n_plus += 1
    else: n_minus += 1
    k = i + 1
    bal = "◄ BALANCED" if n_plus == n_minus else ""
    print(f"  k={k:>2d}  p={p:>3d}  p%4={p%4}  (n+,n-)=({n_plus},{n_minus})  {bal}")
