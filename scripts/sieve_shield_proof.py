"""
THE SIEVE SHIELD: Why p1 ending in 9 dominates Goldbach-Chen triads
====================================================================

Observation: In P = p1 + c + 1 (c prime or semiprime), the top p1 
values overwhelmingly end in 9. Gemini called this a "Ghost Axiom."

Hypothesis: It's mod-5 arithmetic. When p1 ≡ 9 (mod 10), the 
remainder c = P-1-p1 NEVER ends in 5 or 0, so it's never divisible 
by 5 (for c > 5). Other terminal digits of p1 produce c ending 
in 5 exactly 25% of the time.

Let's prove it.
"""

import numpy as np
from collections import Counter

# Sieve
LIMIT = 50000
sieve = [True] * LIMIT
sieve[0] = sieve[1] = False
for x in range(2, int(LIMIT**0.5) + 1):
    if sieve[x]:
        for i in range(x*x, LIMIT, x):
            sieve[i] = False
primes = [i for i in range(2, LIMIT) if sieve[i]]
prime_set = set(primes)

# Semiprimes
semiprimes = set()
for i in range(len(primes)):
    for j in range(i, len(primes)):
        p = primes[i] * primes[j]
        if p >= LIMIT:
            break
        semiprimes.add(p)
valid_c = prime_set.union(semiprimes)

# ============================================================
# PART 1: Prove the mod-10 mechanism
# ============================================================
print("=" * 70)
print("PART 1: Why primes ending in 9 win — the mod-10 proof")
print("=" * 70)

# For P prime > 5: P mod 10 ∈ {1, 3, 7, 9}
# P-1 mod 10 ∈ {0, 2, 6, 8}
# c = (P-1) - p1, so c mod 10 = (P-1 mod 10) - (p1 mod 10) mod 10

print("\nc mod 10 for each (P mod 10, p1 mod 10) combination:")
print(f"{'':>12} | P≡1 (P-1≡0) | P≡3 (P-1≡2) | P≡7 (P-1≡6) | P≡9 (P-1≡8)")
print("-" * 72)
for p1_mod in [1, 3, 7, 9]:
    c_mods = []
    for pm1_mod in [0, 2, 6, 8]:
        c_mod = (pm1_mod - p1_mod) % 10
        c_mods.append(c_mod)
    has_five = "5" in [str(c) for c in c_mods]
    has_even = any(c % 2 == 0 for c in c_mods)
    marker = "" if has_five else " ← NO 5s!"
    print(f"p1 ≡ {p1_mod} (mod 10) | {c_mods[0]:>11} | {c_mods[1]:>11} | {c_mods[2]:>11} | {c_mods[3]:>11}{marker}")

print("""
KEY INSIGHT:
- p1 ≡ 9 (mod 10): c mod 10 ∈ {1, 3, 7, 9} — ALL coprime to 10
- p1 ≡ 1 (mod 10): c mod 10 ∈ {9, 1, 5, 7} — contains 5 (25%)  
- p1 ≡ 3 (mod 10): c mod 10 ∈ {7, 9, 3, 5} — contains 5 (25%)
- p1 ≡ 7 (mod 10): c mod 10 ∈ {3, 5, 9, 1} — contains 5 (25%)

When c ends in 5 and c > 5, it's divisible by 5 → NOT prime.
So p1 ending in 9 avoids wasting 25% of its attempts on c divisible by 5.
This is not a "Ghost Axiom." It's the Chinese Remainder Theorem.
""")

# ============================================================
# PART 2: The FULL mod-30 picture
# ============================================================
print("=" * 70)
print("PART 2: The full mod-30 story")  
print("=" * 70)

# Admissible residues mod 30 for primes > 5
cols = [1, 7, 11, 13, 17, 19, 23, 29]

# For each p1 residue class, what c residues arise?
print("\nFor P = p1 + c + 1, with P and p1 in admissible columns mod 30:")
print("c mod 30 values for each p1 column (across all P columns):\n")

for p1_col in cols:
    c_residues = []
    for P_col in cols:
        # P ≡ P_col (mod 30), p1 ≡ p1_col (mod 30)
        # c = P - 1 - p1, so c ≡ P_col - 1 - p1_col (mod 30)
        c_mod = (P_col - 1 - p1_col) % 30
        c_residues.append(c_mod)
    
    # How many of these c residues are coprime to 30?
    coprime_to_30 = sum(1 for c in c_residues if np.gcd(c, 30) == 1)
    # How many are divisible by small primes?
    div_by_2 = sum(1 for c in c_residues if c % 2 == 0)
    div_by_3 = sum(1 for c in c_residues if c % 3 == 0)
    div_by_5 = sum(1 for c in c_residues if c % 5 == 0)
    # c=0 means P-1 = p1 exactly, c must be positive
    has_zero = sum(1 for c in c_residues if c == 0)
    
    print(f"  p1 ≡ {p1_col:2d}: c mod 30 ∈ {sorted(set(c_residues))}")
    print(f"          coprime to 30: {coprime_to_30}/8, div by 2: {div_by_2}/8, "
          f"div by 3: {div_by_3}/8, div by 5: {div_by_5}/8, c≡0: {has_zero}/8")

# ============================================================
# PART 3: Empirical verification across terminal digits
# ============================================================
print()
print("=" * 70)
print("PART 3: Empirical hit rate by p1 terminal digit")
print("=" * 70)

# For each p1, count successes and attempts
digit_successes = Counter()
digit_attempts = Counter()

for P in primes:
    if P <= 5:
        continue
    for p1 in primes:
        if p1 >= P - 1:
            break
        if p1 <= 5:
            continue
        d = p1 % 10
        digit_attempts[d] += 1
        c = P - 1 - p1
        if c > 0 and c in valid_c:
            digit_successes[d] += 1

print(f"\n{'Last digit':>11} | {'Attempts':>10} | {'Successes':>10} | {'Hit Rate':>10}")
print("-" * 50)
for d in [1, 3, 7, 9]:
    rate = digit_successes[d] / digit_attempts[d] if digit_attempts[d] > 0 else 0
    print(f"{d:11d} | {digit_attempts[d]:10d} | {digit_successes[d]:10d} | {rate:10.4f}")

advantage = (digit_successes[9] / digit_attempts[9]) / (
    np.mean([digit_successes[d] / digit_attempts[d] for d in [1, 3, 7]])) - 1
print(f"\nDigit-9 advantage over average of {1,3,7}: {advantage*100:+.2f}%")

# ============================================================
# PART 4: Is there a mod-30 column effect beyond mod-10?
# ============================================================
print()
print("=" * 70)
print("PART 4: Hit rate by mod-30 column (is there structure beyond mod 10?)")
print("=" * 70)

col_successes = Counter()
col_attempts = Counter()

for P in primes:
    if P <= 5:
        continue
    for p1 in primes:
        if p1 >= P - 1:
            break
        if p1 <= 5:
            continue
        col = p1 % 30
        col_attempts[col] += 1
        c = P - 1 - p1
        if c > 0 and c in valid_c:
            col_successes[col] += 1

print(f"\n{'p1 mod 30':>10} | {'mod 10':>6} | {'Hit Rate':>10} | {'Attempts':>10}")
print("-" * 48)
for col in cols:
    rate = col_successes[col] / col_attempts[col] if col_attempts[col] > 0 else 0
    print(f"{col:10d} | {col % 10:6d} | {rate:10.4f} | {col_attempts[col]:10d}")

# Group by mod 10
print("\nGrouped by terminal digit:")
for d in [1, 3, 7, 9]:
    rates = []
    for col in cols:
        if col % 10 == d and col_attempts[col] > 0:
            rates.append(col_successes[col] / col_attempts[col])
    print(f"  Digit {d}: columns have rates {[f'{r:.4f}' for r in rates]}, "
          f"spread = {max(rates)-min(rates):.4f}")

# ============================================================
# PART 5: Does the Boltzmann framework CORRECTLY connect to Goldbach?
# ============================================================
print()
print("=" * 70)
print("PART 5: Can the Boltzmann temperature correctly predict Goldbach?")
print("=" * 70)

print("""
The Hardy-Littlewood Goldbach conjecture says:

    G(2n) ~ C₂ × (2n / ln²(2n)) × ∏_{p|2n, p>2} (p-1)/(p-2)

The ln²(2n) factor comes from: each of p1 and p2 has density ~1/ln(n).
Joint probability of both being prime ~ 1/ln²(n).

In the Boltzmann framework, T = ln(N) is the "temperature."
So G(2n) ~ C₂ × 2n/T² × (singular series).

This is NOT a transition matrix result — it's just the PNT squared.
The Boltzmann transition matrix describes consecutive-prime hops.
Goldbach involves arbitrary (non-consecutive) prime pairs.

The connection to "temperature" is real but trivial:
both use ln(N) because both depend on prime density.
The transition matrix structure (diagonal suppression, chirality)
is irrelevant to Goldbach.
""")

# Quick test: does G(2n) / (2n/ln²(2n)) converge to a constant × singular series?
from scipy.stats import pearsonr

evens = list(range(100, LIMIT, 2))
empirical_g = []
for e in evens:
    ways = 0
    for p in primes:
        if p > e // 2:
            break
        if (e - p) in prime_set:
            ways += 1
    empirical_g.append(ways)

hl_base = [e / (np.log(e) ** 2) for e in evens]
corr_base, _ = pearsonr(empirical_g, hl_base)

# With singular series
def singular_series_30(e):
    """Simple singular series based on small prime factors."""
    product = 1.0
    for p in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31]:
        if e % p == 0:
            product *= (p - 1) / (p - 2)
    return product

hl_full = [e / (np.log(e) ** 2) * singular_series_30(e) for e in evens]
corr_full, _ = pearsonr(empirical_g, hl_full)

print(f"Correlation of G(2n) with 2n/ln²(2n):                    r = {corr_base:.6f}")
print(f"Correlation of G(2n) with 2n/ln²(2n) × singular series:  r = {corr_full:.6f}")
print(f"\nHardy-Littlewood (1923) already explains this to r = {corr_full:.4f}.")
print("No new physics needed.")
