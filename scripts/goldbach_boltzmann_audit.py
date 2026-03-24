"""
AUDIT: Gemini's Goldbach-Boltzmann Claims
==========================================
Systematically verify every numerical claim from the Disneyland conversation.

Tests:
1. Reproduce the Goldbach band correlation (claimed r=0.8383)
2. Reproduce the chirality correction (claimed 0.8383 -> 0.8914)
3. Test the "primes ending in 9" claim
4. Audit the energy cost formulation (is it mathematically coherent?)
5. Build a PROPER Boltzmann-Goldbach model from the paper's actual formula
6. Compare proper model vs Gemini's ad-hoc model
"""

import numpy as np
from scipy.stats import pearsonr
from collections import Counter

# ============================================================
# SIEVE
# ============================================================
LIMIT = 20000

def sieve_primes(n):
    s = [True] * n
    s[0] = s[1] = False
    for x in range(2, int(n**0.5) + 1):
        if s[x]:
            for i in range(x*x, n, x):
                s[i] = False
    return [i for i in range(2, n) if s[i]]

primes = sieve_primes(LIMIT)
prime_set = set(primes)

# ============================================================
# TEST 1: Reproduce Gemini's exact Goldbach band analysis
# ============================================================
print("=" * 70)
print("TEST 1: Reproduce Gemini's Goldbach band correlation")
print("=" * 70)

# Empirical Goldbach counts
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

# Gemini's thermal weight function (EXACT copy)
def gemini_thermal_weight(target_2n, modulus=30):
    temperature = np.log(target_2n)
    cols = [1, 7, 11, 13, 17, 19, 23, 29]
    target_mod = target_2n % modulus

    Z = sum(np.exp(-((j - i) % modulus if j != i else modulus) / temperature)
            for i in cols for j in cols)

    collision_weight = 0
    for a in cols:
        for b in cols:
            if (a + b) % modulus == target_mod:
                energy_a = ((a - 1) % modulus if a != 1 else modulus)
                energy_b = ((b - a) % modulus if b != a else modulus)
                weight = np.exp(-(energy_a + energy_b) / temperature) / Z
                collision_weight += weight

    return collision_weight

weights_gemini = [gemini_thermal_weight(e) for e in evens]

# Group by mod 30
mod30_empirical = {}
mod30_gemini = {}
for i, e in enumerate(evens):
    m = e % 30
    mod30_empirical.setdefault(m, []).append(empirical_g[i])
    mod30_gemini.setdefault(m, []).append(weights_gemini[i])

band_emp = {m: np.mean(v) for m, v in mod30_empirical.items()}
band_gem = {m: np.mean(v) for m, v in mod30_gemini.items()}

# Only use mod values that appear (even numbers mod 30)
common_mods = sorted(set(band_emp.keys()) & set(band_gem.keys()))
emp_arr = np.array([band_emp[m] for m in common_mods])
gem_arr = np.array([band_gem[m] for m in common_mods])

corr_gemini, p_gemini = pearsonr(emp_arr, gem_arr)
print(f"Gemini claimed r = 0.8383")
print(f"Reproduced   r = {corr_gemini:.4f}")
print(f"Match: {'YES' if abs(corr_gemini - 0.8383) < 0.01 else 'NO'}")
print()

# Print the band table
print(f"{'mod30':>6} | {'Empirical':>12} | {'Gemini Weight':>14}")
print("-" * 38)
for m in sorted(common_mods, key=lambda x: -band_emp[x]):
    print(f"{m:6d} | {band_emp[m]:12.2f} | {band_gem[m]:14.6f}")

# ============================================================
# TEST 2: Chirality correction
# ============================================================
print()
print("=" * 70)
print("TEST 2: Reproduce chirality correction (claimed 0.8383 -> 0.8914)")
print("=" * 70)

def gemini_chiral_weight(target_2n, modulus=30):
    temperature = np.log(target_2n)
    target_mod = target_2n % modulus
    cols = [1, 7, 11, 13, 17, 19, 23, 29]
    chirality = {1: 0, 7: 1, 11: 1, 13: 0, 17: 0, 19: -1, 23: -1, 29: 0}
    epsilon = 1.0 / (temperature ** 1.6)

    Z = sum(np.exp(-((j - i) % modulus if j != i else modulus) / temperature)
            for i in cols for j in cols)

    base_weight = 0
    chiral_weight = 0

    for a in cols:
        for b in cols:
            if (a + b) % modulus == target_mod:
                energy_a = ((a - 1) % modulus if a != 1 else modulus)
                energy_b = ((b - a) % modulus if b != a else modulus)
                prob = np.exp(-(energy_a + energy_b) / temperature) / Z
                base_weight += prob
                bias_a = 1 + (epsilon * chirality[a])
                bias_b = 1 + (epsilon * chirality[b])
                chiral_weight += prob * (bias_a * bias_b)

    return base_weight, chiral_weight

dual_weights = [gemini_chiral_weight(e) for e in evens]
base_w = [w[0] for w in dual_weights]
chiral_w = [w[1] for w in dual_weights]

mod30_base = {}
mod30_chiral = {}
for i, e in enumerate(evens):
    m = e % 30
    mod30_base.setdefault(m, []).append(base_w[i])
    mod30_chiral.setdefault(m, []).append(chiral_w[i])

band_base = {m: np.mean(v) for m, v in mod30_base.items()}
band_chiral = {m: np.mean(v) for m, v in mod30_chiral.items()}

base_arr = np.array([band_base[m] for m in common_mods])
chiral_arr = np.array([band_chiral[m] for m in common_mods])

corr_base, _ = pearsonr(emp_arr, base_arr)
corr_chiral, _ = pearsonr(emp_arr, chiral_arr)

print(f"Gemini claimed base r   = 0.8383, chiral r   = 0.8914")
print(f"Reproduced   base r   = {corr_base:.4f}, chiral r   = {corr_chiral:.4f}")
print(f"Improvement: {corr_chiral - corr_base:+.4f}")

# Lower band analysis
sorted_mods = sorted(common_mods, key=lambda x: band_emp[x])
lower_mods = sorted_mods[:8]

lower_emp = np.array([band_emp[m] for m in lower_mods])
lower_base = np.array([band_base[m] for m in lower_mods])
lower_chiral = np.array([band_chiral[m] for m in lower_mods])

corr_base_low, _ = pearsonr(lower_emp, lower_base)
corr_chiral_low, _ = pearsonr(lower_emp, lower_chiral)

print(f"\nLower band (bottom 8):")
print(f"Gemini claimed base r = 0.3105, chiral r = 0.7422")
print(f"Reproduced   base r = {corr_base_low:.4f}, chiral r = {corr_chiral_low:.4f}")

# ============================================================
# TEST 3: "Primes ending in 9" claim
# ============================================================
print()
print("=" * 70)
print("TEST 3: 'Most common p1 elements end in 9' claim")
print("=" * 70)

# Generate semiprimes
semiprimes = set()
for i in range(len(primes)):
    for j in range(i, len(primes)):
        p = primes[i] * primes[j]
        if p >= LIMIT:
            break
        semiprimes.add(p)

valid_c = prime_set.union(semiprimes)

p1_freq = Counter()
for P in primes:
    if P <= 2:
        continue
    for p1 in primes:
        if p1 >= P - 1:
            break
        c = P - 1 - p1
        if c in valid_c:
            p1_freq[p1] += 1

top15 = p1_freq.most_common(15)
print(f"{'p1':>5} | {'Count':>7} | {'Last Digit':>10} | {'mod 10':>6}")
print("-" * 40)
ends_in_9 = 0
for p1, count in top15:
    last = p1 % 10
    print(f"{p1:5d} | {count:7d} | {last:10d} | {p1 % 10:6d}")
    if last == 9:
        ends_in_9 += 1

print(f"\nGemini claimed: 'Every single one ends in 9'")
print(f"Actual: {ends_in_9}/15 end in 9 ({ends_in_9/15*100:.0f}%)")

# What's the actual distribution of last digits in top 50?
top50 = p1_freq.most_common(50)
digit_counts = Counter(p1 % 10 for p1, _ in top50)
print(f"\nLast digit distribution in top 50 p1 primes: {dict(sorted(digit_counts.items()))}")

# ============================================================
# TEST 4: AUDIT the energy cost formulation
# ============================================================
print()
print("=" * 70)
print("TEST 4: Audit Gemini's energy cost formulation")
print("=" * 70)

print("""
Gemini's energy model:
  energy_a = (a - 1) % 30   [distance from column 1 to column a]
  energy_b = (b - a) % 30   [distance from column a to column b]
  weight = exp(-(energy_a + energy_b) / ln(2n)) / Z

PROBLEM: This is NOT the paper's transition matrix.

The paper models T(a -> b) for CONSECUTIVE PRIMES p_n, p_{n+1}.
  T(a -> b) = exp(-d(a,b) / ln(N)) / Z_row

Gemini is modeling something different:
  - energy_a: "cost" to reach column a from column 1 (arbitrary origin!)
  - energy_b: "cost" to then reach column b from a
  - This is a JOINT probability of a PATH (1 -> a -> b), not a
    thermodynamic weight for the pair (a, b) summing to 2n.

The paper's T(a->b) describes how p_{n+1} follows p_n.
Goldbach asks: given an ARBITRARY prime p1, what's the probability
that 2n - p1 is also prime? These are DIFFERENT questions.

A prime's column occupancy is ~uniform (Dirichlet), not governed by
transition from column 1. The forward distance d(a,b) from the
transition matrix is about CONSECUTIVE prime gaps, not general sums.
""")

# ============================================================
# TEST 5: PROPER Goldbach model from the paper's actual math
# ============================================================
print()
print("=" * 70)
print("TEST 5: PROPER Boltzmann-Goldbach model")
print("=" * 70)

print("""
The correct application of the Boltzmann framework to Goldbach:

For 2n = p1 + p2, the number of representations depends on:
1. How many primes exist near 2n (density ~ 1/ln(2n))
2. The Hardy-Littlewood singular series S_2(2n), which depends on
   the PRIME factorization of 2n, specifically:
   
   G(2n) ~ C_twin * (2n / ln^2(2n)) * prod_{p|2n, p>2} (p-1)/(p-2)

This is the Hardy-Littlewood conjecture for Goldbach representations.
The product runs over ODD prime divisors of 2n.

The mod-30 band structure comes from this product:
- 2n ≡ 0 (mod 30) means 2n is divisible by 2,3,5
  -> product includes (3-1)/(3-2) * (5-1)/(5-2) = 2 * 4/3 = 8/3
- 2n ≡ 2 (mod 30) means 2n divisible by 2 only (in {2,3,5})
  -> product has no 3 or 5 terms from 2n itself

Let's compute the ACTUAL Hardy-Littlewood prediction.
""")

def hardy_littlewood_goldbach(target_2n):
    """
    Hardy-Littlewood estimate for Goldbach partition count.
    G(2n) ~ C2 * 2n/ln^2(2n) * prod_{p|2n, p odd prime} (p-1)/(p-2)
    
    C2 = prod_{p odd prime} (1 - 1/(p-1)^2) = twin prime constant ~ 0.6602
    """
    C2 = 0.6601618158  # twin prime constant
    
    n = target_2n
    ln_n = np.log(n)
    
    # Base estimate
    base = C2 * n / (ln_n ** 2)
    
    # Singular series: product over odd prime divisors of 2n
    # Factor 2n
    temp = n
    odd_prime_factors = []
    for p in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]:
        if p * p > temp:
            break
        if temp % p == 0:
            odd_prime_factors.append(p)
            while temp % p == 0:
                temp //= p
    if temp > 2:
        odd_prime_factors.append(temp)
    # Remove factor of 2
    while n % 2 == 0:
        n //= 2
    
    product = 1.0
    for p in odd_prime_factors:
        product *= (p - 1) / (p - 2)
    
    return base * product

# Compute HL prediction for each even number
hl_predictions = [hardy_littlewood_goldbach(e) for e in evens]

mod30_hl = {}
for i, e in enumerate(evens):
    m = e % 30
    mod30_hl.setdefault(m, []).append(hl_predictions[i])

band_hl = {m: np.mean(v) for m, v in mod30_hl.items()}
hl_arr = np.array([band_hl[m] for m in common_mods])

corr_hl, _ = pearsonr(emp_arr, hl_arr)
print(f"Hardy-Littlewood prediction correlation with empirical bands: r = {corr_hl:.4f}")
print(f"Gemini's Boltzmann model correlation:                         r = {corr_gemini:.4f}")
print(f"Winner: {'Hardy-Littlewood' if corr_hl > corr_gemini else 'Gemini Boltzmann'}")

print(f"\n{'mod30':>6} | {'Empirical':>10} | {'Gemini':>12} | {'H-L':>12}")
print("-" * 48)
for m in sorted(common_mods, key=lambda x: -band_emp[x]):
    print(f"{m:6d} | {band_emp[m]:10.2f} | {band_gem[m]:12.6f} | {band_hl[m]:12.2f}")

# ============================================================
# TEST 6: What actually drives the Goldbach mod-30 bands?
# ============================================================
print()
print("=" * 70)
print("TEST 6: What ACTUALLY drives Goldbach band structure?")
print("=" * 70)

print("""
The Goldbach band structure mod 30 is driven by elementary number theory:

For 2n = p1 + p2, both p1 and p2 must be prime. Primes > 5 are coprime
to 30, living in columns {1,7,11,13,17,19,23,29}.

For a given target 2n mod 30, count how many (a,b) pairs from the
admissible columns satisfy (a+b) ≡ 2n (mod 30):
""")

cols = [1, 7, 11, 13, 17, 19, 23, 29]
pair_counts = {}
for target_mod in range(0, 30, 2):
    count = 0
    for a in cols:
        for b in cols:
            if (a + b) % 30 == target_mod:
                count += 1
    pair_counts[target_mod] = count

# Only keep mods that appear in our even numbers
print(f"{'2n mod 30':>10} | {'Admissible pairs':>16} | {'Empirical avg':>13}")
print("-" * 48)
for m in sorted(common_mods, key=lambda x: -band_emp[x]):
    pc = pair_counts.get(m, 0)
    print(f"{m:10d} | {pc:16d} | {band_emp[m]:13.2f}")

# Correlation between simple pair count and empirical density
pair_arr = np.array([pair_counts.get(m, 0) for m in common_mods])
corr_pairs, _ = pearsonr(emp_arr, pair_arr)
print(f"\nCorrelation (admissible pair count vs empirical): r = {corr_pairs:.4f}")
print(f"Correlation (Gemini Boltzmann vs empirical):       r = {corr_gemini:.4f}")
print(f"Correlation (Hardy-Littlewood vs empirical):       r = {corr_hl:.4f}")

# Also include the singular series factor
print()
print("Adding Hardy-Littlewood singular series correction to pair counts:")
# For each mod class, the average singular series correction differs
# because numbers ≡ 0 (mod 3) get a factor of (3-1)/(3-2) = 2
# numbers ≡ 0 (mod 5) get a factor of (5-1)/(5-2) = 4/3

# Simple model: pair_count * average_singular_series_for_that_mod_class
avg_singular = {}
for m in common_mods:
    ss_vals = []
    for e in evens:
        if e % 30 == m:
            # Quick singular series
            temp = e
            product = 1.0
            for p in [3, 5, 7, 11, 13]:
                if temp % p == 0:
                    product *= (p - 1) / (p - 2)
            ss_vals.append(product)
    avg_singular[m] = np.mean(ss_vals)

corrected_arr = pair_arr * np.array([avg_singular[m] for m in common_mods])
corr_corrected, _ = pearsonr(emp_arr, corrected_arr)
print(f"Correlation (pair_count * singular_series vs empirical): r = {corr_corrected:.4f}")

# ============================================================
# TEST 7: Random baseline comparison
# ============================================================
print()
print("=" * 70)
print("TEST 7: How hard is this prediction task?")
print("=" * 70)

# Shuffle test: how much correlation do you get from random assignments?
rng = np.random.default_rng(42)
random_corrs = []
for _ in range(10000):
    shuffled = rng.permutation(emp_arr)
    r, _ = pearsonr(shuffled, gem_arr)
    random_corrs.append(r)

print(f"Random baseline: mean |r| = {np.mean(np.abs(random_corrs)):.4f}")
print(f"                  95th %ile = {np.percentile(np.abs(random_corrs), 95):.4f}")
print(f"Gemini's r = {corr_gemini:.4f}")
print(f"H-L's r    = {corr_hl:.4f}")
print(f"Pair count r = {corr_pairs:.4f}")
print(f"Pair*SS r  = {corr_corrected:.4f}")

# How many mod-30 classes are there for even numbers?
print(f"\nNumber of distinct mod-30 classes for even numbers: {len(common_mods)}")
print(f"(With only {len(common_mods)} data points, high correlations are easy to get by chance)")

# ============================================================
# FINAL SUMMARY
# ============================================================
print()
print("=" * 70)
print("FINAL AUDIT SUMMARY")
print("=" * 70)
