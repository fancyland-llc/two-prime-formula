"""
LOOKING AT 90 DEGREES: What's actually in the hit rate data?
=============================================================

The hit rates BY COLUMN have structure beyond coprime counting.
Let's decompose exactly what's happening.

The hit rate = P(c is prime or semiprime | c ≡ r mod m)

For the PERFECT shield (col p#-1), every c is coprime to p#.
The FAILURE rate (1 - hit rate) = density of numbers with Ω(n) ≥ 3
among numbers coprime to p#.

Question 1: Can we PREDICT the hit rate at mod 2310 from mod 30 and 210 data?
Question 2: Is there structure in the Goldbach pair distribution that 
            the Boltzmann transition matrix correctly predicts, but through
            a DIFFERENT mechanism than what Gemini proposed?
"""

import numpy as np
from math import gcd, log
from collections import Counter
from scipy.stats import pearsonr

# ============================================================
# SIEVE + FACTOR COUNT
# ============================================================
LIMIT = 200000  # bigger range for better statistics

sieve = [True] * LIMIT
sieve[0] = sieve[1] = False
for x in range(2, int(LIMIT**0.5) + 1):
    if sieve[x]:
        for i in range(x*x, LIMIT, x):
            sieve[i] = False
primes = [i for i in range(2, LIMIT) if sieve[i]]
prime_set = set(primes)

# Count prime factors with multiplicity (Ω function)
omega = [0] * LIMIT
for p in primes:
    for i in range(p, LIMIT, p):
        k = i
        while k % p == 0:
            omega[i] += 1
            k //= p

# ============================================================
# PART 1: Decompose hit rate by Ω(c)
# ============================================================
print("=" * 70)
print("PART 1: What IS the failure rate? Decompose by Ω(c)")
print("=" * 70)

# For perfect shield col at mod 30 (col 29):
# c = P - 1 - p1, and c ≡ P (mod 30), so c is coprime to 30.
# Among coprime-to-30 numbers, what fraction has Ω = 1, 2, ≥3?

# Sample: count Ω distribution for numbers coprime to 30 in range [100, LIMIT]
omega_dist_30 = Counter()
omega_dist_210 = Counter()
total_30 = 0
total_210 = 0

for n in range(100, LIMIT):
    if gcd(n, 30) == 1:
        omega_dist_30[omega[n]] += 1
        total_30 += 1
    if gcd(n, 210) == 1:
        omega_dist_210[omega[n]] += 1
        total_210 += 1

print("\nΩ distribution among numbers coprime to 30 (range 100-200000):")
for k in sorted(omega_dist_30.keys()):
    frac = omega_dist_30[k] / total_30
    print(f"  Ω = {k}: {omega_dist_30[k]:>7d} ({frac:.4f})")

prime_or_semi_30 = (omega_dist_30[1] + omega_dist_30[2]) / total_30
print(f"  P(prime or semiprime | coprime to 30) = {prime_or_semi_30:.4f}")
print(f"  Empirical hit rate at col 29 (mod 30) = 0.8682")
print(f"  Match: {'CLOSE' if abs(prime_or_semi_30 - 0.8682) < 0.02 else 'MISMATCH'}")

print(f"\nΩ distribution among numbers coprime to 210 (range 100-200000):")
for k in sorted(omega_dist_210.keys()):
    frac = omega_dist_210[k] / total_210
    print(f"  Ω = {k}: {omega_dist_210[k]:>7d} ({frac:.4f})")

prime_or_semi_210 = (omega_dist_210[1] + omega_dist_210[2]) / total_210
print(f"  P(prime or semiprime | coprime to 210) = {prime_or_semi_210:.4f}")
print(f"  Empirical hit rate at col 209 (mod 210)= 0.9250")
print(f"  Match: {'CLOSE' if abs(prime_or_semi_210 - 0.9250) < 0.02 else 'MISMATCH'}")

# PREDICT mod 2310
omega_dist_2310 = Counter()
total_2310 = 0
for n in range(100, LIMIT):
    if gcd(n, 2310) == 1:
        omega_dist_2310[omega[n]] += 1
        total_2310 += 1

prime_or_semi_2310 = (omega_dist_2310[1] + omega_dist_2310[2]) / total_2310
print(f"\nΩ distribution among numbers coprime to 2310 (range 100-200000):")
for k in sorted(omega_dist_2310.keys()):
    frac = omega_dist_2310[k] / total_2310
    print(f"  Ω = {k}: {omega_dist_2310[k]:>7d} ({frac:.4f})")
print(f"  P(prime or semiprime | coprime to 2310) = {prime_or_semi_2310:.4f}")
print(f"  PREDICTION: hit rate at col 2309 (mod 2310) ≈ {prime_or_semi_2310:.4f}")

# ============================================================
# PART 2: The failure rate trajectory — does it have a formula?
# ============================================================
print()
print("=" * 70)
print("PART 2: Failure rate 1 - h(p#) across primorials")
print("=" * 70)

# The failure rate = P(Ω ≥ 3 | coprime to p#)
# For coprime-to-p# numbers, ALL prime factors are > p.
# A number with Ω ≥ 3 must be at least (p+1)^3 ≈ p^3.
# So for small numbers, Ω ≥ 3 is very rare among coprime-to-p# numbers.

# Theoretical: among all integers near N, P(Ω ≥ 3) is well-studied.
# Among coprime-to-p# integers, every prime factor exceeds p.
# The density of 3-almost-primes with ALL factors > p near N is:
#   ~ (ln(ln N / ln p))^2 / (2 * ln N) * correction

failure_30 = 1 - prime_or_semi_30
failure_210 = 1 - prime_or_semi_210
failure_2310 = 1 - prime_or_semi_2310

print(f"Primorial |  p  | 1 - hit rate | Ω≥3 density")
print("-" * 52)
print(f"   30     |  5  | {failure_30:.6f}     | {failure_30:.6f}")
print(f"  210     |  7  | {failure_210:.6f}     | {failure_210:.6f}")
print(f" 2310     | 11  | {failure_2310:.6f}     | {failure_2310:.6f}")

# What's the ratio?
print(f"\nFailure rate ratios:")
print(f"  f(210)/f(30) = {failure_210/failure_30:.4f}")
print(f"  f(2310)/f(210) = {failure_2310/failure_210:.4f}")

# ============================================================
# PART 3: The REAL question — is there a Hardy-Littlewood-style 
# correction to the hit rate that depends on the COLUMN, not just
# the coprime count?
# ============================================================
print()
print("=" * 70)
print("PART 3: Column-specific hit rate vs coprime-count prediction")
print("=" * 70)

# Hypothesis: hit rate = f(coprime_fraction) + column_correction
# The coprime fraction alone gives 4 tiers. Within each tier,
# are there column-specific effects?

# Re-run with bigger limit for better stats
col_successes = Counter()
col_attempts = Counter()

semiprimes = set()
for i in range(len(primes)):
    if primes[i] > int(LIMIT**0.5) + 1:
        break
    for j in range(i, len(primes)):
        p = primes[i] * primes[j]
        if p >= LIMIT:
            break
        semiprimes.add(p)
valid_c = prime_set.union(semiprimes)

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

cols = [1, 7, 11, 13, 17, 19, 23, 29]

# The coprime fractions
coprime_count = {
    1: 3, 7: 3, 11: 6, 13: 3, 17: 6, 19: 4, 23: 6, 29: 8
}

print(f"{'col':>4} | {'coprime/8':>9} | {'hit rate':>10} | {'predicted*':>10} | {'residual':>10}")
print("-" * 55)

# Naive prediction: hit rate = a * coprime_frac + b
# Fit a line
x_data = np.array([coprime_count[c]/8 for c in cols])
y_data = np.array([col_successes[c]/col_attempts[c] for c in cols])

# Linear fit
A = np.vstack([x_data, np.ones(len(x_data))]).T
slope, intercept = np.linalg.lstsq(A, y_data, rcond=None)[0]

for c in cols:
    rate = col_successes[c] / col_attempts[c]
    frac = coprime_count[c] / 8
    pred = slope * frac + intercept
    resid = rate - pred
    print(f"{c:4d} | {frac:9.3f} | {rate:10.4f} | {pred:10.4f} | {resid:+10.4f}")

print(f"\nLinear model: hit_rate = {slope:.4f} * coprime_frac + {intercept:.4f}")
print(f"R² of linear model: ", end="")
ss_res = np.sum((y_data - (slope * x_data + intercept))**2)
ss_tot = np.sum((y_data - np.mean(y_data))**2)
r2 = 1 - ss_res / ss_tot
print(f"{r2:.6f}")

# Are the residuals random, or do they have structure?
residuals = y_data - (slope * x_data + intercept)
print(f"\nResiduals by column: {dict(zip(cols, [f'{r:+.4f}' for r in residuals]))}")

# ============================================================
# PART 4: The Goldbach pair COLUMN distribution
# ============================================================
print()
print("=" * 70)
print("PART 4: Among Goldbach pairs 2n=p+q, what's the column distribution?")
print("=" * 70)

# For each even number, find all Goldbach pairs and record columns
pair_col_counts = Counter()
total_pairs = 0

evens = list(range(100, min(LIMIT, 50000), 2))
for e in evens:
    for p in primes:
        if p > e // 2:
            break
        q = e - p
        if q in prime_set and q >= p:
            a = p % 30
            b = q % 30
            pair_col_counts[(a, b)] += 1
            if a != b:
                pair_col_counts[(b, a)] += 1
            total_pairs += 1

# What column pairs appear most?
print(f"Total Goldbach pairs found: {total_pairs}")
print(f"\nTop 15 column pairs (a, b) with a+b ≡ target mod 30:")
for (a, b), count in pair_col_counts.most_common(15):
    print(f"  ({a:2d}, {b:2d}): sum ≡ {(a+b)%30:2d} (mod 30), count = {count:6d}, "
          f"fraction = {count/total_pairs:.4f}")

# Is the distribution uniform across admissible pairs?
# For a given target mod, all valid (a,b) pairs should be equally likely
# if primes are uniform across columns (Dirichlet).
print(f"\nFor targets ≡ 0 (mod 30), valid column pairs:")
target_0_pairs = [(a, b) for a in cols for b in cols if (a+b) % 30 == 0]
print(f"  {target_0_pairs}")
counts_0 = [pair_col_counts.get((a,b), 0) for a, b in target_0_pairs]
print(f"  Counts: {counts_0}")
print(f"  CV (coefficient of variation): {np.std(counts_0)/np.mean(counts_0):.4f}")
print(f"  If uniform: CV should be ~0 for large N")

# ============================================================
# PART 5: Does the column distribution have a Boltzmann component?
# ============================================================
print()
print("=" * 70)
print("PART 5: Is there a transition-matrix signal in Goldbach pairs?")
print("=" * 70)

# Key insight: for Goldbach pairs 2n = p + q where p and q happen
# to be CLOSE (both near n), the gap q - p is small and is governed
# by the consecutive-prime transition matrix.
# 
# For pairs where p and q are FAR apart, they're independent draws
# and the transition matrix is irrelevant.
#
# Test: Split Goldbach pairs into "close" (|p-n| < sqrt(n)) and 
# "far" (|p-n| > sqrt(n)). Check if close pairs have a different
# column structure than far pairs.

close_col_counts = Counter()
far_col_counts = Counter()
total_close = 0
total_far = 0

for e in evens:
    n = e // 2
    threshold = int(n**0.5)
    for p in primes:
        if p > e // 2:
            break
        q = e - p
        if q in prime_set and q >= p:
            a = p % 30
            b = q % 30
            if abs(p - n) < threshold:
                close_col_counts[(a, b)] += 1
                total_close += 1
            else:
                far_col_counts[(a, b)] += 1
                total_far += 1

print(f"Close pairs (|p-n| < sqrt(n)): {total_close}")
print(f"Far pairs   (|p-n| > sqrt(n)): {total_far}")

# For close pairs, the gap q - p = 2(n - p) < 2*sqrt(n)
# These ARE governed by consecutive-prime dynamics if 
# there are few primes between p and q.

# Compare column distributions
if total_close > 0 and total_far > 0:
    # Build vectors over all column pairs for correlation
    all_pairs = [(a, b) for a in cols for b in cols]
    close_vec = np.array([close_col_counts.get(p, 0) / total_close for p in all_pairs])
    far_vec = np.array([far_col_counts.get(p, 0) / total_far for p in all_pairs])
    
    # Are they different?
    diff = close_vec - far_vec
    nonzero_mask = (close_vec > 0) | (far_vec > 0)
    
    corr_cf, _ = pearsonr(close_vec[nonzero_mask], far_vec[nonzero_mask])
    print(f"\nCorrelation between close and far column distributions: r = {corr_cf:.4f}")
    print(f"Max absolute difference: {np.max(np.abs(diff)):.6f}")
    
    # Top 5 pairs that differ most
    pair_diffs = [(all_pairs[i], diff[i]) for i in range(len(all_pairs)) if nonzero_mask[i]]
    pair_diffs.sort(key=lambda x: -abs(x[1]))
    print(f"\nColumn pairs with largest close-vs-far difference:")
    for (a, b), d in pair_diffs[:10]:
        print(f"  ({a:2d}, {b:2d}): close={close_col_counts.get((a,b),0)/total_close:.5f}, "
              f"far={far_col_counts.get((a,b),0)/total_far:.5f}, diff={d:+.5f}")

# ============================================================
# PART 6: Gap distribution of Goldbach close pairs
# ============================================================
print()
print("=" * 70)
print("PART 6: Gap distribution of 'close' Goldbach pairs")
print("=" * 70)

# For close Goldbach pairs, q - p is small. 
# Is this gap distribution Boltzmann (exponential)?
close_gaps = []
for e in evens:
    n = e // 2
    threshold = int(n**0.5)
    for p in primes:
        if p > e // 2:
            break
        q = e - p
        if q in prime_set and q >= p:
            gap = q - p
            if abs(p - n) < threshold:
                close_gaps.append(gap)

close_gaps = np.array(close_gaps)
print(f"Close Goldbach gaps: {len(close_gaps)} pairs")
print(f"Mean gap: {np.mean(close_gaps):.2f}")
print(f"Median gap: {np.median(close_gaps):.2f}")

# Gap distribution
gap_counts = Counter(close_gaps)
gap_vals = sorted(gap_counts.keys())[:20]
print(f"\nGap distribution (top 20):")
print(f"{'gap':>5} | {'count':>6} | {'fraction':>10} | {'exp(-gap/T)':>12}")

# Temperature = ln(N) where N is typical scale
N_typical = np.mean(evens) / 2
T = np.log(N_typical)
Z_norm = sum(np.exp(-g/T) for g in gap_vals if g > 0)

for g in gap_vals:
    if g == 0:
        continue
    frac = gap_counts[g] / len(close_gaps)
    boltz = np.exp(-g/T) / Z_norm
    print(f"{g:5d} | {gap_counts[g]:6d} | {frac:10.4f} | {boltz:12.4f}")

# Correlation between empirical gap fractions and Boltzmann predictions
emp_fracs = [gap_counts[g] / len(close_gaps) for g in gap_vals if g > 0]
boltz_fracs = [np.exp(-g/T) / Z_norm for g in gap_vals if g > 0]
if len(emp_fracs) > 2:
    r_gaps, _ = pearsonr(emp_fracs, boltz_fracs)
    print(f"\nCorrelation between gap distribution and Boltzmann: r = {r_gaps:.4f}")

# But the gaps must be EVEN (since both p and q are odd for p,q > 2)
print(f"\nNote: All close gaps are even: {all(g % 2 == 0 for g in close_gaps if g > 0)}")
print(f"Gap = 0 means p = q (twin representation): {gap_counts.get(0, 0)} cases")

# ============================================================
# PART 7: The REAL test — are close Goldbach pairs consecutive primes?
# ============================================================
print()
print("=" * 70)
print("PART 7: Are close Goldbach pairs actually consecutive primes?")
print("=" * 70)

# If p and q = 2n-p are both prime and close together,
# how many primes lie BETWEEN them?
primes_between_counts = Counter()
sample_size = 0

for e in evens[:5000]:  # subset for speed
    n = e // 2
    threshold = int(n**0.5)
    for p in primes:
        if p > e // 2:
            break
        q = e - p
        if q in prime_set and q >= p and abs(p - n) < threshold:
            # Count primes strictly between p and q
            between = sum(1 for r in primes if p < r < q)
            primes_between_counts[between] += 1
            sample_size += 1

print(f"Sample: {sample_size} close Goldbach pairs")
print(f"\nPrimes between p and q:")
for k in sorted(primes_between_counts.keys())[:10]:
    frac = primes_between_counts[k] / sample_size
    print(f"  {k:3d} primes between: {primes_between_counts[k]:5d} ({frac:.4f})")

consecutive_frac = primes_between_counts.get(0, 0) / sample_size if sample_size > 0 else 0
print(f"\nFraction that are consecutive primes: {consecutive_frac:.4f}")
print(f"Fraction with ≤ 2 primes between: "
      f"{sum(primes_between_counts.get(k,0) for k in range(3)) / sample_size:.4f}")
