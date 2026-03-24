"""
RABBIT 1: Does the "zero-waste" column recurse through higher moduli?
=====================================================================

At mod 30, column 29 was perfect: all 8 c residues are coprime to 30.
Gemini claims this fractal-recurses: at mod 210, column 29 bifurcates 
into 7 children, and only one is the new "perfect shield."

Test: compute coprimality profiles at mod 210 and mod 2310.

Also test Gemini's specific claim: that the ~0.26 spread in hit rates 
comes from 1/7 + 1/11 ≈ 0.23.
"""

import numpy as np
from math import gcd
from collections import Counter

# ============================================================
# PART 1: Mod 210 = 2*3*5*7, phi(210) = 48
# ============================================================
print("=" * 70)
print("PART 1: Coprimality of c residues at mod 210")
print("=" * 70)

def admissible_columns(m):
    return sorted([r for r in range(1, m) if gcd(r, m) == 1])

cols_30 = admissible_columns(30)
cols_210 = admissible_columns(210)
print(f"Admissible columns mod 30:  {len(cols_30)} columns")
print(f"Admissible columns mod 210: {len(cols_210)} columns")

def analyze_column(p1_col, modulus, cols):
    """For a given p1 column, compute c = P - 1 - p1 mod m for all P columns.
    Return how many c values are coprime to m."""
    c_residues = []
    for P_col in cols:
        c = (P_col - 1 - p1_col) % modulus
        c_residues.append(c)
    
    coprime = sum(1 for c in c_residues if gcd(c, modulus) == 1 or c == 0)
    # c=0 technically means P-1 = p1, which requires gap = 1 (impossible for primes > 2)
    # So c=0 is actually a wasted slot
    coprime_nonzero = sum(1 for c in c_residues if c != 0 and gcd(c, modulus) == 1)
    has_zero = sum(1 for c in c_residues if c == 0)
    
    return c_residues, coprime_nonzero, has_zero

# Analyze all columns at mod 210
print(f"\nTop 10 'shield' columns at mod 210 (by coprime-to-210 c values):")
print(f"{'col':>5} | {'col%30':>6} | {'coprime c':>9}/{len(cols_210)} | {'c≡0':>4} | {'div7':>4} | {'div11':>5} | {'div13':>5}")
print("-" * 65)

results_210 = []
for p1_col in cols_210:
    c_res, coprime, zeros = analyze_column(p1_col, 210, cols_210)
    div7 = sum(1 for c in c_res if c != 0 and c % 7 == 0)
    div11 = sum(1 for c in c_res if c != 0 and c % 11 == 0)
    div13 = sum(1 for c in c_res if c != 0 and c % 13 == 0)
    results_210.append((p1_col, coprime, zeros, div7, div11, div13))

results_210.sort(key=lambda x: -x[1])

for col, coprime, zeros, d7, d11, d13 in results_210[:10]:
    print(f"{col:5d} | {col%30:6d} | {coprime:9d}/{len(cols_210)} | {zeros:4d} | {d7:4d} | {d11:5d} | {d13:5d}")

# Show bottom 5 too
print("...")
for col, coprime, zeros, d7, d11, d13 in results_210[-5:]:
    print(f"{col:5d} | {col%30:6d} | {coprime:9d}/{len(cols_210)} | {zeros:4d} | {d7:4d} | {d11:5d} | {d13:5d}")

# What's the max coprime count?
max_coprime = results_210[0][1]
perfect_cols = [r[0] for r in results_210 if r[1] == max_coprime]
print(f"\nMax coprime-to-210 c values: {max_coprime}/{len(cols_210)}")
print(f"Columns achieving max: {perfect_cols}")
print(f"These columns mod 30: {[c % 30 for c in perfect_cols]}")

# ============================================================
# PART 2: Does column 29 mod 30 bifurcate?
# ============================================================
print()
print("=" * 70)
print("PART 2: Column 29 mod 30 → children at mod 210")
print("=" * 70)

children_of_29 = [c for c in cols_210 if c % 30 == 29]
print(f"Columns ≡ 29 (mod 30) at mod 210: {children_of_29}")

print(f"\n{'col':>5} | {'coprime c':>9}/{len(cols_210)} | {'div7':>4} | {'div11':>5} | {'div13':>5}")
print("-" * 45)
for col in children_of_29:
    for c, coprime, zeros, d7, d11, d13 in results_210:
        if c == col:
            print(f"{col:5d} | {coprime:9d}/{len(cols_210)} | {d7:4d} | {d11:5d} | {d13:5d}")

# ============================================================
# PART 3: Test Gemini's 1/7 + 1/11 ≈ 0.23 claim
# ============================================================
print()
print("=" * 70)
print("PART 3: Does the 0.26 spread come from 7 and 11?")
print("=" * 70)

# At mod 30, within each digit group, the spread is ~0.26.
# Gemini claims this is the "shadow of 7 and 11": 1/7 + 1/11 ≈ 0.234
#
# But let's check: the spread is between columns with different
# coprime-to-30 profiles. The ACTUAL mechanism is:
# Column 29: 8/8 coprime to 30, 0 divisible by 3, 0 by 5
# Column 19: 4/8 coprime to 30, 4 divisible by 3, 0 by 5
# 
# The spread is 0.8682 - 0.5882 = 0.28
# But 4/8 of column 19's c values hit multiples of 3.
# Multiples of 3 that are > 3 can still be semiprimes (e.g., 3*p).
# So we need to compute: what fraction of c values divisible by 3
# are still valid (prime or semiprime)?

print("The spread is already explained by the coprime-to-30 profile:")
print()
print("Within digit 9:")
print("  col 29: 8/8 c coprime to 30 | hit rate 0.8682")
print("  col 19: 4/8 c coprime to 30 | hit rate 0.5882")
print("  Spread: 0.2800")
print()
print("Within digit 1:") 
print("  col 11: 6/8 c coprime to 30 | hit rate 0.7497")
print("  col  1: 3/8 c coprime to 30 | hit rate 0.4903")
print("  Spread: 0.2595")
print()

# The actual question: is the spread WITHIN coprime-to-30 c values
# further subdivided by 7 and 11?
# If Gemini is right, then at mod 210 we should see further splitting.

# Let's compute mod-210 hit rates empirically
print("Computing empirical hit rates at mod 210...")

LIMIT = 50000
sieve = [True] * LIMIT
sieve[0] = sieve[1] = False
for x in range(2, int(LIMIT**0.5) + 1):
    if sieve[x]:
        for i in range(x*x, LIMIT, x):
            sieve[i] = False
primes = [i for i in range(2, LIMIT) if sieve[i]]
prime_set = set(primes)

semiprimes = set()
for i in range(len(primes)):
    for j in range(i, len(primes)):
        p = primes[i] * primes[j]
        if p >= LIMIT:
            break
        semiprimes.add(p)
valid_c = prime_set.union(semiprimes)

col210_successes = Counter()
col210_attempts = Counter()

for P in primes:
    if P <= 7:
        continue
    for p1 in primes:
        if p1 >= P - 1:
            break
        if p1 <= 7:
            continue
        col = p1 % 210
        col210_attempts[col] += 1
        c = P - 1 - p1
        if c > 0 and c in valid_c:
            col210_successes[col] += 1

# Show children of column 29 (mod 30) at mod 210
print(f"\n{'col mod 210':>12} | {'col%30':>6} | {'Hit Rate':>10} | {'coprime c / 48':>14}")
print("-" * 55)
for col in sorted(children_of_29):
    if col210_attempts[col] > 0:
        rate = col210_successes[col] / col210_attempts[col]
        # Find coprime count from our analysis
        for c_data in results_210:
            if c_data[0] == col:
                coprime = c_data[1]
                break
        print(f"{col:12d} | {col%30:6d} | {rate:10.4f} | {coprime:14d}")

# Compare to children of column 19
children_of_19 = [c for c in cols_210 if c % 30 == 19]
print(f"\nChildren of col 19 (mod 30):")
for col in sorted(children_of_19):
    if col210_attempts[col] > 0:
        rate = col210_successes[col] / col210_attempts[col]
        for c_data in results_210:
            if c_data[0] == col:
                coprime = c_data[1]
                break
        print(f"{col:12d} | {col%30:6d} | {rate:10.4f} | {coprime:14d}")

# ============================================================
# PART 4: Is there a "perfect" column at mod 210?
# ============================================================
print()
print("=" * 70)
print("PART 4: The fractal question — does a 'perfect' column exist?")
print("=" * 70)

# At mod 30: column 29 achieves 8/8 coprime (100%)
# At mod 210: what's the best fraction?
best_frac_30 = 8 / 8
best_frac_210 = max_coprime / len(cols_210)
print(f"Best coprime fraction at mod 30:  {8}/{8} = {best_frac_30:.4f}")
print(f"Best coprime fraction at mod 210: {max_coprime}/{len(cols_210)} = {best_frac_210:.4f}")

# Check mod 2310 = 2*3*5*7*11
cols_2310 = admissible_columns(2310)
print(f"\nAdmissible columns mod 2310: {len(cols_2310)} columns")

# This is a bigger computation. Let's check just the top candidates.
# The "perfect" column at mod 30 was 29. At mod 210, what are the winners?
# At mod 2310, check children of the mod-210 winners.
print(f"\nAnalyzing best columns from mod 210 → mod 2310...")

best_210_cols = [r[0] for r in results_210[:5]]  # top 5 from mod 210
best_at_2310 = []

for parent in best_210_cols:
    children = [c for c in cols_2310 if c % 210 == parent]
    best_child = None
    best_child_coprime = -1
    for child in children:
        c_res = []
        for P_col in cols_2310:
            c = (P_col - 1 - child) % 2310
            c_res.append(c)
        coprime = sum(1 for c in c_res if c != 0 and gcd(c, 2310) == 1)
        if coprime > best_child_coprime:
            best_child_coprime = coprime
            best_child = child
    best_at_2310.append((parent, best_child, best_child_coprime, len(cols_2310)))
    print(f"  mod 210 col {parent:3d} → best child at 2310: col {best_child:4d}, "
          f"coprime: {best_child_coprime}/{len(cols_2310)} = {best_child_coprime/len(cols_2310):.4f}")

# Overall best at 2310
print(f"\nScanning ALL {len(cols_2310)} columns at mod 2310 for maximum coprimality...")
max_coprime_2310 = 0
best_col_2310 = None
for p1_col in cols_2310:
    coprime = 0
    for P_col in cols_2310:
        c = (P_col - 1 - p1_col) % 2310
        if c != 0 and gcd(c, 2310) == 1:
            coprime += 1
    if coprime > max_coprime_2310:
        max_coprime_2310 = coprime
        best_col_2310 = p1_col

best_frac_2310 = max_coprime_2310 / len(cols_2310)
print(f"Best coprime fraction at mod 2310: {max_coprime_2310}/{len(cols_2310)} = {best_frac_2310:.4f}")
print(f"Best column: {best_col_2310} (mod 30 = {best_col_2310 % 30}, mod 210 = {best_col_2310 % 210})")

# ============================================================
# PART 5: The fractal trajectory
# ============================================================
print()
print("=" * 70)
print("PART 5: Fractal trajectory of the zero-waste column")
print("=" * 70)

print(f"{'Modulus':>8} | {'phi(m)':>7} | {'Best coprime':>12} | {'Fraction':>10} | {'Best col':>8} | {'col%30':>6}")
print("-" * 65)
print(f"{'30':>8} | {len(cols_30):>7} | {8:>12} | {8/len(cols_30):>10.4f} | {29:>8} | {29:>6}")
print(f"{'210':>8} | {len(cols_210):>7} | {max_coprime:>12} | {max_coprime/len(cols_210):>10.4f} | {perfect_cols[0]:>8} | {perfect_cols[0]%30:>6}")
print(f"{'2310':>8} | {len(cols_2310):>7} | {max_coprime_2310:>12} | {max_coprime_2310/len(cols_2310):>10.4f} | {best_col_2310:>8} | {best_col_2310%30:>6}")

# Theoretical limit: for random coprimality, what fraction of residues
# mod m are coprime to m? Answer: phi(m)/m
for m, name in [(30, "30"), (210, "210"), (2310, "2310")]:
    print(f"\n  phi({name})/m = {len(admissible_columns(m))}/{m} = {len(admissible_columns(m))/m:.4f}")
    # The "perfect" fraction should approach phi(m)/m if the column
    # distributes c values uniformly among ALL residues coprime to m.
    # But c values are constrained to (P-1-p1) mod m, so they hit
    # exactly phi(m) distinct values (one per P column).
