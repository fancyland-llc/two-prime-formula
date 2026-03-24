"""
THREE-WAY AUDIT: Testing claims from Me, Other Claude, and Gemini
================================================================

UNTESTED CLAIM 1 (Other Claude): The hit rate excess (0.9250 vs 0.8677)
  comes from P's primality biasing c toward prime residue classes.
  
UNTESTED CLAIM 2 (Other Claude): The stationary distribution of the 
  Boltzmann chain matches empirical prime density in residue classes.
  
UNTESTED CLAIM 3 (Other Claude): coprimality_fraction × S(gap)/S(avg) 
  unifies sieve shield + Hardy-Littlewood in a single predictor.

ALREADY ESTABLISHED (Me):
  - Boltzmann weight is independent of singular series (shadow test)
  - Product formula for consecutive Goldbach gaps (r = 0.991)
  - Within-tier degeneracy breaking at r = 0.93
"""

import numpy as np
from math import gcd, log, sqrt
from collections import Counter, defaultdict
from scipy.stats import pearsonr
from scipy.linalg import eig

# Setup
LIMIT = 300000
sieve = [True] * LIMIT
sieve[0] = sieve[1] = False
for x in range(2, int(LIMIT**0.5) + 1):
    if sieve[x]:
        for i in range(x*x, LIMIT, x):
            sieve[i] = False
primes = [i for i in range(2, LIMIT) if sieve[i]]
prime_set = set(primes)

cols = [1, 7, 11, 13, 17, 19, 23, 29]
col_to_idx = {c: i for i, c in enumerate(cols)}

# Omega function
omega = [0] * LIMIT
for p in primes:
    if p > LIMIT:
        break
    for i in range(p, LIMIT, p):
        k = i
        while k % p == 0:
            omega[i] += 1
            k //= p

# Semiprimes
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

# ============================================================
# TEST 1: WHERE DOES THE HIT RATE EXCESS COME FROM?
# ============================================================
print("=" * 70)
print("TEST 1: Hit rate excess — is it P's primality or something else?")
print("=" * 70)

# The hit rate was computed from: for all P prime, for all p1 prime < P,
# check if c = P - 1 - p1 is prime or semiprime.
# The "hit rate at col 209" means: among all (P, p1) where p1 ≡ 209 (mod 210),
# what fraction have c = prime or semiprime?
#
# Compare with: for a RANDOM number n ≡ r (mod 210) where r = P mod 210
# and n is in the same size range as c, what fraction are prime or semiprime?

# First: collect all c values that arise from the shield computation at mod 30
# (since we have good statistics there)
c_values_by_col = defaultdict(list)
for P in primes:
    if P < 100 or P > 100000:
        continue
    for p1 in primes:
        if p1 >= P - 1:
            break
        if p1 <= 5:
            continue
        col = p1 % 30
        c = P - 1 - p1
        if c > 1:
            c_values_by_col[col].append(c)

# Hit rate for col 29 (perfect shield at mod 30)
col29_c = c_values_by_col[29]
col29_hits = sum(1 for c in col29_c if c in valid_c)
col29_rate = col29_hits / len(col29_c)
print(f"\nCol 29 (mod 30): {len(col29_c)} cases, hit rate = {col29_rate:.4f}")

# Background rate: random numbers coprime to 30 in same size range
c_sizes = np.array(col29_c)
c_mean = np.mean(c_sizes)
c_median = np.median(c_sizes)
print(f"  c size range: mean={c_mean:.0f}, median={c_median:.0f}")

# Count prime-or-semiprime fraction among coprime-to-30 numbers in that range
bg_total = 0
bg_hits = 0
for n in range(max(int(c_median * 0.5), 100), min(int(c_median * 1.5), LIMIT)):
    if gcd(n, 30) == 1:
        bg_total += 1
        if n in valid_c:
            bg_hits += 1

bg_rate = bg_hits / bg_total if bg_total > 0 else 0
print(f"  Background (coprime to 30, same range): {bg_rate:.4f}")
print(f"  Excess: {col29_rate - bg_rate:+.4f}")

# KEY TEST: Is the excess because c has a SPECIFIC residue mod 30?
# c ≡ P (mod 30) for col 29. Since P is prime, P mod 30 ∈ {1,7,11,13,17,19,23,29}.
# So c's residue mod 30 depends on P's residue.
# For col p1≡29: c ≡ P - 30 ≡ P (mod 30).
# So c is restricted to the 8 admissible columns. This is the coprimality effect.
# But within those columns, is there additional bias?

# Check: distribution of c mod 30 for col-29 p1s
c_mod30_dist = Counter(c % 30 for c in col29_c)
print(f"\n  c mod 30 distribution (col 29 p1s):")
for col in cols:
    frac = c_mod30_dist[col] / len(col29_c)
    print(f"    c ≡ {col:2d}: {frac:.4f}")

# Is this uniform across the 8 columns?
fracs = [c_mod30_dist[col] / len(col29_c) for col in cols]
print(f"  CV of column fractions: {np.std(fracs)/np.mean(fracs):.4f}")
print(f"  Expected if uniform: 0.000")

# ============================================================
# The REAL test: compare hit rates for c values from the shield
# vs hit rates for random numbers in the SAME residue class
# ============================================================
print(f"\n--- Residue-matched comparison ---")
print(f"{'c_mod':>5} | {'shield_HR':>10} | {'random_HR':>10} | {'excess':>8}")
print("-" * 45)

for target_col in cols:
    # Shield: c values where c ≡ target_col (mod 30)
    shield_c = [c for c in col29_c if c % 30 == target_col]
    if len(shield_c) < 100:
        continue
    shield_hr = sum(1 for c in shield_c if c in valid_c) / len(shield_c)
    
    # Random: numbers ≡ target_col (mod 30) in same range
    random_c = [n for n in range(target_col, min(LIMIT, int(c_median * 2)), 30) if n > 1]
    if not random_c:
        continue
    random_hr = sum(1 for n in random_c if n in valid_c) / len(random_c)
    
    excess = shield_hr - random_hr
    print(f"{target_col:5d} | {shield_hr:10.4f} | {random_hr:10.4f} | {excess:+8.4f}")

# ============================================================
# TEST 2: STATIONARY DISTRIBUTION OF THE BOLTZMANN CHAIN
# ============================================================
print()
print("=" * 70)
print("TEST 2: Stationary distribution of the Boltzmann chain")
print("=" * 70)

# Build empirical transition matrix from actual consecutive primes
T_emp = np.zeros((8, 8))
for i in range(len(primes) - 1):
    p, q = primes[i], primes[i + 1]
    if p <= 5 or q <= 5:
        continue
    a, b = p % 30, q % 30
    if a in col_to_idx and b in col_to_idx:
        T_emp[col_to_idx[a], col_to_idx[b]] += 1

# Row-normalize
for i in range(8):
    T_emp[i] /= T_emp[i].sum()

# Build Boltzmann matrix
def forward_dist(a, b, m=30):
    if b > a:
        return b - a
    return (b + m) - a

boltz = np.zeros((8, 8))
for N_scale in [10000, 50000, 200000]:
    T_val = np.log(N_scale)
    for i, a in enumerate(cols):
        for j, b in enumerate(cols):
            d = 30 if i == j else forward_dist(a, b)
            boltz[i, j] = np.exp(-d / T_val)
        boltz[i] /= boltz[i].sum()

    # Find stationary distribution: left eigenvector with eigenvalue 1
    # π @ T = π, or equivalently T^T @ π^T = π^T
    eigenvalues, eigenvectors = eig(boltz.T)
    
    # Find eigenvalue closest to 1
    idx = np.argmin(np.abs(eigenvalues - 1.0))
    pi_boltz = np.real(eigenvectors[:, idx])
    pi_boltz = pi_boltz / pi_boltz.sum()  # normalize
    
    # Same for empirical matrix
    eigenvalues_emp, eigenvectors_emp = eig(T_emp.T)
    idx_emp = np.argmin(np.abs(eigenvalues_emp - 1.0))
    pi_emp = np.real(eigenvectors_emp[:, idx_emp])
    pi_emp = pi_emp / pi_emp.sum()
    
    # Actual prime counts by column
    col_counts = Counter()
    for p in primes:
        if p > N_scale:
            break
        if p > 5:
            col_counts[p % 30] += 1
    total = sum(col_counts[c] for c in cols)
    pi_actual = np.array([col_counts[c] / total for c in cols])
    
    print(f"\nN = {N_scale}, T = ln(N) = {T_val:.2f}")
    print(f"{'col':>4} | {'Boltz π':>8} | {'Emp π':>8} | {'Actual':>8} | {'Uniform':>8}")
    print("-" * 50)
    for i, c in enumerate(cols):
        print(f"{c:4d} | {pi_boltz[i]:8.5f} | {pi_emp[i]:8.5f} | "
              f"{pi_actual[i]:8.5f} | {1/8:8.5f}")
    
    r_boltz_actual, _ = pearsonr(pi_boltz, pi_actual)
    r_emp_actual, _ = pearsonr(pi_emp, pi_actual)
    dev_from_uniform = np.max(np.abs(pi_actual - 1/8))
    print(f"  Corr(Boltzmann π, actual): r = {r_boltz_actual:.4f}")
    print(f"  Corr(Empirical π, actual): r = {r_emp_actual:.4f}")
    print(f"  Max deviation from uniform: {dev_from_uniform:.5f}")

# ============================================================
# TEST 3: EIGENVALUE STRUCTURE — complex eigenvalues and angles
# ============================================================
print()
print("=" * 70)
print("TEST 3: Eigenvalue structure of the empirical transition matrix")
print("=" * 70)

eigenvalues_emp_full, _ = eig(T_emp)
eigenvalues_emp_full = sorted(eigenvalues_emp_full, key=lambda x: -abs(x))

print(f"\nEigenvalues of empirical transition matrix (primes up to {LIMIT}):")
print(f"{'#':>3} | {'Real':>10} | {'Imag':>10} | {'|λ|':>8} | {'angle°':>8}")
print("-" * 50)
for i, ev in enumerate(eigenvalues_emp_full):
    angle = np.degrees(np.arctan2(np.imag(ev), np.real(ev)))
    print(f"{i:3d} | {np.real(ev):10.6f} | {np.imag(ev):10.6f} | "
          f"{abs(ev):8.6f} | {angle:8.2f}")

# Build Boltzmann at the same scale and compare eigenvalues
T_val = np.log(LIMIT / 2)  # midpoint temperature
for i, a in enumerate(cols):
    for j, b in enumerate(cols):
        d = 30 if i == j else forward_dist(a, b)
        boltz[i, j] = np.exp(-d / T_val)
    boltz[i] /= boltz[i].sum()

eigenvalues_boltz, _ = eig(boltz)
eigenvalues_boltz = sorted(eigenvalues_boltz, key=lambda x: -abs(x))

print(f"\nEigenvalues of Boltzmann matrix (T = ln({LIMIT//2}) = {T_val:.2f}):")
print(f"{'#':>3} | {'Real':>10} | {'Imag':>10} | {'|λ|':>8} | {'angle°':>8}")
print("-" * 50)
for i, ev in enumerate(eigenvalues_boltz):
    angle = np.degrees(np.arctan2(np.imag(ev), np.real(ev)))
    print(f"{i:3d} | {np.real(ev):10.6f} | {np.imag(ev):10.6f} | "
          f"{abs(ev):8.6f} | {angle:8.2f}")

# Compare the angles
emp_angles = sorted([np.degrees(np.arctan2(np.imag(ev), np.real(ev))) 
                     for ev in eigenvalues_emp_full])
boltz_angles = sorted([np.degrees(np.arctan2(np.imag(ev), np.real(ev))) 
                       for ev in eigenvalues_boltz])
print(f"\nAngle comparison:")
print(f"  Empirical:  {[f'{a:.2f}' for a in emp_angles]}")
print(f"  Boltzmann:  {[f'{a:.2f}' for a in boltz_angles]}")

# Characters of (Z/30Z)*
# The group is Z/2 × Z/2 × Z/2 (Klein four-group extended)
# Actually (Z/30Z)* ≅ Z/2 × Z/2 × Z/2 × Z/1 ... let me compute
# φ(30) = 8, (Z/30Z)* ≅ Z/2 × Z/4 
# Characters would give angles: 0, 90, 180, 270, and 0, 180
# i.e., angles at multiples of 90° and 180°

# What are the theoretical character angles?
print(f"\n(Z/30Z)* structure:")
print(f"  φ(30) = 8")
print(f"  Group ≅ Z/2 × Z/4 (since Z/3* ≅ Z/2, Z/5* ≅ Z/4, Z/2* trivial)")
print(f"  Character angles: 0°, ±90°, 180° (from Z/4 component)")
print(f"  Expected: eigenvalues at angles 0°, ±90°, 180° (Dirichlet characters)")

# Check if the empirical eigenvalue angles match character predictions
char_angles = [0, 90, -90, 180]  # from Z/4
print(f"\n  Distance from nearest character angle:")
for angle in emp_angles:
    dists = [min(abs(angle - ca), abs(angle - ca + 360), abs(angle - ca - 360)) 
             for ca in char_angles + [0]]
    print(f"    {angle:8.2f}° → nearest character: {min(dists):.2f}° away")

# ============================================================
# TEST 4: Eigenvalue DRIFT with N
# ============================================================
print()
print("=" * 70)
print("TEST 4: Do eigenvalue angles drift with N?")
print("=" * 70)

checkpoints = [5000, 10000, 20000, 50000, 100000, 200000]
print(f"\n{'N':>8} | Conjugate pair angles (degrees)")
print("-" * 60)

for N in checkpoints:
    T_local = np.zeros((8, 8))
    for k in range(len(primes) - 1):
        if primes[k] > N:
            break
        p, q = primes[k], primes[k + 1]
        if p <= 5 or q <= 5:
            continue
        a, b = p % 30, q % 30
        if a in col_to_idx and b in col_to_idx:
            T_local[col_to_idx[a], col_to_idx[b]] += 1
    for i in range(8):
        s = T_local[i].sum()
        if s > 0:
            T_local[i] /= s
    
    evs, _ = eig(T_local)
    # Get the complex conjugate pair angles (skip real eigenvalues)
    complex_angles = []
    for ev in evs:
        if abs(np.imag(ev)) > 0.0001:
            angle = np.degrees(np.arctan2(np.imag(ev), np.real(ev)))
            if angle > 0:  # only positive angles (skip conjugates)
                complex_angles.append(angle)
    complex_angles.sort()
    
    angles_str = "  ".join(f"{a:.2f}" for a in complex_angles)
    print(f"{N:8d} | {angles_str}")
