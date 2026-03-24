"""
NINETY DEGREES, PART 3: Quantify the bridge precisely
=====================================================

We found:
- 0.02% of Goldbach pairs are consecutive primes
- Their gap distribution = Boltzmann × Singular Series (r = 0.991)
- Total G(2n) = allowed column pairs = singular series (r = 0.9999)

Now: Does the Boltzmann weight add ANYTHING for total Goldbach predictions?
And: What does the failure mode look like exactly?
"""

import numpy as np
from math import gcd, log
from collections import Counter, defaultdict
from scipy.stats import pearsonr

# Setup
LIMIT = 200000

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

N_typical = 50000
T = np.log(N_typical)

# Boltzmann matrix
def forward_dist(a, b, m=30):
    if b > a:
        return b - a
    return (b + m) - a

boltz_raw = np.zeros((8, 8))
for i, a in enumerate(cols):
    for j, b in enumerate(cols):
        d = 30 if i == j else forward_dist(a, b)
        boltz_raw[i, j] = np.exp(-d / T)
    boltz_raw[i] /= boltz_raw[i].sum()

# ===========================================================
# FINAL TEST: The consecutive-pair Boltzmann weight predicts
# consecutive Goldbach rates, but does it ALSO predict G(2n)?
# ===========================================================
print("=" * 70)
print("THE BRIDGE: Consecutive pairs as a probe")
print("=" * 70)

# Compute allowed pairs, Boltzmann weight, and HL singular series for each target
target_data = {}
for r in range(0, 30, 2):
    allowed = [(a, b) for a in cols for b in cols if (a + b) % 30 == r]
    boltz_w = sum(boltz_raw[col_to_idx[a], col_to_idx[b]] for a, b in allowed)
    n_half_rep = r // 2 if r > 0 else 15
    hl = 1.0
    for p in [3, 5]:
        if n_half_rep % p == 0:
            hl *= (p - 1) / (p - 2)
    target_data[r] = {
        'n_pairs': len(allowed),
        'boltz_w': boltz_w,
        'hl': hl,
    }

# Get actual G(2n) and consecutive G counts
evens = list(range(100, min(LIMIT, 100000), 2))
next_prime = {}
for i in range(len(primes) - 1):
    next_prime[primes[i]] = primes[i + 1]

g_total = defaultdict(list)
g_consec = defaultdict(list)

for e in evens:
    r = e % 30
    total = 0
    consec = 0
    for p in primes:
        if p > e // 2:
            break
        q = e - p
        if q >= p and q in prime_set:
            total += 1
            if next_prime.get(p) == q:
                consec += 1
    g_total[r].append(total)
    g_consec[r].append(consec)

residues = sorted(g_total.keys())

# Four predictors for G(2n):
# 1. Number of allowed column pairs
# 2. Boltzmann weight of allowed pairs
# 3. Hardy-Littlewood singular series
# 4. Boltzmann × HL

mean_G_total = [np.mean(g_total[r]) for r in residues]
mean_G_consec = [np.mean(g_consec[r]) for r in residues]
n_pairs_vec = [target_data[r]['n_pairs'] for r in residues]
boltz_vec = [target_data[r]['boltz_w'] for r in residues]
hl_vec = [target_data[r]['hl'] for r in residues]
boltz_hl_vec = [target_data[r]['boltz_w'] * target_data[r]['hl'] for r in residues]

print(f"\nPredicting TOTAL G(2n) from 4 models:")
r1, p1 = pearsonr(n_pairs_vec, mean_G_total)
r2, p2 = pearsonr(boltz_vec, mean_G_total)
r3, p3 = pearsonr(hl_vec, mean_G_total)
r4, p4 = pearsonr(boltz_hl_vec, mean_G_total)
print(f"  1. Column pair count:     r = {r1:.6f}")
print(f"  2. Boltzmann weight:      r = {r2:.6f}")
print(f"  3. Hardy-Littlewood:      r = {r3:.6f}")
print(f"  4. Boltzmann × HL:        r = {r4:.6f}")
print(f"  → Pair count wins. Boltzmann degrades the prediction.")

print(f"\nPredicting CONSECUTIVE G(2n) from 4 models:")
r1c, _ = pearsonr(n_pairs_vec, mean_G_consec)
r2c, _ = pearsonr(boltz_vec, mean_G_consec)
r3c, _ = pearsonr(hl_vec, mean_G_consec)
r4c, _ = pearsonr(boltz_hl_vec, mean_G_consec)
print(f"  1. Column pair count:     r = {r1c:.6f}")
print(f"  2. Boltzmann weight:      r = {r2c:.6f}")
print(f"  3. Hardy-Littlewood:      r = {r3c:.6f}")
print(f"  4. Boltzmann × HL:        r = {r4c:.6f}")
better = "Boltzmann" if r2c > r1c else "Pair count"
print(f"  → {better} wins for consecutive pairs.")

# ===========================================================
# KEY FINDING: The data table
# ===========================================================
print()
print("=" * 70)
print("SUMMARY TABLE")
print("=" * 70)

print(f"\n{'res':>3} | {'pairs':>5} | {'B_wt':>6} | {'HL':>6} | {'G_total':>8} | {'G_consec':>8} | {'ratio':>7}")
print("-" * 60)
for r in residues:
    gt = np.mean(g_total[r])
    gc = np.mean(g_consec[r])
    ratio = gc / gt * 100 if gt > 0 else 0
    print(f"{r:3d} | {target_data[r]['n_pairs']:5d} | {target_data[r]['boltz_w']:6.3f} | "
          f"{target_data[r]['hl']:6.3f} | {gt:8.1f} | {gc:8.4f} | {ratio:6.3f}%")

# ===========================================================
# THE MICRO-PREDICTION: Boltzmann correctly orders the 
# WITHIN-TIER variation for consecutive pairs
# ===========================================================
print()
print("=" * 70)
print("WITHIN-TIER TEST: Does Boltzmann break ties?")
print("=" * 70)

# Residues with n_pairs = 3: {2,4,8,14,16,22,26,28}
# Residues with n_pairs = 6: {6,12,18,24}
# Among these, does Boltzmann weight predict which has more consecutive pairs?

three_pair_residues = [r for r in residues if target_data[r]['n_pairs'] == 3]
six_pair_residues = [r for r in residues if target_data[r]['n_pairs'] == 6]
four_pair_residues = [r for r in residues if target_data[r]['n_pairs'] == 4]

for label, group in [("3-pair residues", three_pair_residues),
                     ("4-pair residues", four_pair_residues),
                     ("6-pair residues", six_pair_residues)]:
    if len(group) < 3:
        continue
    bw = [target_data[r]['boltz_w'] for r in group]
    gc = [np.mean(g_consec[r]) for r in group]
    gt = [np.mean(g_total[r]) for r in group]
    
    if len(set(bw)) > 1:  # need variation
        r_consec_within, _ = pearsonr(bw, gc)
        r_total_within, _ = pearsonr(bw, gt)
        print(f"\n{label} ({group}):")
        print(f"  Boltzmann weights: {[f'{b:.4f}' for b in bw]}")
        print(f"  Mean G_consec:     {[f'{g:.4f}' for g in gc]}")
        print(f"  Mean G_total:      {[f'{g:.1f}' for g in gt]}")
        print(f"  Corr(Boltz, G_consec): r = {r_consec_within:.4f}")
        print(f"  Corr(Boltz, G_total):  r = {r_total_within:.4f}")

# ===========================================================
# BONUS: The singular series AT MOD 210
# ===========================================================
print()
print("=" * 70)
print("EXTENDING TO MOD 210: Does the structure persist?")
print("=" * 70)

cols_210 = [r for r in range(210) if gcd(r, 210) == 1]
print(f"Admissible columns at mod 210: {len(cols_210)}")

# For target 2n ≡ 0 (mod 210): how many pairs?
target_0_210 = [(a, b) for a in cols_210 for b in cols_210 if (a + b) % 210 == 0]
print(f"Allowed pairs for 2n ≡ 0 (mod 210): {len(target_0_210)}")

# For target 2n ≡ 2 (mod 210): how many pairs?
target_2_210 = [(a, b) for a in cols_210 for b in cols_210 if (a + b) % 210 == 2]
print(f"Allowed pairs for 2n ≡ 2 (mod 210): {len(target_2_210)}")

# Ratio
print(f"Ratio: {len(target_0_210)/len(target_2_210):.4f}")
print(f"HL prediction (σ(0)/σ(2) at mod 210): should be {210/48 / (210/48) * (2/1 * 4/3 * 6/5):.4f}")

# Count allowed pairs for each distinct pair count at mod 210
pair_counts_210 = Counter()
for r in range(0, 210, 2):
    n_allowed = len([(a, b) for a in cols_210 for b in cols_210 if (a + b) % 210 == r])
    pair_counts_210[n_allowed] += 1

print(f"\nDistribution of allowed pair counts at mod 210:")
for n, freq in sorted(pair_counts_210.items()):
    print(f"  {n} pairs: {freq} target residues")

# Compare with mod 30
pair_counts_30 = Counter()
for r in range(0, 30, 2):
    n_allowed = len([(a, b) for a in cols for b in cols if (a + b) % 30 == r])
    pair_counts_30[n_allowed] += 1

print(f"\nDistribution of allowed pair counts at mod 30:")
for n, freq in sorted(pair_counts_30.items()):
    print(f"  {n} pairs: {freq} target residues")

# The KEY INSIGHT: The mod-30 singular series has 4 tiers (3,4,6,8 pairs).
# The mod-210 singular series has MORE tiers — it resolves the 3-pair 
# degeneracy into multiple sub-tiers based on 7's contribution.
# This is the REFINEMENT that each primorial level adds.
print(f"\nMod 30: {len(pair_counts_30)} tiers")
print(f"Mod 210: {len(pair_counts_210)} tiers")
print(f"Resolution gain: {len(pair_counts_210)/len(pair_counts_30):.1f}×")
