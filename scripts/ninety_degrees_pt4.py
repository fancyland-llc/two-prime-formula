"""
THE SHADOW TEST: Is the Boltzmann weight a shadow of the mod-210 singular series?
=================================================================================

Within the 3-pair tier at mod 30, Boltzmann weight predicts consecutive G pairs 
at r = 0.93. Is this because the Boltzmann weight approximates the FINER 
singular series resolution that mod 210 provides?

If yes: the Boltzmann temperature is doing finite-arithmetic sieve work in disguise.
If no: it's a genuinely independent dynamical prediction.
"""

import numpy as np
from math import gcd
from scipy.stats import pearsonr

# Setup
cols_30 = [r for r in range(30) if gcd(r, 30) == 1]
cols_210 = [r for r in range(210) if gcd(r, 210) == 1]
col_to_idx = {c: i for i, c in enumerate(cols_30)}

N_typical = 50000
T = np.log(N_typical)

def forward_dist(a, b, m=30):
    if b > a:
        return b - a
    return (b + m) - a

boltz_raw = np.zeros((8, 8))
for i, a in enumerate(cols_30):
    for j, b in enumerate(cols_30):
        d = 30 if i == j else forward_dist(a, b)
        boltz_raw[i, j] = np.exp(-d / T)
    boltz_raw[i] /= boltz_raw[i].sum()

print("=" * 70)
print("THE SHADOW TEST")
print("=" * 70)

# For each mod-30 target residue, compute:
# 1. Allowed pairs at mod 30
# 2. Boltzmann weight at mod 30
# 3. Average allowed pairs at mod 210 (across all lifts)

target_residues_30 = list(range(0, 30, 2))

print(f"\n{'r30':>3} | {'pairs30':>7} | {'B_wt':>7} | {'avg_pairs210':>12} | {'std_pairs210':>12}")
print("-" * 55)

data_for_corr = []

for r30 in target_residues_30:
    # Mod-30 pair count
    pairs_30 = len([(a, b) for a in cols_30 for b in cols_30 if (a+b) % 30 == r30])
    
    # Boltzmann weight
    boltz_w = sum(boltz_raw[col_to_idx[a], col_to_idx[b]] 
                  for a in cols_30 for b in cols_30 if (a+b) % 30 == r30)
    
    # All mod-210 lifts of r30
    lifts = [r30 + 30*k for k in range(7) if (r30 + 30*k) < 210]
    pairs_210 = []
    for r210 in lifts:
        n = len([(a, b) for a in cols_210 for b in cols_210 if (a+b) % 210 == r210])
        pairs_210.append(n)
    
    avg_210 = np.mean(pairs_210)
    std_210 = np.std(pairs_210)
    
    print(f"{r30:3d} | {pairs_30:7d} | {boltz_w:7.4f} | {avg_210:12.2f} | {std_210:12.2f}")
    
    data_for_corr.append({
        'r30': r30, 'pairs_30': pairs_30, 'boltz_w': boltz_w,
        'avg_210': avg_210, 'std_210': std_210, 'pairs_210': pairs_210,
        'lifts': lifts
    })

# WITHIN the 3-pair tier: does Boltzmann weight correlate with avg mod-210 pairs?
three_pair = [d for d in data_for_corr if d['pairs_30'] == 3]
if len(three_pair) > 2:
    bw = [d['boltz_w'] for d in three_pair]
    avg210 = [d['avg_210'] for d in three_pair]
    r_shadow, p_shadow = pearsonr(bw, avg210)
    
    print(f"\nWithin 3-pair tier:")
    print(f"  Boltzmann weights:   {[f'{d['boltz_w']:.4f}' for d in three_pair]}")
    print(f"  Avg mod-210 pairs:   {[f'{d['avg_210']:.2f}' for d in three_pair]}")
    print(f"  Correlation:         r = {r_shadow:.4f}, p = {p_shadow:.4f}")
    
    if abs(r_shadow) > 0.7:
        print(f"\n  → SHADOW CONFIRMED: Boltzmann weight approximates the mod-210 refinement.")
        print(f"     The transition matrix is doing arithmetic sieve work in thermodynamic disguise.")
    else:
        print(f"\n  → SHADOW REJECTED: Boltzmann provides INDEPENDENT information beyond mod-210 sieve.")
        print(f"     The transition dynamics are a genuinely different prediction mechanism.")

# Also check: does Boltzmann weight correlate with the SPREAD of mod-210 pairs?
std210 = [d['std_210'] for d in three_pair]
r_spread, _ = pearsonr(bw, std210)
print(f"\n  Boltzmann vs std(mod-210 pairs): r = {r_spread:.4f}")

# Show the individual lifts for the 3-pair residues
print(f"\nDetailed mod-210 lifts for 3-pair residues:")
for d in three_pair:
    print(f"  r30={d['r30']:2d}: lifts={d['lifts']}, pairs={d['pairs_210']}, "
          f"Boltz={d['boltz_w']:.4f}")

# ============================================================
# THE DEFINITIVE TEST: At mod 210, does Boltzmann (at mod 210)
# still break degeneracies?
# ============================================================
print()
print("=" * 70)
print("MOD-210 BOLTZMANN: Does the pattern persist at higher resolution?")
print("=" * 70)

# Build mod-210 Boltzmann matrix
# This would be 48×48 — the forward distance between admissible columns mod 210
cols_210_list = sorted(cols_210)
n_cols_210 = len(cols_210_list)
col210_idx = {c: i for i, c in enumerate(cols_210_list)}

T210 = T  # same temperature

boltz_210 = np.zeros((n_cols_210, n_cols_210))
for i, a in enumerate(cols_210_list):
    for j, b in enumerate(cols_210_list):
        if i == j:
            d = 210
        else:
            d = (b - a) % 210
            if d == 0:
                d = 210
        boltz_210[i, j] = np.exp(-d / T210)
    boltz_210[i] /= boltz_210[i].sum()

# For each target residue mod 210 that falls in the 15-pair tier,
# compute Boltzmann weight
pair_15_residues = []
for r210 in range(0, 210, 2):
    pairs = [(a, b) for a in cols_210_list for b in cols_210_list if (a+b) % 210 == r210]
    if len(pairs) == 15:
        boltz_w = sum(boltz_210[col210_idx[a], col210_idx[b]] for a, b in pairs)
        pair_15_residues.append((r210, boltz_w))

print(f"15-pair residues at mod 210: {len(pair_15_residues)}")
if pair_15_residues:
    weights = [w for _, w in pair_15_residues]
    print(f"  Boltzmann weight range: [{min(weights):.4f}, {max(weights):.4f}]")
    print(f"  Spread: {max(weights) - min(weights):.4f}")
    print(f"  CV: {np.std(weights)/np.mean(weights):.4f}")
    
    # If the weights vary, Boltzmann still breaks degeneracies at mod 210
    if np.std(weights) / np.mean(weights) > 0.01:
        print(f"  → Boltzmann STILL differentiates within the 15-pair tier")
        print(f"  → The pattern persists: at each primorial, Boltzmann resolves the last degeneracy")
    else:
        print(f"  → No significant variation: Boltzmann degeneracy matches singular series at mod 210")

# ============================================================
# FINAL SYNTHESIS
# ============================================================
print()
print("=" * 70)
print("SYNTHESIS: Where the rabbits are")
print("=" * 70)

print("""
RABBIT 1: The Dual Prediction
  Total G(2n): pair count (singular series) wins at r = 0.9999
  Consecutive G(2n): Boltzmann weight wins at r = 0.9945
  Within the 3-pair tier, these are ANTI-CORRELATED for total G (r = -0.48)
  but POSITIVELY CORRELATED for consecutive G (r = 0.93).
  
  The same algebraic structure produces two prediction regimes.
  The boundary is whether the pair is consecutive or not.

RABBIT 2: The Singular Series Is Column Counting
  Hardy-Littlewood's analytic product ∏(p-1)/(p-2) for p|n, p>2
  is EXACTLY the count of admissible column pairs at the corresponding
  primorial level. At mod 30: tiers {3,4,6,8}. At mod 210: tiers 
  {15,18,20,24,30,36,40,48}. Each primorial adds one prime, doubling
  the resolution. The singular series IS the primorial sieve, computed 
  one prime at a time.

RABBIT 3: The Boltzmann Residual as Degeneracy Breaker
  Within each tier of the singular series, the Boltzmann transition 
  weight resolves the remaining degeneracy for consecutive pairs.
  This is testable: 8 residues all have HL = 1.0 at mod 30, 
  but Boltzmann weights range from 0.245 to 0.365, and the 
  empirical consecutive-pair rates track them at r = 0.93.
  
  The question is whether this is a SHADOW of the mod-210 
  singular series (the Boltzmann weight approximates the finer sieve)
  or INDEPENDENT (the dynamics add information the sieve doesn't have).
""")
