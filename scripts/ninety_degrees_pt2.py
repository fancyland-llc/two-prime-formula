"""
NINETY DEGREES, PART 2: The actual rabbit
==========================================

Part 1 found:
- Close Goldbach pairs have DIFFERENT column structure than far pairs (r=0.012)
- Diagonal (same-column) pairs are enhanced 25-27% in close regime
- 16.7% of close Goldbach pairs are actually CONSECUTIVE primes
- Gap distribution is NOT Boltzmann — it's Hardy-Littlewood singular series

The rabbit: for the 16.7% that ARE consecutive, the Boltzmann transition
matrix SHOULD legitimately apply. But the Goldbach constraint 
(a + b ≡ 2n mod 30) restricts which transitions are ALLOWED.

This creates a CONSTRAINED Boltzmann distribution. Different target 
residues of 2n activate different subsets of the 8x8 transition matrix.

TEST 1: Do consecutive Goldbach pairs follow the transition matrix?
TEST 2: Does the gap distribution of consecutive Goldbach pairs follow 
        exp(-g/ln N), unlike the general close pairs?
TEST 3: Prime race — do column counts at finite N show the chirality 
        the paper's residual predicts?
"""

import numpy as np
from math import gcd, log
from collections import Counter, defaultdict
from scipy.stats import pearsonr

# ============================================================
# Setup
# ============================================================
LIMIT = 200000

sieve = [True] * LIMIT
sieve[0] = sieve[1] = False
for x in range(2, int(LIMIT**0.5) + 1):
    if sieve[x]:
        for i in range(x*x, LIMIT, x):
            sieve[i] = False
primes = [i for i in range(2, LIMIT) if sieve[i]]
prime_set = set(primes)
prime_index = {p: i for i, p in enumerate(primes)}

cols = [1, 7, 11, 13, 17, 19, 23, 29]
col_to_idx = {c: i for i, c in enumerate(cols)}

# Build consecutive-prime lookup
next_prime = {}
prev_prime = {}
for i in range(len(primes) - 1):
    next_prime[primes[i]] = primes[i + 1]
    prev_prime[primes[i + 1]] = primes[i]

# ============================================================
# TEST 1: Column distribution of CONSECUTIVE Goldbach pairs
# ============================================================
print("=" * 70)
print("TEST 1: Column transitions of consecutive Goldbach pairs")
print("=" * 70)

# Among Goldbach pairs 2n = p + q where p and q are adjacent primes,
# record the transition (p%30 -> q%30) and compare with paper's matrix.

consec_transitions = np.zeros((8, 8), dtype=int)
non_consec_transitions = np.zeros((8, 8), dtype=int)

evens = list(range(100, min(LIMIT, 100000), 2))
consec_goldbach_count = 0
total_goldbach_pairs = 0

for e in evens:
    for p in primes:
        if p > e // 2:
            break
        if p <= 5:
            continue
        q = e - p
        if q < p:
            break
        if q in prime_set and q > 5:
            total_goldbach_pairs += 1
            a = p % 30
            b = q % 30
            if a in col_to_idx and b in col_to_idx:
                # Check if p and q are consecutive primes
                if next_prime.get(p) == q:
                    consec_transitions[col_to_idx[a], col_to_idx[b]] += 1
                    consec_goldbach_count += 1
                else:
                    non_consec_transitions[col_to_idx[a], col_to_idx[b]] += 1

print(f"Total Goldbach pairs (p ≤ q): {total_goldbach_pairs}")
print(f"Consecutive Goldbach pairs:   {consec_goldbach_count} "
      f"({consec_goldbach_count/total_goldbach_pairs*100:.2f}%)")

# Normalize
consec_norm = consec_transitions / consec_transitions.sum()
non_consec_norm = non_consec_transitions / non_consec_transitions.sum()

# Build the theoretical Boltzmann matrix at this scale
N_typical = 50000
T = np.log(N_typical)

def forward_dist(a, b, m=30):
    """Minimum forward cyclic distance from a to b among admissible residues."""
    sorted_cols = sorted(cols)
    idx_a = sorted_cols.index(a)
    idx_b = sorted_cols.index(b)
    # Forward distance in actual integers
    if b > a:
        d = b - a
    else:
        d = (b + m) - a
    return d

# Build raw Boltzmann transition matrix
boltz_raw = np.zeros((8, 8))
for i, a in enumerate(cols):
    for j, b in enumerate(cols):
        if i == j:
            d = 30  # full cycle
        else:
            d = forward_dist(a, b)
        boltz_raw[i, j] = np.exp(-d / T)
    boltz_raw[i] /= boltz_raw[i].sum()

# Compare: Boltzmann vs empirical consecutive-Goldbach matrix
print(f"\nConsecutive Goldbach transition matrix (empirical):")
print("   to:", "  ".join(f"{c:5d}" for c in cols))
for i, a in enumerate(cols):
    row_sum = consec_transitions[i].sum()
    if row_sum > 0:
        row = consec_transitions[i] / row_sum
        print(f"{a:3d}:", "  ".join(f"{v:.3f}" for v in row))

print(f"\nBoltzmann prediction (T = ln({N_typical}) = {T:.2f}):")
print("   to:", "  ".join(f"{c:5d}" for c in cols))
for i, a in enumerate(cols):
    print(f"{a:3d}:", "  ".join(f"{v:.3f}" for v in boltz_raw[i]))

# Element-wise correlation
mask = consec_transitions > 0
emp_vec = consec_norm.flatten()
boltz_vec = (boltz_raw / boltz_raw.sum()).flatten()
r_matrix, _ = pearsonr(emp_vec, boltz_vec)
print(f"\nCorrelation (full matrix): r = {r_matrix:.4f}")

# The Goldbach constraint means symmetric pairs: if (a,b) appears
# for 2n = p+q, then (b,a) also appears for the same 2n but with 
# p and q swapped. Except here we required p < q so (a,b) might != (b,a).
# Let's look at symmetrized matrix:
consec_sym = consec_transitions + consec_transitions.T
consec_sym_norm = consec_sym / consec_sym.sum()

print(f"\nSymmetrized consecutive Goldbach matrix:")
print("   to:", "  ".join(f"{c:5d}" for c in cols))
for i, a in enumerate(cols):
    row = consec_sym_norm[i] / consec_sym_norm[i].sum() if consec_sym_norm[i].sum() > 0 else consec_sym_norm[i]
    print(f"{a:3d}:", "  ".join(f"{v:.3f}" for v in row))

# ============================================================
# TEST 2: Gap distribution of CONSECUTIVE Goldbach pairs
# ============================================================
print()
print("=" * 70)
print("TEST 2: Gap distribution of consecutive Goldbach pairs only")
print("=" * 70)

consec_gaps = []
consec_gap_by_target = defaultdict(list)

for e in evens:
    for p in primes:
        if p > e // 2:
            break
        if p <= 5:
            continue
        q = e - p
        if q >= p and q in prime_set and q > 5:
            if next_prime.get(p) == q:
                gap = q - p
                consec_gaps.append(gap)
                consec_gap_by_target[e % 30].append(gap)

consec_gaps = np.array(consec_gaps)
print(f"Consecutive Goldbach pairs: {len(consec_gaps)}")
print(f"Mean gap: {np.mean(consec_gaps):.2f}")

# Compare with Boltzmann prediction
gap_counts = Counter(consec_gaps)
gap_vals = sorted(gap_counts.keys())
print(f"\nGap | count | empirical |  Boltzmann | ratio")
Z = sum(np.exp(-g/T) for g in gap_vals if g > 0)
for g in gap_vals[:20]:
    if g == 0:
        continue
    emp = gap_counts[g] / len(consec_gaps)
    boltz = np.exp(-g/T) / Z
    ratio = emp / boltz if boltz > 0 else float('inf')
    print(f"{g:4d} | {gap_counts[g]:5d} | {emp:9.4f} | {boltz:10.4f} | {ratio:6.2f}")

# Now test: should be Boltzmann within allowed columns
emp_fracs = [gap_counts[g] / len(consec_gaps) for g in gap_vals if g > 0]
boltz_fracs = [np.exp(-g/T) / Z for g in gap_vals if g > 0]
if len(emp_fracs) > 2:
    r_consec, _ = pearsonr(emp_fracs, boltz_fracs)
    print(f"\nCorrelation with Boltzmann: r = {r_consec:.4f}")
    print(f"(Compare: ALL close pairs had r = -0.17)")

# ============================================================
# TEST 3: Hardy-Littlewood singular series in the gap structure
# ============================================================
print()
print("=" * 70)
print("TEST 3: Singular series structure in consecutive Goldbach gaps")
print("=" * 70)

# The gap g between consecutive primes has a multiplier from the
# singular series: σ(g) = 2 * C₂ * ∏(p-1)/(p-2) for odd p | g
# where C₂ is the twin prime constant.

def singular_multiplier(g):
    """Hardy-Littlewood singular series multiplier for gap g."""
    if g % 2 != 0:
        return 0  # gaps must be even
    result = 1.0
    # For each odd prime dividing g
    for p in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43]:
        if p > g:
            break
        if g % p == 0:
            result *= (p - 1) / (p - 2)
    return result

# Build singular series × Boltzmann prediction
print(f"Gap | count | empirical |  Boltzmann |  HL singular | Boltz×HL | ratio_HL")
Z_hl = sum(np.exp(-g/T) * singular_multiplier(g) for g in gap_vals if g > 0)
for g in gap_vals[:20]:
    if g <= 0:
        continue
    emp_f = gap_counts[g] / len(consec_gaps)
    boltz = np.exp(-g/T) / Z
    sigma = singular_multiplier(g)
    combined = np.exp(-g/T) * sigma / Z_hl
    ratio = emp_f / combined if combined > 0 else float('inf')
    print(f"{g:4d} | {gap_counts[g]:5d} | {emp_f:9.4f} | {boltz:10.4f} | {sigma:12.4f} | {combined:8.4f} | {ratio:6.2f}")

emp_fracs_hl = [gap_counts[g] / len(consec_gaps) for g in gap_vals if g > 0]
combined_fracs = [np.exp(-g/T) * singular_multiplier(g) / Z_hl for g in gap_vals if g > 0]
if len(emp_fracs_hl) > 2:
    r_hl, _ = pearsonr(emp_fracs_hl, combined_fracs)
    print(f"\nCorrelation with Boltzmann × Singular Series: r = {r_hl:.4f}")
    print(f"Correlation with Boltzmann alone: r = {r_consec:.4f}")

# ============================================================
# TEST 4: Prime race — actual column counts at finite N
# ============================================================
print()
print("=" * 70)
print("TEST 4: Prime race among mod-30 columns at finite N")
print("=" * 70)

# Count primes in each column up to various N
checkpoints = [1000, 5000, 10000, 50000, 100000, 200000]
print(f"\nPrime counts by column (mod 30):")
header = "N" + "".join(f" | {'c'+str(c):>6}" for c in cols) + " | max-min | chirality"
print(header)
print("-" * len(header))

for N in checkpoints:
    col_counts = Counter()
    for p in primes:
        if p > N:
            break
        if p > 5:
            col_counts[p % 30] += 1
    
    counts = [col_counts[c] for c in cols]
    mean = np.mean(counts)
    max_min = max(counts) - min(counts)
    
    # Chirality: paper says 7 and 11 enhanced, 19 and 23 suppressed
    # Check ratios
    chir_711 = (col_counts[7] + col_counts[11]) / (2 * mean)
    chir_1923 = (col_counts[19] + col_counts[23]) / (2 * mean)
    
    row = f"{N:>6}"
    for c in cols:
        row += f" | {col_counts[c]:>6}"
    row += f" | {max_min:>7}"
    row += f" | 7,11={chir_711:.4f} 19,23={chir_1923:.4f}"
    print(row)

# The Boltzmann paper says the chirality decays as 1/ln(N)^1.6
# Check if the column-count bias follows this
print(f"\nChirality trend (should decay as 1/ln(N)^1.6):")
for N in checkpoints:
    col_counts = Counter()
    for p in primes:
        if p > N:
            break
        if p > 5:
            col_counts[p % 30] += 1
    mean = np.mean([col_counts[c] for c in cols])
    bias = (col_counts[7] + col_counts[11] - col_counts[19] - col_counts[23]) / (4 * mean)
    predicted_decay = 1 / np.log(N)**1.6
    print(f"  N={N:>6}: bias = {bias:+.6f}, 1/ln(N)^1.6 = {predicted_decay:.6f}")

# ============================================================
# TEST 5: The constrained Boltzmann prediction for Goldbach
# ============================================================
print()
print("=" * 70)
print("TEST 5: Constrained Boltzmann — which target residues favor")
print("        consecutive Goldbach pairs?")
print("=" * 70)

# For 2n ≡ r (mod 30), the allowed column pairs are {(a,b): a+b≡r mod 30}
# among the 8 admissible columns.
# The number of allowed pairs constrains how many consecutive Goldbach pairs
# are possible, and the BOLTZMANN WEIGHT of those pairs determines the rate.

target_residues = sorted(set(e % 30 for e in range(0, 60, 2)))

for r in target_residues:
    allowed = [(a, b) for a in cols for b in cols if (a + b) % 30 == r]
    if not allowed:
        continue
    
    # Boltzmann weight of allowed transitions
    boltz_weight = sum(boltz_raw[col_to_idx[a], col_to_idx[b]] for a, b in allowed)
    
    # Empirical count
    emp_count = sum(consec_transitions[col_to_idx[a], col_to_idx[b]] 
                    for a, b in allowed if col_to_idx[a] < 8 and col_to_idx[b] < 8)
    
    # Count of target residue evens in our sample
    n_targets = sum(1 for e in evens if e % 30 == r)
    rate = emp_count / n_targets if n_targets > 0 else 0
    
    print(f"  2n ≡ {r:2d} (mod 30): {len(allowed):2d} allowed pairs, "
          f"Boltz weight = {boltz_weight:.4f}, "
          f"empirical rate = {rate:.4f}/target, "
          f"events = {emp_count}")

# ============================================================
# TEST 6: The killer test — does target residue predict Goldbach richness?
# ============================================================
print()
print("=" * 70)
print("TEST 6: Does target residue mod 30 predict total Goldbach count?")
print("=" * 70)

# For each even number, count ALL Goldbach representations
# Group by 2n mod 30
from collections import defaultdict

goldbach_counts_by_res = defaultdict(list)

for e in evens:
    count = 0
    for p in primes:
        if p > e // 2:
            break
        q = e - p
        if q in prime_set:
            count += 1
    goldbach_counts_by_res[e % 30].append(count)

print(f"{'residue':>8} | {'mean G(2n)':>10} | {'median':>8} | {'count':>6}")
print("-" * 45)
residue_means = {}
for r in sorted(goldbach_counts_by_res.keys()):
    vals = goldbach_counts_by_res[r]
    m = np.mean(vals)
    residue_means[r] = m
    print(f"{r:8d} | {m:10.1f} | {np.median(vals):8.1f} | {len(vals):6d}")

# Does the mean G(2n) correlate with the number of allowed column pairs?
target_data = []
for r in sorted(goldbach_counts_by_res.keys()):
    n_allowed = len([(a, b) for a in cols for b in cols if (a + b) % 30 == r])
    target_data.append((r, n_allowed, residue_means[r]))

if target_data:
    residues, n_allowed_list, mean_G = zip(*target_data)
    r_corr, p_val = pearsonr(n_allowed_list, mean_G)
    print(f"\nCorrelation(allowed_pairs, mean G(2n)): r = {r_corr:.4f}, p = {p_val:.6f}")
    
    # But the REAL prediction: weight by Boltzmann transition probabilities
    weighted_list = []
    for r_mod in residues:
        allowed = [(a, b) for a in cols for b in cols if (a + b) % 30 == r_mod]
        w = sum(boltz_raw[col_to_idx[a], col_to_idx[b]] for a, b in allowed)
        weighted_list.append(w)
    
    r_weighted, p_weighted = pearsonr(weighted_list, mean_G)
    print(f"Correlation(Boltzmann-weighted, mean G(2n)): r = {r_weighted:.4f}, p = {p_weighted:.6f}")

# Also compute the Hardy-Littlewood prediction
# HL singular series: S(2n) = ∏_{p|n, p>2} (p-1)/(p-2) × ∏_{p>2} 1/(1-1/(p-1)^2)
# For 2n mod 30, the relevant primes dividing n are subsets of {2,3,5}
print(f"\n{'residue':>8} | {'mean G':>8} | {'n_pairs':>7} | {'Boltz_w':>7} | {'HL_correction':>13}")
print("-" * 60)
for r_mod, n_p, m_g in target_data:
    n_half = r_mod // 2 if r_mod > 0 else 15  # representative n mod 15
    # HL: multiply by (p-1)/(p-2) for each odd prime dividing n
    hl = 1.0
    for p in [3, 5, 7, 11, 13]:
        if n_half % p == 0:
            hl *= (p - 1) / (p - 2)
    allowed = [(a, b) for a in cols for b in cols if (a + b) % 30 == r_mod]
    w = sum(boltz_raw[col_to_idx[a], col_to_idx[b]] for a, b in allowed)
    print(f"{r_mod:8d} | {m_g:8.1f} | {n_p:7d} | {w:7.4f} | {hl:13.4f}")
