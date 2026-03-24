"""
FEARLESS 10^9 — Extending the Gas Table to parity with the companion paper.

Segmented sieve to 10^9. Three moduli: 30 and 210.
Checkpoints at every half-decade plus 10^8 and 10^9.
"""

import numpy as np
from math import gcd, isqrt
from scipy.optimize import minimize_scalar
import time

t0 = time.time()

# ============================================================
# SEGMENTED SIEVE TO 10^9
# ============================================================
LIMIT = 1_000_000_001
SEGMENT = 2**20  # ~1M per segment, keeps memory under 10MB

print(f"Segmented sieve to {LIMIT:,}...")

# Step 1: small primes up to sqrt(LIMIT) via simple sieve
sqrt_limit = isqrt(LIMIT) + 1
small_sieve = bytearray(sqrt_limit)
small_sieve[0] = small_sieve[1] = 1
for x in range(2, isqrt(sqrt_limit) + 1):
    if not small_sieve[x]:
        cnt = len(range(x * x, sqrt_limit, x))
        small_sieve[x * x::x] = b'\x01' * cnt

small_primes = [i for i in range(2, sqrt_limit) if not small_sieve[i]]
print(f"  Small primes up to {sqrt_limit:,}: {len(small_primes):,} ({time.time()-t0:.1f}s)")

# Step 2: segmented sieve — collect ALL primes and transitions simultaneously
# We need the full prime list for transition counting at various checkpoints.
# Strategy: stream primes, record mod-30 and mod-210 transitions on the fly.

cols_30 = [1, 7, 11, 13, 17, 19, 23, 29]
n_30 = len(cols_30)
col_to_idx_30 = {c: i for i, c in enumerate(cols_30)}

cols_210 = sorted([c for c in range(1, 210) if gcd(c, 210) == 1])
n_210 = len(cols_210)
col_to_idx_210 = {c: i for i, c in enumerate(cols_210)}

checkpoints = [5_000, 10_000, 50_000, 100_000, 500_000,
               1_000_000, 5_000_000, 10_000_000,
               50_000_000, 100_000_000, 500_000_000, 1_000_000_000]

# Empirical matrices at each checkpoint (accumulated)
emp_30 = {cp: np.zeros((n_30, n_30)) for cp in checkpoints}
emp_210 = {cp: np.zeros((n_210, n_210)) for cp in checkpoints}
prime_counts = {cp: 0 for cp in checkpoints}

prev_prime = None
total_primes = 0
cp_idx = 0  # which checkpoint we're currently filling

def process_prime(p):
    global prev_prime, total_primes, cp_idx
    total_primes += 1

    # Update prime counts for all checkpoints >= p
    for cp in checkpoints:
        if p <= cp:
            prime_counts[cp] = total_primes

    if prev_prime is not None and prev_prime > 7:
        a30, b30 = prev_prime % 30, p % 30
        a210, b210 = prev_prime % 210, p % 210

        if a30 in col_to_idx_30 and b30 in col_to_idx_30:
            ai, bi = col_to_idx_30[a30], col_to_idx_30[b30]
            for cp in checkpoints:
                if p <= cp:
                    emp_30[cp][ai, bi] += 1

        if a210 in col_to_idx_210 and b210 in col_to_idx_210:
            ai, bi = col_to_idx_210[a210], col_to_idx_210[b210]
            for cp in checkpoints:
                if p <= cp:
                    emp_210[cp][ai, bi] += 1

    prev_prime = p

# Process small primes first (< sqrt_limit)
for p in small_primes:
    process_prime(p)

print(f"  Processed small primes ({time.time()-t0:.1f}s)")

# Now sieve segments from sqrt_limit onward
seg_start = sqrt_limit
segments_done = 0
while seg_start < LIMIT:
    seg_end = min(seg_start + SEGMENT, LIMIT)
    seg_len = seg_end - seg_start
    seg = bytearray(seg_len)  # 0 = prime candidate

    for sp in small_primes:
        # Find first multiple of sp in [seg_start, seg_end)
        start = ((seg_start + sp - 1) // sp) * sp
        if start < sp * sp:
            start = sp * sp
        if start >= seg_end:
            continue
        offset = start - seg_start
        cnt = len(range(offset, seg_len, sp))
        seg[offset::sp] = b'\x01' * cnt

    for i in range(seg_len):
        if not seg[i]:
            process_prime(seg_start + i)

    seg_start = seg_end
    segments_done += 1
    if segments_done % 200 == 0:
        elapsed = time.time() - t0
        pct = seg_start / LIMIT * 100
        print(f"  {pct:.1f}% ({seg_start:,}) — {total_primes:,} primes — {elapsed:.1f}s")

elapsed_sieve = time.time() - t0
print(f"\nSieve complete: {total_primes:,} primes in {elapsed_sieve:.1f}s")

# ============================================================
# BOLTZMANN MACHINERY
# ============================================================
def boltzmann_matrix(cols_list, mod, T):
    nn = len(cols_list)
    B = np.zeros((nn, nn))
    for i, a in enumerate(cols_list):
        for j, b in enumerate(cols_list):
            d = (b - a) % mod if i != j else mod
            B[i, j] = np.exp(-d / T)
        B[i] /= B[i].sum()
    return B

def matrix_R2(empirical, model):
    e = empirical.flatten()
    m_flat = model.flatten()
    ss_res = np.sum((e - m_flat) ** 2)
    ss_tot = np.sum((e - e.mean()) ** 2)
    return 1 - ss_res / ss_tot

# ============================================================
# THE GAS TABLE — MOD 30
# ============================================================
print()
print("=" * 130)
print("THE GAS TABLE (MOD 30): R² at T=ln(N) vs T=N/π(N)")
print("=" * 130)
print(f"{'N':>14} | {'π(N)':>12} | {'ln(N)':>7} | {'N/π(N)':>7} | "
      f"{'R²(lnN)':>10} | {'R²(N/π)':>10} | {'ΔR²':>10}")
print("-" * 130)

for cp in checkpoints:
    if prime_counts[cp] == 0:
        continue
    # Normalize
    T_e = emp_30[cp].copy()
    for i in range(n_30):
        s = T_e[i].sum()
        if s > 0:
            T_e[i] /= s

    pi_N = prime_counts[cp]
    T_ln = np.log(cp)
    T_pi = cp / pi_N

    B_ln = boltzmann_matrix(cols_30, 30, T_ln)
    B_pi = boltzmann_matrix(cols_30, 30, T_pi)

    r2_ln = matrix_R2(T_e, B_ln)
    r2_pi = matrix_R2(T_e, B_pi)
    delta = r2_pi - r2_ln

    print(f"{cp:14,} | {pi_N:12,} | {T_ln:7.3f} | {T_pi:7.3f} | "
          f"{r2_ln:10.6f} | {r2_pi:10.6f} | {delta:+10.6f}")

# ============================================================
# THE GAS TABLE — MOD 210
# ============================================================
print()
print("=" * 130)
print("THE GAS TABLE (MOD 210): R² at T=ln(N) vs T=N/π(N)")
print("=" * 130)
print(f"{'N':>14} | {'π(N)':>12} | {'ln(N)':>7} | {'N/π(N)':>7} | "
      f"{'R²(lnN)':>10} | {'R²(N/π)':>10} | {'ΔR²':>10}")
print("-" * 130)

for cp in checkpoints:
    if prime_counts[cp] == 0:
        continue
    T_e = emp_210[cp].copy()
    for i in range(n_210):
        s = T_e[i].sum()
        if s > 0:
            T_e[i] /= s

    pi_N = prime_counts[cp]
    T_ln = np.log(cp)
    T_pi = cp / pi_N

    B_ln = boltzmann_matrix(cols_210, 210, T_ln)
    B_pi = boltzmann_matrix(cols_210, 210, T_pi)

    r2_ln = matrix_R2(T_e, B_ln)
    r2_pi = matrix_R2(T_e, B_pi)
    delta = r2_pi - r2_ln

    print(f"{cp:14,} | {pi_N:12,} | {T_ln:7.3f} | {T_pi:7.3f} | "
          f"{r2_ln:10.6f} | {r2_pi:10.6f} | {delta:+10.6f}")

# ============================================================
# OCTAVE WINDOWS (for parity with companion paper)
# ============================================================
print()
print("=" * 130)
print("OCTAVE WINDOWS (MOD 30): matching companion paper format")
print("=" * 130)
print(f"{'Octave':>14} | {'N_mid':>10} | {'ln(N)':>7} | {'R²(lnN)':>10} | {'R²(N/π)':>10} | {'ΔR²':>10}")
print("-" * 100)

# We need to rebuild octave-specific matrices from the checkpoint data.
# The checkpoints accumulate ALL primes up to N, but octaves need [10^a, 10^b).
# We can approximate: octave [A, B) ≈ cumulative(B) - cumulative(A).
# For precise octave R², we'd need per-octave matrices. But for the paper,
# cumulative R² is actually what we reported in §3.2 of the new paper.
# The companion paper used octave windows. Let's note this difference.

print("  (Using cumulative matrices — see companion paper for octave windows)")
print("  Cumulative R² at decade boundaries:")
for cp in [10_000, 100_000, 1_000_000, 10_000_000, 100_000_000, 1_000_000_000]:
    if prime_counts.get(cp, 0) == 0:
        continue
    T_e = emp_30[cp].copy()
    for i in range(n_30):
        s = T_e[i].sum()
        if s > 0:
            T_e[i] /= s

    pi_N = prime_counts[cp]
    T_ln = np.log(cp)
    T_pi = cp / pi_N

    B_ln = boltzmann_matrix(cols_30, 30, T_ln)
    B_pi = boltzmann_matrix(cols_30, 30, T_pi)

    r2_ln = matrix_R2(T_e, B_ln)
    r2_pi = matrix_R2(T_e, B_pi)

    print(f"  N={cp:>14,} | ln(N)={T_ln:6.2f} | N/π={T_pi:6.2f} | "
          f"R²(ln)={r2_ln:.6f} | R²(N/π)={r2_pi:.6f} | Δ={r2_pi-r2_ln:+.6f}")

# Same for mod 210
print()
print("  Cumulative R² at decade boundaries (MOD 210):")
for cp in [10_000, 100_000, 1_000_000, 10_000_000, 100_000_000, 1_000_000_000]:
    if prime_counts.get(cp, 0) == 0:
        continue
    T_e = emp_210[cp].copy()
    for i in range(n_210):
        s = T_e[i].sum()
        if s > 0:
            T_e[i] /= s

    pi_N = prime_counts[cp]
    T_ln = np.log(cp)
    T_pi = cp / pi_N

    B_ln = boltzmann_matrix(cols_210, 210, T_ln)
    B_pi = boltzmann_matrix(cols_210, 210, T_pi)

    r2_ln = matrix_R2(T_e, B_ln)
    r2_pi = matrix_R2(T_e, B_pi)

    print(f"  N={cp:>14,} | ln(N)={T_ln:6.2f} | N/π={T_pi:6.2f} | "
          f"R²(ln)={r2_ln:.6f} | R²(N/π)={r2_pi:.6f} | Δ={r2_pi-r2_ln:+.6f}")

# ============================================================
# VERDICT
# ============================================================
print()
print("=" * 80)
print("VERDICT")
print("=" * 80)
elapsed = time.time() - t0
print(f"Computed in {elapsed:.1f}s")
print(f"Total primes to {LIMIT-1:,}: {total_primes:,}")
print()

# Final numbers for the paper
if prime_counts.get(1_000_000_000, 0) > 0:
    for mod_name, emp_dict, cols_list, mod_val, nn in [
        ("MOD 30", emp_30, cols_30, 30, n_30),
        ("MOD 210", emp_210, cols_210, 210, n_210)
    ]:
        cp = 1_000_000_000
        T_e = emp_dict[cp].copy()
        for i in range(nn):
            s = T_e[i].sum()
            if s > 0:
                T_e[i] /= s
        pi_N = prime_counts[cp]
        T_ln = np.log(cp)
        T_pi = cp / pi_N
        B_ln = boltzmann_matrix(cols_list, mod_val, T_ln)
        B_pi = boltzmann_matrix(cols_list, mod_val, T_pi)
        r2_ln = matrix_R2(T_e, B_ln)
        r2_pi = matrix_R2(T_e, B_pi)
        print(f"★ {mod_name} @ N=10^9: R²(ln N)={r2_ln:.6f}  R²(N/π(N))={r2_pi:.6f}  Δ={r2_pi-r2_ln:+.6f}")

print(f"\nDone in {time.time()-t0:.1f}s")
