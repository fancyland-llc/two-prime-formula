"""
FEARLESS — The definitive test at scale.

Push to N = 10^7. Three questions:
  1. Does T_opt converge to N/π(N)?  (Gemini's thermostat)
  2. Does the angle residual vanish at T = N/π(N)?  (zero-parameter gas)
  3. What is the R² of the full transition matrix at T = N/π(N) vs T = ln(N)?

If T_opt → N/π(N): primes are a perfect thermodynamic gas.
If T_opt → something else: there's a second-order correction beyond Legendre.
"""

import numpy as np
from math import gcd
from scipy.optimize import minimize_scalar
import time

t0 = time.time()

# ============================================================
# BIG SIEVE: N = 10^7
# ============================================================
LIMIT = 10_000_001
print(f"Sieving to {LIMIT:,}...")
sieve = bytearray(LIMIT)  # 0 = prime candidate, 1 = composite
sieve[0] = sieve[1] = 1
for x in range(2, int(LIMIT**0.5) + 1):
    if not sieve[x]:
        cnt = len(range(x*x, LIMIT, x))
        sieve[x*x::x] = b'\x01' * cnt

# Build prime list and cumulative count array
primes = [i for i in range(2, LIMIT) if not sieve[i]]
del sieve  # free ~10MB
print(f"Found {len(primes):,} primes in {time.time()-t0:.1f}s")

# π(N) lookup via bisect
from bisect import bisect_right
def pi(N):
    return bisect_right(primes, N)

# ============================================================
# MOD 30 SETUP
# ============================================================
cols = [1, 7, 11, 13, 17, 19, 23, 29]
n = len(cols)
m = 30
col_to_idx = {c: i for i, c in enumerate(cols)}

def boltzmann_matrix(T):
    B = np.zeros((n, n))
    for i, a in enumerate(cols):
        for j, b in enumerate(cols):
            d = (b - a) % m if i != j else m
            B[i, j] = np.exp(-d / T)
        B[i] /= B[i].sum()
    return B

def matrix_R2(empirical, model):
    """R² between two 8×8 transition matrices (64 entries)."""
    e = empirical.flatten()
    m_flat = model.flatten()
    ss_res = np.sum((e - m_flat)**2)
    ss_tot = np.sum((e - e.mean())**2)
    return 1 - ss_res / ss_tot

def get_angles(M):
    evals = np.linalg.eigvals(M)
    angles = []
    for ev in evals:
        if abs(ev.imag) > 1e-10:
            angle = np.degrees(np.angle(ev))
            if angle > 0:
                angles.append(angle)
    return sorted(set(round(a, 4) for a in angles))

# ============================================================
# 1. BUILD EMPIRICAL MATRICES AT EACH CHECKPOINT
# ============================================================
checkpoints = [5000, 10000, 20000, 50000, 100000, 200000, 
               500000, 1000000, 2000000, 5000000, 10000000]

# Pre-compute transitions
print("Building empirical matrices...")
transitions = []  # (a_idx, b_idx) pairs
for k in range(len(primes) - 1):
    p, q = primes[k], primes[k + 1]
    if p <= 5:
        continue
    a, b = p % 30, q % 30
    if a in col_to_idx and b in col_to_idx:
        transitions.append((col_to_idx[a], col_to_idx[b], q))

print(f"Transitions computed: {len(transitions):,} in {time.time()-t0:.1f}s")

# ============================================================
# 2. THE BIG TABLE
# ============================================================
print()
print("=" * 120)
print("THE GAS TABLE: T_opt vs ln(N) vs N/π(N)")
print("=" * 120)
print(f"{'N':>10} | {'π(N)':>8} | {'ln(N)':>7} | {'N/π(N)':>7} | {'T_opt':>7} | "
      f"{'T_opt-lnN':>9} | {'T_opt-N/π':>9} | "
      f"{'R²(lnN)':>8} | {'R²(N/π)':>8} | {'R²(T_opt)':>9}")
print("-" * 120)

results = []

for N in checkpoints:
    if N > LIMIT:
        break
    
    # Build empirical matrix up to N
    T_emp = np.zeros((n, n))
    for ai, bi, q in transitions:
        if q > N:
            break
        T_emp[ai, bi] += 1
    for i in range(n):
        s = T_emp[i].sum()
        if s > 0:
            T_emp[i] /= s
    
    # Three temperatures
    T_ln = np.log(N)
    pi_N = pi(N)
    T_pi = N / pi_N
    
    # Optimal temperature (minimize angle residuals)
    emp_angles = get_angles(T_emp)
    
    def angle_error(T_val):
        if T_val <= 0.1:
            return 1e6
        B = boltzmann_matrix(T_val)
        ba = get_angles(B)
        if len(ba) < 3 or len(emp_angles) < 3:
            return 1e6
        return sum((emp_angles[k] - ba[k])**2 for k in range(min(3, len(ba), len(emp_angles))))
    
    res = minimize_scalar(angle_error, bounds=(1, 30), method='bounded')
    T_opt = res.x
    
    # R² for each temperature
    B_ln = boltzmann_matrix(T_ln)
    B_pi = boltzmann_matrix(T_pi)
    B_opt = boltzmann_matrix(T_opt)
    
    r2_ln = matrix_R2(T_emp, B_ln)
    r2_pi = matrix_R2(T_emp, B_pi)
    r2_opt = matrix_R2(T_emp, B_opt)
    
    results.append({
        'N': N, 'pi': pi_N, 'T_ln': T_ln, 'T_pi': T_pi, 'T_opt': T_opt,
        'r2_ln': r2_ln, 'r2_pi': r2_pi, 'r2_opt': r2_opt
    })
    
    print(f"{N:10,} | {pi_N:8,} | {T_ln:7.3f} | {T_pi:7.3f} | {T_opt:7.3f} | "
          f"{T_opt-T_ln:+9.4f} | {T_opt-T_pi:+9.4f} | "
          f"{r2_ln:8.6f} | {r2_pi:8.6f} | {r2_opt:9.6f}")

# ============================================================
# 3. ANGLE RESIDUALS AT SCALE
# ============================================================
print()
print("=" * 120)
print("ANGLE RESIDUALS: empirical - Boltzmann(T)")
print("=" * 120)
print(f"{'N':>10} | {'T used':>7} | {'Ang1 resid':>10} | {'Ang2 resid':>10} | {'Ang3 resid':>10} | "
      f"{'RMS(ln)':>8} | {'RMS(N/π)':>8}")
print("-" * 100)

for N in checkpoints:
    if N > LIMIT:
        break
    
    T_emp = np.zeros((n, n))
    for ai, bi, q in transitions:
        if q > N:
            break
        T_emp[ai, bi] += 1
    for i in range(n):
        s = T_emp[i].sum()
        if s > 0:
            T_emp[i] /= s
    
    emp_angles = get_angles(T_emp)
    if len(emp_angles) < 3:
        continue
    
    T_ln = np.log(N)
    pi_N = pi(N)
    T_pi = N / pi_N
    
    angles_ln = get_angles(boltzmann_matrix(T_ln))
    angles_pi = get_angles(boltzmann_matrix(T_pi))
    
    if len(angles_pi) >= 3 and len(angles_ln) >= 3:
        resid_pi = [emp_angles[k] - angles_pi[k] for k in range(3)]
        resid_ln = [emp_angles[k] - angles_ln[k] for k in range(3)]
        rms_ln = np.sqrt(np.mean([r**2 for r in resid_ln]))
        rms_pi = np.sqrt(np.mean([r**2 for r in resid_pi]))
        
        print(f"{N:10,} | {'N/π(N)':>7} | {resid_pi[0]:+10.4f}° | {resid_pi[1]:+10.4f}° | {resid_pi[2]:+10.4f}° | "
              f"{rms_ln:8.4f}° | {rms_pi:8.4f}°")

# ============================================================
# 4. THE CONVERGENCE TEST: does (T_opt - N/π(N)) → 0?
# ============================================================
print()
print("=" * 80)
print("CONVERGENCE: T_opt - N/π(N) vs 1/ln(N)")
print("=" * 80)

if len(results) >= 4:
    Ns = [r['N'] for r in results]
    diffs_pi = [r['T_opt'] - r['T_pi'] for r in results]
    diffs_ln = [r['T_opt'] - r['T_ln'] for r in results]
    inv_lns = [1/np.log(r['N']) for r in results]
    
    print(f"{'N':>10} | {'T_opt - N/π(N)':>14} | {'T_opt - ln(N)':>13} | {'1/ln(N)':>8}")
    print("-" * 55)
    for i in range(len(results)):
        print(f"{Ns[i]:10,} | {diffs_pi[i]:+14.4f} | {diffs_ln[i]:+13.4f} | {inv_lns[i]:8.5f}")
    
    # Linear regression: T_opt - N/π(N) = a + b/ln(N)?
    from numpy.polynomial import polynomial as P
    x = np.array(inv_lns[-6:])  # use larger N values
    y_pi = np.array(diffs_pi[-6:])
    y_ln = np.array(diffs_ln[-6:])
    
    if len(x) >= 3:
        # Fit T_opt - N/π(N) = a + b/ln(N)
        coeffs_pi = np.polyfit(x, y_pi, 1)
        print(f"\nLinear fit T_opt - N/π(N) = {coeffs_pi[1]:.3f} + {coeffs_pi[0]:.3f}/ln(N)")
        print(f"  → as N→∞: T_opt - N/π(N) → {coeffs_pi[1]:.4f}")
        
        coeffs_ln = np.polyfit(x, y_ln, 1)
        print(f"Linear fit T_opt - ln(N) = {coeffs_ln[1]:.3f} + {coeffs_ln[0]:.3f}/ln(N)")
        print(f"  → as N→∞: T_opt - ln(N) → {coeffs_ln[1]:.4f}")
        
        if abs(coeffs_pi[1]) < abs(coeffs_ln[1]):
            print(f"\n★ T_opt converges to N/π(N) (intercept {coeffs_pi[1]:+.4f})")
            print(f"  NOT to ln(N) (intercept {coeffs_ln[1]:+.4f})")
        elif abs(coeffs_ln[1]) < abs(coeffs_pi[1]):
            print(f"\n★ T_opt converges to ln(N) (intercept {coeffs_ln[1]:+.4f})")
            print(f"  NOT to N/π(N) (intercept {coeffs_pi[1]:+.4f})")
        else:
            print(f"\n★ Inconclusive — need larger N")

# ============================================================
# 5. R² IMPROVEMENT SUMMARY
# ============================================================
print()
print("=" * 80)
print("R² SUMMARY: How much does N/π(N) improve the matrix fit?")
print("=" * 80)
print(f"{'N':>10} | {'R²(T=ln N)':>11} | {'R²(T=N/π)':>11} | {'R²(T_opt)':>11} | {'Δ R²':>8}")
print("-" * 60)
for r in results:
    delta = r['r2_pi'] - r['r2_ln']
    print(f"{r['N']:10,} | {r['r2_ln']:11.6f} | {r['r2_pi']:11.6f} | {r['r2_opt']:11.6f} | {delta:+8.6f}")

# ============================================================
# 6. MOD 210 AT SCALE: R² with N/π(N) temperature
# ============================================================
print()
print("=" * 80)
print("MOD 210: R² at N=10^7 with T=N/π(N) vs T=ln(N)")
print("=" * 80)

cols_210 = sorted([c for c in range(1, 210) if gcd(c, 210) == 1])
n_210 = len(cols_210)
col_to_idx_210 = {c: i for i, c in enumerate(cols_210)}

def boltzmann_210(T):
    B = np.zeros((n_210, n_210))
    for i, a in enumerate(cols_210):
        for j, b in enumerate(cols_210):
            d = (b - a) % 210 if i != j else 210
            B[i, j] = np.exp(-d / T)
        B[i] /= B[i].sum()
    return B

# Build empirical mod-210 matrix at N=10^7
N_big = min(10_000_000, LIMIT - 1)
T_emp_210 = np.zeros((n_210, n_210))
count_210 = 0
for k in range(len(primes) - 1):
    if primes[k] > N_big:
        break
    p, q = primes[k], primes[k + 1]
    if p <= 7:
        continue
    a, b = p % 210, q % 210
    if a in col_to_idx_210 and b in col_to_idx_210:
        T_emp_210[col_to_idx_210[a], col_to_idx_210[b]] += 1
        count_210 += 1

for i in range(n_210):
    s = T_emp_210[i].sum()
    if s > 0:
        T_emp_210[i] /= s

pi_N_big = pi(N_big)
T_ln_big = np.log(N_big)
T_pi_big = N_big / pi_N_big

B_ln_210 = boltzmann_210(T_ln_big)
B_pi_210 = boltzmann_210(T_pi_big)

r2_ln_210 = matrix_R2(T_emp_210, B_ln_210)
r2_pi_210 = matrix_R2(T_emp_210, B_pi_210)

print(f"N = {N_big:,}, π(N) = {pi_N_big:,}")
print(f"T = ln(N) = {T_ln_big:.4f}")
print(f"T = N/π(N) = {T_pi_big:.4f}")
print(f"Transitions counted: {count_210:,}")
print(f"\nR²(T = ln N)  = {r2_ln_210:.6f}")
print(f"R²(T = N/π(N)) = {r2_pi_210:.6f}")
print(f"ΔR²            = {r2_pi_210 - r2_ln_210:+.6f}")

# Optimal T for mod 210
def angle_error_210(T_val):
    if T_val <= 0.1:
        return 1e6
    B = boltzmann_210(T_val)
    return -matrix_R2(T_emp_210, B)  # minimize negative R²

res_210 = minimize_scalar(angle_error_210, bounds=(5, 25), method='bounded')
T_opt_210 = res_210.x
r2_opt_210 = -res_210.fun

print(f"\nT_opt(mod 210) = {T_opt_210:.4f}")
print(f"R²(T_opt)       = {r2_opt_210:.6f}")
print(f"T_opt - ln(N)   = {T_opt_210 - T_ln_big:+.4f}")
print(f"T_opt - N/π(N)  = {T_opt_210 - T_pi_big:+.4f}")

# ============================================================
# VERDICT
# ============================================================
print()
print("=" * 80)
print("VERDICT")
print("=" * 80)
elapsed = time.time() - t0
print(f"Computed in {elapsed:.1f}s")
