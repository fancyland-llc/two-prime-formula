"""
BVP-8: The Black Hole Test
===========================

Three honest measurements:
  1. Spectral gap scaling: does gap ~ 1/√N or 1/ln(N)?
  2. Level spacing of EMPIRICAL eigenphases vs Boltzmann eigenphases
  3. Spectral form factor: dip-ramp-plateau or not?

The theoretical Boltzmann phases are an EQUALLY SPACED CRYSTAL.
Crystals are the OPPOSITE of chaos.
The question is: do the EMPIRICAL primes inject chaos into that crystal?
"""

import numpy as np
from math import gcd
from scipy.linalg import eig
import time, json

t0 = time.time()

# ============================================================
# SIEVE
# ============================================================
LIMIT = 10_000_001
sieve = bytearray(LIMIT)
sieve[0] = sieve[1] = 1
for x in range(2, int(LIMIT**0.5) + 1):
    if not sieve[x]:
        cnt = len(range(x*x, LIMIT, x))
        sieve[x*x::x] = b'\x01' * cnt

primes = [i for i in range(2, LIMIT) if not sieve[i]]
del sieve
print(f"Sieve: {len(primes):,} primes up to {LIMIT:,} in {time.time()-t0:.1f}s")

from bisect import bisect_right
def pi(N):
    return bisect_right(primes, N)

# ============================================================
# MATRIX BUILDERS
# ============================================================
def admissible_cols(m):
    return sorted([c for c in range(1, m) if gcd(c, m) == 1])

def boltzmann_matrix(cols, m, T):
    n = len(cols)
    B = np.zeros((n, n))
    for i, a in enumerate(cols):
        for j, b in enumerate(cols):
            d = (b - a) % m if i != j else m
            B[i, j] = np.exp(-d / T)
        B[i] /= B[i].sum()
    return B

def empirical_matrix(cols, m, N_max):
    n = len(cols)
    col_to_idx = {c: i for i, c in enumerate(cols)}
    T_emp = np.zeros((n, n))
    min_prime = max(cols)  # skip primes smaller than modulus
    for k in range(len(primes) - 1):
        if primes[k] > N_max:
            break
        p, q = primes[k], primes[k + 1]
        if p < min_prime:
            continue
        a, b = p % m, q % m
        if a in col_to_idx and b in col_to_idx:
            T_emp[col_to_idx[a], col_to_idx[b]] += 1
    for i in range(n):
        s = T_emp[i].sum()
        if s > 0:
            T_emp[i] /= s
    return T_emp

def get_eigenphases(M):
    """Extract sorted eigenphases (arguments) of non-trivial eigenvalues."""
    evals = np.linalg.eigvals(M)
    phases = []
    for ev in evals:
        if abs(ev - 1.0) < 1e-6:  # skip trivial eigenvalue at 1
            continue
        phase = np.angle(ev)  # in [-π, π]
        phases.append(phase)
    return np.sort(phases)

def spectral_gap(M):
    """1 - |λ_1| where λ_1 is largest non-trivial eigenvalue."""
    evals = np.linalg.eigvals(M)
    mags = sorted([abs(ev) for ev in evals], reverse=True)
    # mags[0] should be ≈ 1.0 (Perron eigenvalue)
    if len(mags) > 1:
        return 1.0 - mags[1], mags[1]
    return 0, 0

# ============================================================
# TEST 1: SPECTRAL GAP SCALING
# ============================================================
print()
print("=" * 90)
print("TEST 1: SPECTRAL GAP SCALING — does gap ~ 1/√N, 1/ln(N), or 1/N?")
print("=" * 90)

cols_30 = admissible_cols(30)
cols_210 = admissible_cols(210)

checkpoints = [5000, 10000, 20000, 50000, 100000, 200000, 500000, 1000000, 2000000, 5000000, 10000000]

print(f"\n--- MOD 30 ---")
print(f"{'N':>10} | {'T=lnN':>7} | {'T=N/π':>7} | "
      f"{'gap_B(lnN)':>10} | {'gap_B(N/π)':>10} | {'gap_emp':>10} | "
      f"{'gap*√N':>8} | {'gap*lnN':>8} | {'gap*ln²N':>9}")
print("-" * 105)

gap_data_30 = []

for N in checkpoints:
    if N > LIMIT:
        break
    T_ln = np.log(N)
    pi_N = pi(N)
    T_pi = N / pi_N if pi_N > 0 else T_ln
    
    B_ln = boltzmann_matrix(cols_30, 30, T_ln)
    B_pi = boltzmann_matrix(cols_30, 30, T_pi)
    E = empirical_matrix(cols_30, 30, N)
    
    g_bln, lam_bln = spectral_gap(B_ln)
    g_bpi, lam_bpi = spectral_gap(B_pi)
    g_emp, lam_emp = spectral_gap(E)
    
    gap_data_30.append({
        'N': N, 'gap_bln': g_bln, 'gap_bpi': g_bpi, 'gap_emp': g_emp,
        'lam_emp': lam_emp, 'T_ln': T_ln, 'T_pi': T_pi
    })
    
    print(f"{N:10,} | {T_ln:7.3f} | {T_pi:7.3f} | "
          f"{g_bln:10.6f} | {g_bpi:10.6f} | {g_emp:10.6f} | "
          f"{g_emp*np.sqrt(N):8.2f} | {g_emp*np.log(N):8.4f} | {g_emp*np.log(N)**2:9.4f}")

# Fit scaling law: gap_emp = C * N^alpha
# log(gap) = log(C) + alpha * log(N)
if len(gap_data_30) >= 4:
    log_N = np.array([np.log(d['N']) for d in gap_data_30[-6:]])
    log_gap = np.array([np.log(d['gap_emp']) for d in gap_data_30[-6:]])
    alpha, log_C = np.polyfit(log_N, log_gap, 1)
    print(f"\nPower law fit (last 6 points): gap_emp ~ N^{alpha:.4f}")
    print(f"  α = -0.500 → 1/√N (horizon at √N)")
    print(f"  α = 0      → constant (no horizon)")
    print(f"  α close to 0? gap controlled by T = ln(N), not N")
    
    # Also fit: gap_emp = a + b/ln(N)
    inv_ln = np.array([1/np.log(d['N']) for d in gap_data_30[-6:]])
    gaps = np.array([d['gap_emp'] for d in gap_data_30[-6:]])
    b_fit, a_fit = np.polyfit(inv_ln, gaps, 1)
    print(f"\nAlternative fit: gap_emp = {a_fit:.4f} + {b_fit:.4f}/ln(N)")
    print(f"  → as N→∞: gap → {a_fit:.4f} {'(nonzero — approaches constant)' if abs(a_fit) > 0.01 else '(zero — gap closes)'}")

# MOD 210
print(f"\n--- MOD 210 ---")
print(f"{'N':>10} | {'gap_B(lnN)':>10} | {'gap_B(N/π)':>10} | {'gap_emp':>10} | "
      f"{'|λ1|_emp':>10}")
print("-" * 65)

gap_data_210 = []
for N in [50000, 100000, 200000, 500000, 1000000, 2000000, 5000000, 10000000]:
    if N > LIMIT:
        break
    T_ln = np.log(N)
    pi_N = pi(N)
    T_pi = N / pi_N if pi_N > 0 else T_ln
    
    B_ln = boltzmann_matrix(cols_210, 210, T_ln)
    B_pi = boltzmann_matrix(cols_210, 210, T_pi)
    E = empirical_matrix(cols_210, 210, N)
    
    g_bln, _ = spectral_gap(B_ln)
    g_bpi, _ = spectral_gap(B_pi)
    g_emp, lam_emp = spectral_gap(E)
    
    gap_data_210.append({'N': N, 'gap_emp': g_emp, 'lam_emp': lam_emp})
    
    print(f"{N:10,} | {g_bln:10.6f} | {g_bpi:10.6f} | {g_emp:10.6f} | {lam_emp:10.6f}")

# ============================================================
# TEST 2: EIGENPHASE LEVEL SPACING — Poisson vs Wigner-Dyson
# ============================================================
print()
print("=" * 90)
print("TEST 2: EIGENPHASE LEVEL SPACING (NNSD)")
print("=" * 90)

# --- THEORETICAL BOLTZMANN (should be crystal = delta function) ---
print("\n--- THEORETICAL BOLTZMANN at N=10^7, mod 210 ---")
N_test = 10_000_000
T_test = N_test / pi(N_test)  # use N/π(N)
B_210 = boltzmann_matrix(cols_210, 210, T_test)
phases_B = get_eigenphases(B_210)

# Spacings
spacings_B = np.diff(phases_B)
spacings_B = spacings_B[spacings_B > 1e-12]  # remove duplicates

if len(spacings_B) > 0:
    mean_s_B = np.mean(spacings_B)
    normalized_B = spacings_B / mean_s_B if mean_s_B > 0 else spacings_B
    print(f"Number of phases: {len(phases_B)}")
    print(f"Number of spacings: {len(spacings_B)}")
    print(f"Mean spacing: {mean_s_B:.6f}")
    print(f"Std/Mean (CV): {np.std(spacings_B)/mean_s_B:.6f}")
    print(f"  CV = 0 → crystal (equally spaced)")
    print(f"  CV = 1 → Poisson (random)")
    print(f"  CV ≈ 0.52 → GUE (quantum chaos)")
    
    # Count spacings near zero (level repulsion check)
    n_small = np.sum(normalized_B < 0.1)
    print(f"  Fraction of spacings < 0.1·mean: {n_small}/{len(normalized_B)} = {n_small/len(normalized_B):.3f}")
    print(f"  Poisson prediction: {1 - np.exp(-0.1):.3f}")
    print(f"  GUE prediction: ~0.005")

# --- EMPIRICAL PRIMES at mod 210, various N ---
print(f"\n--- EMPIRICAL PRIMES, mod 210 ---")
print(f"{'N':>10} | {'n_phases':>8} | {'mean_s':>8} | {'CV':>8} | {'frac<0.1':>9} | {'verdict':>12}")
print("-" * 75)

for N in [100000, 500000, 1000000, 5000000, 10000000]:
    if N > LIMIT:
        break
    E = empirical_matrix(cols_210, 210, N)
    phases_E = get_eigenphases(E)
    
    spacings_E = np.diff(phases_E)
    spacings_E = spacings_E[spacings_E > 1e-12]
    
    if len(spacings_E) > 2:
        mean_s = np.mean(spacings_E)
        cv = np.std(spacings_E) / mean_s if mean_s > 0 else 999
        norm_s = spacings_E / mean_s
        frac_small = np.sum(norm_s < 0.1) / len(norm_s)
        
        if cv < 0.15:
            verdict = "CRYSTAL"
        elif cv < 0.4:
            verdict = "REPULSION?"
        elif 0.4 < cv < 0.65:
            verdict = "GUE-LIKE"
        elif cv > 0.8:
            verdict = "POISSON"
        else:
            verdict = "MIXED"
        
        print(f"{N:10,} | {len(phases_E):8d} | {mean_s:8.5f} | {cv:8.4f} | {frac_small:9.3f} | {verdict:>12}")

# Also do mod 30 for comparison
print(f"\n--- EMPIRICAL PRIMES, mod 30 ---")
for N in [100000, 500000, 1000000, 5000000, 10000000]:
    if N > LIMIT:
        break
    E = empirical_matrix(cols_30, 30, N)
    phases_E = get_eigenphases(E)
    spacings_E = np.diff(phases_E)
    spacings_E = spacings_E[spacings_E > 1e-12]
    
    if len(spacings_E) > 2:
        mean_s = np.mean(spacings_E)
        cv = np.std(spacings_E) / mean_s if mean_s > 0 else 999
        norm_s = spacings_E / mean_s
        frac_small = np.sum(norm_s < 0.1) / len(norm_s)
        print(f"N={N:10,}: {len(phases_E)} phases, CV={cv:.4f}, frac<0.1={frac_small:.3f}")

# ============================================================
# TEST 3: SPECTRAL FORM FACTOR
# ============================================================
print()
print("=" * 90)
print("TEST 3: SPECTRAL FORM FACTOR")
print("=" * 90)

# SFF(τ) = |Σ_k exp(i·φ_k·τ)|² / n²
# For a crystal: SFF = periodic delta spikes
# For GUE: dip at small τ, linear ramp, plateau at 1/n
# For Poisson: flat at 1/n

def spectral_form_factor(phases, tau_max=100, n_tau=500):
    n = len(phases)
    taus = np.linspace(0.1, tau_max, n_tau)
    sff = np.zeros(n_tau)
    for t_idx, tau in enumerate(taus):
        z = np.sum(np.exp(1j * phases * tau))
        sff[t_idx] = abs(z)**2 / n**2
    return taus, sff

# Empirical mod 210 at N=10^7
print(f"\n--- SFF for EMPIRICAL mod 210, N=10^7 ---")
E_210 = empirical_matrix(cols_210, 210, 10_000_000)
phases_emp = get_eigenphases(E_210)

taus, sff_emp = spectral_form_factor(phases_emp, tau_max=200, n_tau=400)

# Boltzmann mod 210
B_210_test = boltzmann_matrix(cols_210, 210, np.log(10_000_000))
phases_boltz = get_eigenphases(B_210_test)
_, sff_boltz = spectral_form_factor(phases_boltz, tau_max=200, n_tau=400)

# Analyze SFF structure
# Early τ (dip region)
early = sff_emp[:20]
# Mid τ (ramp region)  
mid = sff_emp[100:200]
# Late τ (plateau region)
late = sff_emp[300:]

plateau_level = 1.0 / len(phases_emp)

print(f"n = {len(phases_emp)} eigenphases")
print(f"Expected plateau level (1/n): {plateau_level:.4f}")
print(f"SFF early (τ < {taus[20]:.1f}):  mean = {np.mean(early):.4f}")
print(f"SFF mid   (τ ~ {taus[150]:.0f}):      mean = {np.mean(mid):.4f}")
print(f"SFF late  (τ > {taus[300]:.0f}):     mean = {np.mean(late):.4f}")

if np.mean(early) < np.mean(mid) < np.mean(late):
    print("→ DIP-RAMP-PLATEAU detected!")
elif np.mean(early) > np.mean(mid):
    print("→ Just a dip, no clear ramp")
else:
    print("→ Flat or noisy — no SYK signature")

# Compare empirical vs Boltzmann SFF
print(f"\nBoltzmann SFF early: {np.mean(sff_boltz[:20]):.4f}")
print(f"Boltzmann SFF mid:   {np.mean(sff_boltz[100:200]):.4f}")
print(f"Boltzmann SFF late:  {np.mean(sff_boltz[300:]):.4f}")
print(f"→ Boltzmann (crystal) has {'periodic spikes' if np.max(sff_boltz) > 5*np.mean(sff_boltz) else 'smooth structure'}")

# ============================================================
# TEST 4: THE RESIDUAL SPECTRUM — is the DEVIATION chaotic?
# ============================================================
print()
print("=" * 90)
print("TEST 4: RESIDUAL SPECTRUM — chaos in the DEVIATIONS?")
print("=" * 90)

# The empirical matrix = Boltzmann + Residual
# If Boltzmann is the crystal, is the Residual chaotic?

N_big = 10_000_000
T_pi = N_big / pi(N_big)

E_210 = empirical_matrix(cols_210, 210, N_big)
B_210 = boltzmann_matrix(cols_210, 210, T_pi)

Residual = E_210 - B_210

print(f"Residual matrix (empirical - Boltzmann at T=N/π(N)):")
print(f"  Frobenius norm: {np.linalg.norm(Residual, 'fro'):.6f}")
print(f"  Max element:    {np.max(np.abs(Residual)):.6f}")
print(f"  Mean element:   {np.mean(np.abs(Residual)):.6f}")

# Eigenvalues of the residual
evals_R = np.linalg.eigvals(Residual)
mags_R = sorted([abs(ev) for ev in evals_R], reverse=True)
phases_R = np.sort([np.angle(ev) for ev in evals_R if abs(ev) > 1e-10])

print(f"\nResidual eigenvalue magnitudes (top 10):")
for k, mag in enumerate(mags_R[:10]):
    print(f"  |λ_{k}| = {mag:.6f}")

# Level spacing of residual eigenphases
if len(phases_R) > 3:
    spacings_R = np.diff(phases_R)
    spacings_R = spacings_R[spacings_R > 1e-10]
    if len(spacings_R) > 2:
        mean_sR = np.mean(spacings_R)
        cv_R = np.std(spacings_R) / mean_sR
        norm_sR = spacings_R / mean_sR
        frac_small_R = np.sum(norm_sR < 0.1) / len(norm_sR)
        
        print(f"\nResidual eigenphase spacing:")
        print(f"  n_phases: {len(phases_R)}")
        print(f"  CV: {cv_R:.4f}")
        print(f"  frac < 0.1·mean: {frac_small_R:.3f}")
        print(f"  Poisson CV ≈ 1.0, frac ≈ 0.095")
        print(f"  GUE CV ≈ 0.52, frac ≈ 0.005")
        
        if cv_R > 0.8:
            print(f"  → RESIDUAL looks POISSON (integrable noise)")
        elif 0.4 < cv_R < 0.65:
            print(f"  → RESIDUAL looks GUE (quantum chaos!)")
        elif cv_R < 0.2:
            print(f"  → RESIDUAL still structured (sub-crystal)")
        else:
            print(f"  → RESIDUAL is MIXED")

# ============================================================
# TEST 5: BEKENSTEIN BOUND — entropy vs horizon area
# ============================================================
print()
print("=" * 90)
print("TEST 5: BEKENSTEIN BOUND — S/A scaling")
print("=" * 90)

print(f"{'N':>10} | {'π(N)=S':>10} | {'π(√N)=A':>10} | {'S/A':>10} | {'√N/2':>10} | {'ratio':>8}")
print("-" * 70)

for N in [1000, 10000, 100000, 1000000, 10000000]:
    S = pi(N)
    A = pi(int(np.sqrt(N)))
    ratio = S / A if A > 0 else 0
    predicted = np.sqrt(N) / 2
    match = ratio / predicted if predicted > 0 else 0
    print(f"{N:10,} | {S:10,} | {A:10,} | {ratio:10.2f} | {predicted:10.2f} | {match:8.4f}")

# ============================================================
# SYNTHESIS
# ============================================================
print()
print("=" * 90)
print("SYNTHESIS")
print("=" * 90)

# What IS the spectral gap scaling?
if len(gap_data_30) >= 4:
    # Extract the key behavior
    gaps = [(d['N'], d['gap_emp']) for d in gap_data_30]
    g_first = gaps[0][1]
    g_last = gaps[-1][1]
    N_first = gaps[0][0]
    N_last = gaps[-1][0]
    
    # If gap is roughly constant (doesn't close), no horizon
    # If gap ~ 1/√N, it halves when N quadruples
    # If gap ~ 1/ln(N), it barely moves
    
    ratio_N = N_last / N_first
    ratio_gap = g_last / g_first
    
    # gap ~ N^α → α = log(ratio_gap)/log(ratio_N)
    if ratio_gap > 0:
        alpha_eff = np.log(ratio_gap) / np.log(ratio_N)
    else:
        alpha_eff = -999
    
    print(f"Spectral gap behavior (mod 30, empirical):")
    print(f"  N: {N_first:,} → {N_last:,} (×{ratio_N:.0f})")
    print(f"  gap: {g_first:.6f} → {g_last:.6f} (×{ratio_gap:.4f})")
    print(f"  Effective power law: gap ~ N^{alpha_eff:.4f}")
    print()
    
    if abs(alpha_eff) < 0.05:
        print("  → Gap is approximately CONSTANT. No horizon. The gas mixes")
        print("    in O(1) steps regardless of N. The 'black hole' is OPEN.")
    elif -0.6 < alpha_eff < -0.4:
        print("  → Gap ~ 1/√N. Horizon at √N. Holographic.")
    elif -0.15 < alpha_eff < -0.05:
        print("  → Gap shrinks slowly — likely 1/ln(N) scaling.")
        print("    Mixing time ~ ln(N). Thermalization at PNT rate.")
    else:
        print(f"  → Scaling α={alpha_eff:.4f} — check the physics.")

elapsed = time.time() - t0
print(f"\nComputed in {elapsed:.1f}s")
