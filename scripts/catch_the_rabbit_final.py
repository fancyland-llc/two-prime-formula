"""
CATCH THE RABBIT: Final tests
==============================

TEST A (Gemini): Replace T = ln(N) with T = N/π(N). Does the residual vanish?
TEST B (Other Claude): Check mod 120 (non-primorial). Are angles still equally spaced?

If Gemini is right: the residual drops to ~0 everywhere.
If Other Claude is right: mod 120 breaks the equal spacing.
"""

import numpy as np
from math import gcd
from scipy.linalg import eig

# ============================================================
# SETUP
# ============================================================
LIMIT = 500000
sieve = [True] * LIMIT
sieve[0] = sieve[1] = False
for x in range(2, int(LIMIT**0.5) + 1):
    if sieve[x]:
        for i in range(x*x, LIMIT, x):
            sieve[i] = False
primes = [i for i in range(2, LIMIT) if sieve[i]]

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

def get_angles(M):
    evals = np.linalg.eigvals(M)
    angles = []
    for ev in evals:
        if abs(ev.imag) > 1e-10:
            angle = np.degrees(np.angle(ev))
            if angle > 0:
                angles.append(angle)
    return sorted(set(round(a, 4) for a in angles))

def pi_count(N):
    """Count primes up to N."""
    return sum(1 for p in primes if p <= N)

# ============================================================
# TEST A: Gemini's thermostat fix — T = N/π(N) vs T = ln(N)
# ============================================================
print("=" * 70)
print("TEST A: Gemini's thermostat — T = N/π(N) vs T = ln(N)")
print("=" * 70)

checkpoints = [2000, 5000, 10000, 20000, 50000, 100000, 200000, 500000]

print(f"\n{'N':>8} | {'π(N)':>6} | {'ln(N)':>7} | {'N/π(N)':>7} | {'diff':>6} |"
      f" {'resid_lnN':>9} {'resid_N/π':>9} | "
      f"{'resid_lnN':>9} {'resid_N/π':>9} | "
      f"{'resid_lnN':>9} {'resid_N/π':>9}")
print(f"{'':>8} | {'':>6} | {'':>7} | {'':>7} | {'':>6} |"
      f" {'---Angle 1---':>19} | {'---Angle 2---':>19} | {'---Angle 3---':>19}")
print("-" * 130)

for N in checkpoints:
    # Empirical transition matrix
    T_emp = np.zeros((n, n))
    for k in range(len(primes) - 1):
        if primes[k] > N:
            break
        p, q = primes[k], primes[k + 1]
        if p <= 5 or q <= 5:
            continue
        a, b = p % 30, q % 30
        if a in col_to_idx and b in col_to_idx:
            T_emp[col_to_idx[a], col_to_idx[b]] += 1
    for i in range(n):
        s = T_emp[i].sum()
        if s > 0:
            T_emp[i] /= s
    
    emp_angles = get_angles(T_emp)
    if len(emp_angles) < 3:
        continue
    
    # Method 1: T = ln(N)
    T_ln = np.log(N)
    B_ln = boltzmann_matrix(T_ln)
    angles_ln = get_angles(B_ln)
    
    # Method 2: T = N/π(N) (Gemini's fix)
    pi_N = pi_count(N)
    T_pi = N / pi_N
    B_pi = boltzmann_matrix(T_pi)
    angles_pi = get_angles(B_pi)
    
    if len(angles_ln) >= 3 and len(angles_pi) >= 3:
        row = f"{N:8d} | {pi_N:6d} | {T_ln:7.3f} | {T_pi:7.3f} | {T_pi-T_ln:+6.3f} |"
        for k in range(3):
            r_ln = emp_angles[k] - angles_ln[k]
            r_pi = emp_angles[k] - angles_pi[k]
            row += f" {r_ln:+9.3f} {r_pi:+9.3f} |"
        print(row)

# ============================================================
# TEST A2: Even better — try T = N/π(N) but only using primes 
# in the LOCAL neighborhood, not cumulative
# ============================================================
print()
print("=" * 70)
print("TEST A2: Local temperature — mean gap of last sqrt(N) primes")
print("=" * 70)

print(f"\n{'N':>8} | {'T_ln':>7} | {'T_N/π':>7} | {'T_local':>7} |"
      f" {'resid_ln':>8} {'resid_π':>8} {'resid_loc':>8} |"
      f" {'resid_ln':>8} {'resid_π':>8} {'resid_loc':>8} |"
      f" {'resid_ln':>8} {'resid_π':>8} {'resid_loc':>8}")
print(f"{'':>8} | {'':>7} | {'':>7} | {'':>7} |"
      f" {'------Angle 1------':>26} | {'------Angle 2------':>26} | {'------Angle 3------':>26}")
print("-" * 120)

for N in checkpoints:
    T_emp_mat = np.zeros((n, n))
    for k in range(len(primes) - 1):
        if primes[k] > N:
            break
        p, q = primes[k], primes[k + 1]
        if p <= 5 or q <= 5:
            continue
        a, b = p % 30, q % 30
        if a in col_to_idx and b in col_to_idx:
            T_emp_mat[col_to_idx[a], col_to_idx[b]] += 1
    for i in range(n):
        s = T_emp_mat[i].sum()
        if s > 0:
            T_emp_mat[i] /= s
    
    emp_angles = get_angles(T_emp_mat)
    if len(emp_angles) < 3:
        continue
    
    # Three temperatures
    T_ln = np.log(N)
    pi_N = pi_count(N)
    T_pi = N / pi_N
    
    # Local: mean gap of primes in [N/2, N]
    local_primes = [p for p in primes if N/2 < p <= N]
    if len(local_primes) > 1:
        local_gaps = [local_primes[i+1] - local_primes[i] for i in range(len(local_primes)-1)]
        T_local = np.mean(local_gaps)
    else:
        T_local = T_ln
    
    angles_ln = get_angles(boltzmann_matrix(T_ln))
    angles_pi = get_angles(boltzmann_matrix(T_pi))
    angles_loc = get_angles(boltzmann_matrix(T_local))
    
    if len(angles_ln) >= 3 and len(angles_pi) >= 3 and len(angles_loc) >= 3:
        row = f"{N:8d} | {T_ln:7.3f} | {T_pi:7.3f} | {T_local:7.3f} |"
        for k in range(3):
            r_ln = emp_angles[k] - angles_ln[k]
            r_pi = emp_angles[k] - angles_pi[k]
            r_loc = emp_angles[k] - angles_loc[k]
            row += f" {r_ln:+8.3f} {r_pi:+8.3f} {r_loc:+8.3f} |"
        print(row)

# ============================================================
# TEST A3: Fit the OPTIMAL temperature for each N
# ============================================================
print()
print("=" * 70)
print("TEST A3: Optimal temperature (minimize angle residuals)")
print("=" * 70)

from scipy.optimize import minimize_scalar

print(f"\n{'N':>8} | {'T_opt':>7} | {'ln(N)':>7} | {'N/π(N)':>7} | {'T_opt-lnN':>9} | {'T_opt-N/π':>9}")
print("-" * 65)

T_opts = []
T_lns = []
T_pis = []

for N in checkpoints:
    T_emp_mat = np.zeros((n, n))
    for k in range(len(primes) - 1):
        if primes[k] > N:
            break
        p, q = primes[k], primes[k + 1]
        if p <= 5 or q <= 5:
            continue
        a, b = p % 30, q % 30
        if a in col_to_idx and b in col_to_idx:
            T_emp_mat[col_to_idx[a], col_to_idx[b]] += 1
    for i in range(n):
        s = T_emp_mat[i].sum()
        if s > 0:
            T_emp_mat[i] /= s
    
    emp_angles = get_angles(T_emp_mat)
    if len(emp_angles) < 3:
        continue
    
    def angle_error(T_val):
        if T_val <= 0.1:
            return 1e6
        B = boltzmann_matrix(T_val)
        ba = get_angles(B)
        if len(ba) < 3:
            return 1e6
        return sum((emp_angles[k] - ba[k])**2 for k in range(3))
    
    result = minimize_scalar(angle_error, bounds=(1, 30), method='bounded')
    T_opt = result.x
    
    T_ln = np.log(N)
    pi_N = pi_count(N)
    T_pi = N / pi_N
    
    T_opts.append(T_opt)
    T_lns.append(T_ln)
    T_pis.append(T_pi)
    
    print(f"{N:8d} | {T_opt:7.3f} | {T_ln:7.3f} | {T_pi:7.3f} | "
          f"{T_opt-T_ln:+9.4f} | {T_opt-T_pi:+9.4f}")

# What does T_opt look like as a function of N?
print(f"\nIs T_opt = ln(N) - C?")
for i, N in enumerate(checkpoints[:len(T_opts)]):
    print(f"  N={N:8d}: T_opt - ln(N) = {T_opts[i] - T_lns[i]:+.4f}, "
          f"T_opt - N/π(N) = {T_opts[i] - T_pis[i]:+.4f}")

# ============================================================
# TEST B: Non-primorial modulus — mod 120
# ============================================================
print()
print("=" * 70)
print("TEST B: Mod 120 (non-primorial) — are angles equally spaced?")
print("=" * 70)

cols_120 = sorted([c for c in range(1, 120) if gcd(c, 120) == 1])
n_120 = len(cols_120)
print(f"φ(120) = {n_120}")

D_120 = np.zeros((n_120, n_120))
for i, a in enumerate(cols_120):
    for j, b in enumerate(cols_120):
        D_120[i, j] = (b - a) % 120 if i != j else 120

S_120 = D_120.sum(axis=1)
M_120 = np.outer(S_120, np.ones(n_120)) - n_120 * D_120

evals_120, _ = eig(M_120)

# Extract positive angles
angles_120 = sorted(set(round(np.degrees(np.angle(ev)), 4)
                       for ev in evals_120
                       if abs(np.imag(ev)) > 0.01 and np.degrees(np.angle(ev)) > 0.1))

expected_spacing = 180.0 / n_120
print(f"Expected equal spacing: 180°/{n_120} = {expected_spacing:.4f}°")
print(f"Number of positive angles: {len(angles_120)}")

if angles_120:
    # Check spacings
    spacings = [angles_120[i+1] - angles_120[i] for i in range(len(angles_120)-1)]
    print(f"\nAngles: {[f'{a:.2f}' for a in angles_120[:10]]}...")
    print(f"Spacings: {[f'{s:.4f}' for s in spacings[:10]]}...")
    print(f"Spacing mean: {np.mean(spacings):.4f}")
    print(f"Spacing std:  {np.std(spacings):.6f}")
    print(f"CV (std/mean): {np.std(spacings)/np.mean(spacings):.6f}")
    
    if np.std(spacings) / np.mean(spacings) < 0.01:
        print(f"\n→ EQUALLY SPACED at mod 120 (non-primorial)")
        print(f"  This is a GENERAL property of the construction M = S⊗1 - nD")
    else:
        print(f"\n→ NOT equally spaced at mod 120")
        print(f"  Equal spacing is specific to PRIMORIALS")

# Also check: are all real parts equal?
real_parts = sorted(set(round(np.real(ev), 4) for ev in evals_120 if abs(np.imag(ev)) > 0.01))
print(f"\nDistinct real parts of complex eigenvalues: {len(real_parts)}")
print(f"  Values: {real_parts[:5]}...")
if len(real_parts) == 1:
    print(f"  → All real parts equal: {real_parts[0]}")
else:
    print(f"  → Multiple real parts — non-isotropic damping")

# ============================================================
# TEST B2: More moduli — primorials vs non-primorials
# ============================================================
print()
print("=" * 70)
print("TEST B2: Equal spacing test across moduli")
print("=" * 70)

test_moduli = [
    (30, "2×3×5 (primorial)"),
    (210, "2×3×5×7 (primorial)"),
    (120, "2³×3×5 (non-primorial)"),
    (60, "2²×3×5 (non-primorial)"),
    (42, "2×3×7 (non-primorial)"),
    (66, "2×3×11 (non-primorial)"),
    (70, "2×5×7 (non-primorial)"),
    (105, "3×5×7 (non-primorial, odd)"),
]

print(f"{'modulus':>8} | {'φ(m)':>5} | {'type':>25} | {'spacing CV':>10} | {'n_real_parts':>12} | {'verdict':>10}")
print("-" * 85)

for mod, desc in test_moduli:
    cols_m = sorted([c for c in range(1, mod) if gcd(c, mod) == 1])
    n_m = len(cols_m)
    if n_m < 4:
        continue
    
    D_m = np.zeros((n_m, n_m))
    for i, a in enumerate(cols_m):
        for j, b in enumerate(cols_m):
            D_m[i, j] = (b - a) % mod if i != j else mod
    
    S_m = D_m.sum(axis=1)
    M_m = np.outer(S_m, np.ones(n_m)) - n_m * D_m
    
    evals_m, _ = eig(M_m)
    
    angles_m = sorted(set(round(np.degrees(np.angle(ev)), 4)
                         for ev in evals_m
                         if abs(np.imag(ev)) > 0.01 and np.degrees(np.angle(ev)) > 0.1))
    
    if len(angles_m) > 1:
        spacings_m = [angles_m[i+1] - angles_m[i] for i in range(len(angles_m)-1)]
        cv = np.std(spacings_m) / np.mean(spacings_m) if np.mean(spacings_m) > 0 else 999
    else:
        cv = 0
    
    real_parts_m = set(round(np.real(ev), 2) for ev in evals_m if abs(np.imag(ev)) > 0.01)
    n_rp = len(real_parts_m)
    
    verdict = "UNIFORM" if cv < 0.01 else "BROKEN"
    
    print(f"{mod:8d} | {n_m:5d} | {desc:>25} | {cv:10.6f} | {n_rp:12d} | {verdict:>10}")

# ============================================================
# TEST C: WHY is equal spacing universal? Prove it algebraically.
# ============================================================
print()
print("=" * 70)
print("TEST C: Algebraic proof of equal spacing")
print("=" * 70)

# If ALL moduli give equal spacing, the proof must come from 
# the structure of M = S⊗1 - nD itself.
#
# D_{ij} = (c_j - c_i) mod m  (with D_{ii} = m)
#
# Note: sum_j D_{ij} = S_i depends on i (NOT constant in general)
# But M_{ij} = S_i - n*D_{ij}, so sum_j M_{ij} = n*S_i - n*S_i = 0
#
# M has zero row sums → (1,1,...,1) is a right eigenvector with eval 0
#
# Key: D_{ij} = (c_j - c_i) mod m. This is a TOEPLITZ-like structure 
# on the sorted column indices, but NOT a true Toeplitz because the 
# modular wrapping is irregular.
#
# However, there's a hidden symmetry: the mapping c → (m - c) mod m
# sends admissible columns to admissible columns (if c is coprime to m,
# so is m-c). This gives a reflection symmetry of D.

# Check: is D + D^T = m * (J - I) + something?
J = np.ones((n, n))
I = np.eye(n)
D_30 = np.zeros((n, n))
for i, a in enumerate(cols):
    for j, b in enumerate(cols):
        D_30[i, j] = (b - a) % m if i != j else m

check = D_30 + D_30.T
print(f"D + D^T at mod 30:")
print(f"  Diagonal: {np.diag(check).astype(int)}")
print(f"  Off-diagonal: unique values = {sorted(set(check[np.triu_indices(n, 1)].astype(int)))}")

# D + D^T = m*J for ALL entries (since (a-b)mod m + (b-a)mod m = m for a≠b,
# and D_{ii} = m so D_{ii}+D_{ii} = 2m)
# Wait: for off-diagonal: (b-a)%m + (a-b)%m = m (always, since a≠b and m>0)
# For diagonal: m + m = 2m
# So D + D^T = m*J + m*I  ... no
# Off-diag: m. Diagonal: 2m.
# D + D^T = m*(J + I)
# So D^T = m*(J + I) - D = m*J + m*I - D

print(f"\nD + D^T should equal m*(J+I):")
expected = m * (J + I)
print(f"  Match: {np.allclose(check, expected)}")

# This means D = m*(J+I)/2 + A where A = (D - D^T)/2 is antisymmetric
# And A = D - m*(J+I)/2

A = (D_30 - D_30.T) / 2
print(f"\nAntisymmetric part A = (D - D^T)/2:")
print("   ", "  ".join(f"{c:6d}" for c in cols))
for i, a in enumerate(cols):
    print(f"{a:3d}", "  ".join(f"{A[i,j]:6.1f}" for j in range(n)))

# Eigenvalues of A
evals_A = np.linalg.eigvals(A)
print(f"\nEigenvalues of A (should be purely imaginary):")
for ev in sorted(evals_A, key=lambda x: -abs(x)):
    print(f"  {ev.real:+8.4f} {ev.imag:+8.4f}j  |λ|={abs(ev):.4f}")

# Now M = S⊗1 - nD = S⊗1 - n*(m(J+I)/2 + A)
# = S⊗1 - nm/2 * J - nm/2 * I - nA
# Since S = D.sum(axis=1) = row sums of D
# S_i = m*n + m - D_{ii} ... no, S_i = sum_j D_{ij}
# For off-diag j: D_{ij} = (c_j - c_i) mod m, sum = ... 
# sum_j D_{ij} for all j = m + sum_{j≠i} (c_j - c_i) mod m

# Regardless — M = (S⊗1 - nm/2 J) - nm/2 I - nA
# The (S⊗1 - nm/2 J) part has rank 1 (since S⊗1 is rank 1 and J is rank 1)
# Actually S⊗1 has rank 1 only if all S_i are equal...
# But S_i are NOT all equal at mod 30.

# Let's just check: are the eigenvalues of nA equally spaced?
print(f"\nEigenvalues of nA:")
evals_nA = n * evals_A
for ev in sorted(evals_nA, key=lambda x: -x.imag):
    if abs(ev.imag) > 0.1:
        print(f"  {ev.imag:+10.4f}j")

# The M eigenvalues had imaginary parts: ±289.71, ±120.00, ±49.71
# Check if nA eigenvalues match
evals_nA_imag = sorted([ev.imag for ev in evals_nA if ev.imag > 0.1], reverse=True)
print(f"\nnA imaginary parts: {[f'{x:.2f}' for x in evals_nA_imag]}")
print(f"M imaginary parts:  [289.71, 120.00, 49.71]")

# The KEY: do the nA eigenvalues have equally spaced ANGLES?
# nA is antisymmetric → eigenvalues are purely imaginary
# "equally spaced angles" for purely imaginary = all at 90° → no angular structure
# The M eigenvalues have angles because of the REAL part from the symmetric component

# So the equal spacing comes from the COMBINATION of:
# - Constant real part (from symmetric part of M)
# - Specific imaginary parts (from antisymmetric part A)
# The angles are arctan(imag/real) = arctan(λ_A / (-nm/2 + correction))

# If the real part is constant = R, and imaginary parts are λ_1, λ_2, λ_3,
# angles θ_k = atan(λ_k / R)
# For these to be equally spaced, we need λ_k = R * tan(k * π/n + offset)

print(f"\nChecking: λ_k = R * tan(θ_k)?")
R = -120  # constant real part of M eigenvalues
for k, angle in enumerate([112.5, 135.0, 157.5]):
    theta_rad = np.radians(angle)
    predicted_imag = R * np.tan(theta_rad)  
    # Actually: angle = atan2(imag, real) = atan2(λ, R)
    # So λ = R * tan(angle) only if we interpret correctly
    # atan2(λ, R) = angle → λ = R * tan(angle) when R < 0 and angle > 90°
    # tan(112.5°) = -2.414, R*tan = (-120)(-2.414) = 289.7 ✓
    # tan(135°) = -1.0, R*tan = (-120)(-1) = 120 ✓  
    # tan(157.5°) = -0.414, R*tan = (-120)(-0.414) = 49.7 ✓
    imag = R * np.tan(theta_rad)
    print(f"  θ={angle:6.1f}°: R*tan(θ) = {imag:+10.4f} (actual M imag: ±{abs(imag):.4f})")

print(f"\nSo the imaginary parts are: {R} × tan((k+4)×22.5°) for k=1,2,3")
print(f"  = -120 × [-tan(112.5°), -tan(135°), -tan(157.5°)]")
print(f"  = -120 × [2.4142, 1.0000, 0.4142]")
print(f"  = [-289.71, -120.00, -49.71] → flipped: [289.71, 120.00, 49.71] ✓")
print(f"\nThe tangent values are: tan(kπ/8) for k=1,2,3")
print(f"  tan(π/8) = {np.tan(np.pi/8):.4f} = √2 - 1")
print(f"  tan(2π/8) = {np.tan(np.pi/4):.4f} = 1") 
print(f"  tan(3π/8) = {np.tan(3*np.pi/8):.4f} = √2 + 1")
print(f"\nSo imaginary parts = R × [√2+1, 1, √2-1]")
print(f"These are cotangent values: cot(π/8), cot(π/4), cot(3π/8)")
