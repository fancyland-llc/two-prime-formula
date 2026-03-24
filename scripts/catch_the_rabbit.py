"""
CATCH THE RABBIT: What are the limiting eigenvalue angles?
==========================================================

Gemini claims: as T→∞, Boltzmann matrix W → J/n - (1/nT)D + ...,
so the non-trivial eigenvalue angles converge to eigenvalues of the 
restricted distance matrix D.

Other Claude claims: need N > 10^6 to distinguish Boltzmann artifacts 
from number-theoretic content.

Let's compute EVERYTHING and see who's right.

KEY SUBTLETY: The forward distance d(a,b) = (b-a) mod 30 is NOT symmetric.
d(1,7) = 6 but d(7,1) = 24. So D is not symmetric, and Gemini's 
decomposition needs checking.
"""

import numpy as np
from scipy.linalg import eig
from math import gcd

# ============================================================
# SETUP
# ============================================================
cols_30 = [1, 7, 11, 13, 17, 19, 23, 29]
n = len(cols_30)
m = 30

# Forward distance matrix (NOT symmetric)
D = np.zeros((n, n))
for i, a in enumerate(cols_30):
    for j, b in enumerate(cols_30):
        if i == j:
            D[i, j] = m  # self-loop distance = full period
        else:
            D[i, j] = (b - a) % m

print("Forward Distance Matrix D:")
print("   ", "  ".join(f"{c:4d}" for c in cols_30))
for i, a in enumerate(cols_30):
    print(f"{a:3d}", "  ".join(f"{D[i,j]:4.0f}" for j in range(n)))

# Row means
mu = D.mean(axis=1)
print(f"\nRow means μ_i: {mu.round(2)}")
print(f"  Range: [{mu.min():.2f}, {mu.max():.2f}]")
print(f"  All equal? {np.allclose(mu, mu[0])}")

# ============================================================
# TEST 1: Eigenvalues of D itself
# ============================================================
print()
print("=" * 70)
print("TEST 1: Eigenvalues of the forward distance matrix D")
print("=" * 70)

evals_D, evecs_D = eig(D)
evals_D_sorted = sorted(evals_D, key=lambda x: -abs(x))

print(f"\n{'#':>3} | {'Real':>10} | {'Imag':>10} | {'|λ|':>8} | {'angle°':>8}")
for i, ev in enumerate(evals_D_sorted):
    angle = np.degrees(np.arctan2(np.imag(ev), np.real(ev)))
    print(f"{i:3d} | {np.real(ev):10.4f} | {np.imag(ev):10.4f} | "
          f"{abs(ev):8.4f} | {angle:8.2f}")

D_angles = sorted([np.degrees(np.angle(ev)) for ev in evals_D_sorted 
                    if abs(np.imag(ev)) > 0.01])
print(f"\nComplex eigenvalue angles of D: "
      f"{[f'{a:.2f}' for a in D_angles]}")

# ============================================================
# TEST 2: Boltzmann matrix eigenvalue angles as T → large
# ============================================================
print()
print("=" * 70)
print("TEST 2: Boltzmann eigenvalue angles vs T")
print("=" * 70)

def boltzmann_matrix(T):
    B = np.zeros((n, n))
    for i, a in enumerate(cols_30):
        for j, b in enumerate(cols_30):
            d = (b - a) % m if i != j else m
            B[i, j] = np.exp(-d / T)
        B[i] /= B[i].sum()
    return B

def get_angles(M):
    """Return positive conjugate-pair angles sorted ascending."""
    evals = np.linalg.eigvals(M)
    angles = []
    for ev in evals:
        if abs(ev.imag) > 1e-10:
            angle = np.degrees(np.angle(ev))
            if angle > 0:
                angles.append(angle)
    return sorted(set(round(a, 4) for a in angles))

print(f"{'T':>10} | {'Angle1':>8} | {'Angle2':>8} | {'Angle3':>8}")
print("-" * 45)

boltz_angle_series = {}
for T in [1, 2, 3, 5, 8, 10, 12, 15, 20, 50, 100, 500, 1000, 5000, 10000, 100000]:
    B = boltzmann_matrix(T)
    angles = get_angles(B)
    if len(angles) >= 3:
        print(f"{T:10.0f} | {angles[0]:8.3f} | {angles[1]:8.3f} | {angles[2]:8.3f}")
        boltz_angle_series[T] = angles

# ============================================================
# TEST 3: EXACT T→∞ limit via first-order expansion
# ============================================================
print()
print("=" * 70)
print("TEST 3: Exact T→∞ limit (first-order expansion)")
print("=" * 70)

# As T→∞: exp(-d/T) ≈ 1 - d/T
# W_{ij} = (1 - d_{ij}/T) / Σ_k (1 - d_{ik}/T)
#         = (1 - d_{ij}/T) / (n - S_i/T)  where S_i = Σ_k d_{ik}
#         ≈ (1/n)(1 - d_{ij}/T)(1 + S_i/(nT))
#         ≈ 1/n + (1/(n²T))(S_i - n·d_{ij}) + O(1/T²)
#
# So W ≈ J/n + (1/(n²T)) · M  where M_{ij} = S_i - n·d_{ij}
#
# The non-trivial eigenvalues of W are (1/(n²T)) × eigenvalues of M
# projected onto the complement of the all-ones vector.
# The ANGLES of these eigenvalues are exactly the angles of the 
# eigenvalues of M.

S = D.sum(axis=1)  # Row sums of D
print(f"Row sums S_i: {S.astype(int)}")

M = np.outer(S, np.ones(n)) - n * D
print(f"\nPerturbation matrix M = S⊗1 - nD:")
print("   ", "  ".join(f"{c:6d}" for c in cols_30))
for i, a in enumerate(cols_30):
    print(f"{a:3d}", "  ".join(f"{M[i,j]:6.1f}" for j in range(n)))

evals_M, _ = eig(M)
evals_M_sorted = sorted(evals_M, key=lambda x: -abs(x))

print(f"\nEigenvalues of M:")
print(f"{'#':>3} | {'Real':>10} | {'Imag':>10} | {'|λ|':>8} | {'angle°':>8}")
for i, ev in enumerate(evals_M_sorted):
    angle = np.degrees(np.angle(ev))
    print(f"{i:3d} | {np.real(ev):10.4f} | {np.imag(ev):10.4f} | "
          f"{abs(ev):8.4f} | {angle:8.2f}")

M_angles = sorted([np.degrees(np.angle(ev)) for ev in evals_M_sorted 
                    if abs(np.imag(ev)) > 0.01 and np.degrees(np.angle(ev)) > 0])

print(f"\nLIMITING ANGLES from M:")
print(f"  {[f'{a:.2f}' for a in M_angles]}")
print(f"\nBoltzmann at T=100000:")
big_T_angles = boltz_angle_series.get(100000, [])
print(f"  {[f'{a:.2f}' for a in big_T_angles]}")
print(f"\nBoltzmann at T=ln(200000)=12.2:")
mid_T_angles = get_angles(boltzmann_matrix(np.log(200000)))
print(f"  {[f'{a:.2f}' for a in mid_T_angles]}")

# ============================================================
# TEST 4: Where do the limiting angles come from STRUCTURALLY?
# ============================================================
print()
print("=" * 70)
print("TEST 4: Structural decomposition of the limiting angles")
print("=" * 70)

# The distance matrix D on (Z/30Z)* has d_{ij} = (b_j - a_i) mod 30.
# This is an ADDITIVE operation on a MULTIPLICATIVE group.
# 
# If the columns were equally spaced (like Z/8), D would be circulant
# and eigenvalue angles would be multiples of 360°/8 = 45°.
# But the columns are IRREGULARLY spaced: gaps are 6,4,2,4,2,4,6,2.
#
# The irregular spacing breaks the circulant structure.

gaps = [(cols_30[(i+1)%n] - cols_30[i]) % m for i in range(n)]
print(f"Column gaps: {gaps}")
print(f"  Sum: {sum(gaps)} (should be 30)")

# The transition matrix is "almost circulant" — each row is a shifted
# version, but shifted by different amounts because the columns are
# irregularly spaced.

# Key question: is the eigenvalue structure explained by the 
# embedding of the 8 columns in Z/30?

# Consider the DFT of the column positions themselves:
col_positions = np.array(cols_30, dtype=float)
print(f"\nColumn positions in Z/30: {cols_30}")

# The "additive" characters of Z/30 evaluated at the column positions:
print(f"\nAdditive characters of Z/30 at admissible columns:")
print(f"  e^(2πi·k·c/30) for k = 0..29, c ∈ cols")
for k in range(15):
    vals = [np.exp(2j * np.pi * k * c / 30) for c in cols_30]
    angles_k = [np.degrees(np.angle(v)) for v in vals]
    mean_val = np.mean(vals)
    if abs(mean_val) > 0.1:
        print(f"  k={k:2d}: mean = {mean_val:.4f}, "
              f"|mean| = {abs(mean_val):.4f}, "
              f"angle = {np.degrees(np.angle(mean_val)):.1f}°")

# The REAL structure: the distance matrix in the Boltzmann model
# uses d(a,b) = (b-a) mod 30. This is a CONVOLUTION on Z/30 
# restricted to the admissible subset.
# 
# On full Z/30, the convolution diagonalizes to the DFT.
# On the SUBSET (Z/30Z)*, the restriction creates mixing between
# different Fourier modes. The 126° and 155° angles arise from
# this mode mixing.

# ============================================================
# TEST 5: Mode mixing — which additive characters mix?
# ============================================================
print()
print("=" * 70)
print("TEST 5: Mode mixing from additive characters on (Z/30Z)*")
print("=" * 70)

# Build the restriction operator: 30-dim DFT → 8-dim admissible subset
# The matrix R has R_{i,k} = exp(2πi·k·c_i/30) / √8
R = np.zeros((n, m), dtype=complex)
for i, c in enumerate(cols_30):
    for k in range(m):
        R[i, k] = np.exp(2j * np.pi * k * c / m) / np.sqrt(n)

# The distance operator on Z/30 for the function f(x) → f(x+1) 
# has Fourier eigenvalues exp(2πik/30).
# The RESTRICTED distance operator on (Z/30Z)* is R @ diag(λ_k) @ R^{-1}
# (pseudo-inverse since R is not square)

# Actually, let's just check: do the M eigenvalues correspond to
# specific mixtures of additive characters?

# Eigenvectors of M:
evals_M2, evecs_M2 = eig(M)
# Sort by |eigenvalue|
order = np.argsort(-np.abs(evals_M2))
evals_M2 = evals_M2[order]
evecs_M2 = evecs_M2[:, order]

# For each eigenvector of M, project onto multiplicative characters
# Characters of (Z/30Z)* ≅ Z/2 × Z/4
# χ_1: trivial
# χ_2: the Z/2 from Z/3* (Legendre symbol mod 3)
# χ_3: the Z/4 from Z/5* (character of order 4 mod 5)
# etc.

# Build multiplicative characters
def chi_mod3(n):
    """Legendre symbol mod 3."""
    r = n % 3
    return {1: 1, 2: -1, 0: 0}[r]

def chi_mod5_order4(n):
    """Character of order 4 mod 5. Generator: 2 → i."""
    r = n % 5
    return {1: 1, 2: 1j, 3: -1j, 4: -1, 0: 0}[r]

def chi_mod5_order2(n):
    """Character of order 2 mod 5 (Legendre)."""
    r = n % 5
    return {1: 1, 2: -1, 3: -1, 4: 1, 0: 0}[r]

# The 8 characters of (Z/30Z)* = products of characters mod 3 and mod 5
# and mod 2 (trivial):
# χ_0: trivial
# χ_1: χ₃  (order 2)
# χ_2: χ₅² (order 2) 
# χ_3: χ₃·χ₅² (order 2)
# χ_4: χ₅  (order 4)
# χ_5: χ₃·χ₅ (order 4)
# χ_6: χ₅³ = conjugate of χ₅ (order 4)
# χ_7: χ₃·χ₅³ (order 4)

characters = {}
for c in cols_30:
    c3 = chi_mod3(c)
    c5_4 = chi_mod5_order4(c)
    c5_2 = chi_mod5_order2(c)
    characters[c] = {
        'χ0': 1,
        'χ1(mod3)': c3,
        'χ2(mod5²)': c5_2,
        'χ3(mod3·5²)': c3 * c5_2,
        'χ4(mod5)': c5_4,
        'χ5(mod3·5)': c3 * c5_4,
        'χ6(mod5³)': np.conj(c5_4),
        'χ7(mod3·5³)': c3 * np.conj(c5_4),
    }

# Build character matrix
chi_names = ['χ0', 'χ1(mod3)', 'χ2(mod5²)', 'χ3(mod3·5²)', 
             'χ4(mod5)', 'χ5(mod3·5)', 'χ6(mod5³)', 'χ7(mod3·5³)']
Chi = np.zeros((n, n), dtype=complex)
for j, name in enumerate(chi_names):
    for i, c in enumerate(cols_30):
        Chi[i, j] = characters[c][name]

print("Character table of (Z/30Z)*:")
print(f"{'col':>4}", "  ".join(f"{name:>12}" for name in chi_names))
for i, c in enumerate(cols_30):
    vals = [characters[c][name] for name in chi_names]
    print(f"{c:4d}", "  ".join(f"{v:12.4f}" if isinstance(v, float) or np.isreal(v)
                               else f"{v.real:+.2f}{v.imag:+.2f}j" for v in vals))

# Project eigenvectors of M onto character basis
print(f"\nProjection of M eigenvectors onto character basis:")
print(f"{'eval':>14} | {'angle':>8} | dominant characters")
print("-" * 65)
Chi_inv = np.linalg.pinv(Chi)
for j in range(n):
    ev = evals_M2[j]
    vec = evecs_M2[:, j]
    # Project
    coeffs = Chi_inv @ vec
    coeffs_norm = np.abs(coeffs) / np.sum(np.abs(coeffs))
    angle = np.degrees(np.angle(ev))
    
    # Find dominant characters
    dominant = [(chi_names[k], coeffs_norm[k]) for k in range(n)]
    dominant.sort(key=lambda x: -x[1])
    top = ", ".join(f"{name}({weight:.2f})" for name, weight in dominant[:3])
    
    print(f"{ev.real:+8.2f}{ev.imag:+6.2f}j | {angle:8.2f} | {top}")

# ============================================================
# TEST 6: Empirical vs Boltzmann vs T→∞ limit at many N values
# ============================================================
print()
print("=" * 70)
print("TEST 6: Angle residual (empirical - Boltzmann) vs N")
print("=" * 70)

LIMIT = 500000
sieve = [True] * LIMIT
sieve[0] = sieve[1] = False
for x in range(2, int(LIMIT**0.5) + 1):
    if sieve[x]:
        for i in range(x*x, LIMIT, x):
            sieve[i] = False
primes = [i for i in range(2, LIMIT) if sieve[i]]

col_to_idx = {c: i for i, c in enumerate(cols_30)}

checkpoints = [2000, 5000, 10000, 20000, 50000, 100000, 200000, 500000]
print(f"{'N':>8} | {'T=lnN':>6} | " + 
      " | ".join(f"{'emp':>7} {'boltz':>7} {'resid':>7}" for _ in range(3)))
print(f"{'':>8} | {'':>6} | " + 
      " | ".join(f"{'-----Angle ' + str(k+1) + '-----':>23}" for k in range(3)))
print("-" * 95)

residuals = {1: [], 2: [], 3: []}
N_vals = []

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
    
    # Boltzmann at T = ln(N)
    T_val = np.log(N)
    B = boltzmann_matrix(T_val)
    boltz_angles = get_angles(B)
    
    if len(emp_angles) >= 3 and len(boltz_angles) >= 3:
        N_vals.append(N)
        row = f"{N:8d} | {T_val:6.2f} | "
        for k in range(3):
            res = emp_angles[k] - boltz_angles[k]
            residuals[k + 1].append(res)
            row += f"{emp_angles[k]:7.2f} {boltz_angles[k]:7.2f} {res:+7.2f} | "
        print(row)

# Also show the T→∞ limiting angles
M_pos_angles = sorted([np.degrees(np.angle(ev)) for ev in evals_M2 
                        if abs(np.imag(ev)) > 0.01 and np.degrees(np.angle(ev)) > 0])
print(f"\nT→∞ limiting angles (from M): {[f'{a:.2f}' for a in M_pos_angles]}")

# Compute distance of empirical angles from the M-limit
print(f"\nResidual (empirical - T→∞ limit):")
print(f"{'N':>8} | {'Angle1 resid':>12} | {'Angle2 resid':>12} | {'Angle3 resid':>12}")
for i, N in enumerate(N_vals):
    # Re-extract emp angles
    T_emp2 = np.zeros((n, n))
    for k in range(len(primes) - 1):
        if primes[k] > N:
            break
        p, q = primes[k], primes[k + 1]
        if p <= 5 or q <= 5:
            continue
        a, b = p % 30, q % 30
        if a in col_to_idx and b in col_to_idx:
            T_emp2[col_to_idx[a], col_to_idx[b]] += 1
    for r in range(n):
        s = T_emp2[r].sum()
        if s > 0:
            T_emp2[r] /= s
    emp_a = get_angles(T_emp2)
    if len(emp_a) >= 3 and len(M_pos_angles) >= 3:
        resids = [emp_a[k] - M_pos_angles[k] for k in range(3)]
        print(f"{N:8d} | {resids[0]:+12.4f} | {resids[1]:+12.4f} | {resids[2]:+12.4f}")

# ============================================================
# TEST 7: Extend to mod 210
# ============================================================
print()
print("=" * 70)
print("TEST 7: Distance matrix eigenvalue angles at mod 210")
print("=" * 70)

cols_210 = sorted([r for r in range(210) if gcd(r, 210) == 1])
n_210 = len(cols_210)
print(f"φ(210) = {n_210}")

# Build distance matrix at mod 210
D_210 = np.zeros((n_210, n_210))
for i, a in enumerate(cols_210):
    for j, b in enumerate(cols_210):
        if i == j:
            D_210[i, j] = 210
        else:
            D_210[i, j] = (b - a) % 210

# Row sums
S_210 = D_210.sum(axis=1)

# Perturbation matrix M
M_210 = np.outer(S_210, np.ones(n_210)) - n_210 * D_210

evals_210, _ = eig(M_210)
evals_210_sorted = sorted(evals_210, key=lambda x: -abs(x))

# Extract unique positive angles
angles_210 = sorted(set(round(np.degrees(np.angle(ev)), 2) 
                       for ev in evals_210_sorted 
                       if abs(np.imag(ev)) > 0.01 and np.degrees(np.angle(ev)) > 0))

print(f"Number of eigenvalues: {n_210}")
print(f"Number of conjugate pairs: {len(angles_210)}")
print(f"\nLimiting angles at mod 210 (from M):")
for i, a in enumerate(angles_210):
    print(f"  {i+1:3d}: {a:8.2f}°")

# Dirichlet character angles for (Z/210Z)* ≅ Z/2 × Z/4 × Z/2 × Z/6
# (from Z/3* ≅ Z/2, Z/5* ≅ Z/4, Z/7* ≅ Z/6, Z/2* trivial)
# Character angles: multiples of 360/2=180, 360/4=90, 360/6=60
dirichlet_angles = set()
for a in [0, 180]:  # Z/2
    for b in [0, 90, 180, 270]:  # Z/4
        for c in [0, 60, 120, 180, 240, 300]:  # Z/6
            combined = (a + b + c) % 360
            if combined > 180:
                combined -= 360
            dirichlet_angles.add(abs(combined))
dirichlet_angles = sorted(dirichlet_angles)
print(f"\nDirichlet character angles: {[f'{a:.0f}°' for a in dirichlet_angles if a > 0 and a <= 180]}")

# How many of the M-angles match Dirichlet angles?
matched = 0
unmatched_angles = []
for a in angles_210:
    min_dist = min(abs(a - da) for da in dirichlet_angles if da > 0)
    if min_dist < 2.0:
        matched += 1
    else:
        unmatched_angles.append((a, min_dist))

print(f"\nAngles matching Dirichlet (within 2°): {matched}/{len(angles_210)}")
print(f"Non-Dirichlet angles: {len(unmatched_angles)}")
if unmatched_angles:
    print(f"First 10 non-Dirichlet angles:")
    for a, d in unmatched_angles[:10]:
        print(f"  {a:8.2f}° (nearest Dirichlet: {d:.2f}° away)")

# ============================================================
# FINAL SYNTHESIS
# ============================================================
print()
print("=" * 70)
print("SYNTHESIS")
print("=" * 70)

print(f"""
T→∞ limiting angles at mod 30: {[f'{a:.2f}°' for a in M_pos_angles]}
Boltzmann at T=12 (N≈200k):    {[f'{a:.2f}°' for a in get_angles(boltzmann_matrix(12))]}
Empirical at N=500k:            {[f'{a:.2f}°' for a in get_angles(T_emp)]}

The limiting angles come from the perturbation matrix M = S⊗1 - nD,
where D is the forward distance matrix on (Z/30Z)*.

M encodes how the ADDITIVE distance metric interacts with the 
MULTIPLICATIVE selection of admissible residues.
""")
