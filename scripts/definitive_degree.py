"""
Definitive algebraic degree test.

Strategy: Recompute D_odd eigenvalues at 200-digit precision for m=30 and m=210.
Then PSLQ at 200 dps is unambiguous.

For m=30:  D_odd is 4x4   → eigenvalues at 200 digits: trivial
For m=210: D_odd is 24x24  → eigenvalues at 200 digits: a few seconds
For m=2310: D_odd is 240x240 → mpmath at 200 dps: feasible but slow. Skip for now.
"""
import mpmath
from mpmath import matrix as mp_matrix
mpmath.mp.dps = 200

import math

def coprime_residues(m):
    """Return sorted list of r in [1, m-1] with gcd(r, m) = 1."""
    return sorted(r for r in range(1, m) if math.gcd(r, m) == 1)

def build_D_odd(m):
    """Build D_odd = d_diff - d_sum for primorial m at current mpmath precision."""
    res = coprime_residues(m)
    N = len(res)
    assert N % 2 == 0
    half = N // 2
    
    # Build full D_sym first
    D = mp_matrix(N, N)
    for i in range(N):
        for j in range(N):
            diff = abs(res[i] - res[j])
            D[i, j] = min(diff, m - diff)
    
    # Block decomposition: pair residues r and m-r
    # For primorial m > 2, residues come in pairs (r, m-r).
    # Sort residues into first-half (r < m/2) and second-half (r > m/2)
    first_half = [r for r in res if r < m / 2]
    second_half = [r for r in res if r > m / 2]
    first_half.sort()
    second_half.sort()
    
    # Reorder: first_half then second_half
    ordered = first_half + second_half
    idx_map = {r: i for i, r in enumerate(res)}
    
    # Build reordered D
    D_reord = mp_matrix(N, N)
    for i in range(N):
        for j in range(N):
            ri, rj = ordered[i], ordered[j]
            D_reord[i, j] = D[idx_map[ri], idx_map[rj]]
    
    # Extract blocks
    A = D_reord[:half, :half]
    B = D_reord[:half, half:]
    # D_even = A + B, D_odd = A - B
    D_odd = mp_matrix(half, half)
    for i in range(half):
        for j in range(half):
            D_odd[i, j] = A[i, j] - B[i, j]
    
    return D_odd

print("=== Computing D_odd eigenvalues at 200-digit precision ===\n")

# m = 30
print("--- m = 30 (D_odd is 4x4) ---")
D30 = build_D_odd(30)
print(f"D_odd(30) = ")
for i in range(D30.rows):
    row = [int(D30[i,j]) for j in range(D30.cols)]
    print(f"  {row}")

eigs30_vals, _ = mpmath.eigsy(D30)
eigs30 = sorted(eigs30_vals, key=lambda x: abs(x))
print(f"\nEigenvalues of D_odd(30) [200-digit]:")
for e in eigs30:
    print(f"  {mpmath.nstr(e, 60)}")

L30 = eigs30[0]  # smallest magnitude = closest to 0

# Verify CharPoly
cp_val = L30**4 + 28*L30**3 + 144*L30**2 + 224*L30 + 96
print(f"\nCharPoly(L(30)) = {mpmath.nstr(cp_val, 10)}")

# Now DEFINITIVE PSLQ for L(30)
print("\n=== PSLQ for L(30) over Q ===")
for deg in range(1, 7):
    vec = [L30**k for k in range(deg + 1)]
    rel = mpmath.pslq(vec, maxcoeff=10**8, maxsteps=10000)
    if rel is not None:
        res = sum(c * L30**k for k, c in enumerate(rel))
        print(f"  Degree {deg}: {rel}")
        print(f"    Residual: {mpmath.nstr(res, 10)}")
        if abs(res) < mpmath.mpf('1e-100'):
            print(f"    *** GENUINE (residual << 1e-100) ***")
            break
        else:
            print(f"    *** SPURIOUS (residual > 1e-100) ***")

# delta(30) = L(30) + 1/sqrt(2)
delta30 = L30 + 1/mpmath.sqrt(2)
print(f"\ndelta(30) = {mpmath.nstr(delta30, 60)}")

print("\n=== PSLQ for delta(30) over Q ===")
for deg in range(1, 13):
    vec = [delta30**k for k in range(deg + 1)]
    rel = mpmath.pslq(vec, maxcoeff=10**8, maxsteps=10000)
    if rel is not None:
        res = sum(c * delta30**k for k, c in enumerate(rel))
        print(f"  Degree {deg}: {rel}")
        print(f"    Residual: {mpmath.nstr(res, 10)}")
        if abs(res) < mpmath.mpf('1e-100'):
            print(f"    *** GENUINE ***")
            break
        else:
            print(f"    *** SPURIOUS ***")

print("\n=== PSLQ for delta(30) over Q(sqrt(2)) ===")
s2 = mpmath.sqrt(2)
for deg in range(1, 7):
    vec = []
    for k in range(deg + 1):
        vec.append(delta30**k)
    for k in range(deg + 1):
        vec.append(s2 * delta30**k)
    rel = mpmath.pslq(vec, maxcoeff=10**8, maxsteps=10000)
    if rel is not None:
        n = deg + 1
        rp = rel[:n]
        ip = rel[n:]
        res = sum(rp[k] * delta30**k for k in range(n)) + sum(ip[k] * s2 * delta30**k for k in range(n))
        print(f"  Degree {deg} over Q(sqrt(2)): Q-part={rp}, sqrt2-part={ip}")
        print(f"    Residual: {mpmath.nstr(res, 10)}")
        if abs(res) < mpmath.mpf('1e-100'):
            print(f"    *** GENUINE ***")
            break
        else:
            print(f"    *** SPURIOUS ***")

# ============ m = 210 ============
print("\n\n--- m = 210 (D_odd is 24x24) ---")
D210 = build_D_odd(210)
print(f"D_odd(210) is {D210.rows}x{D210.cols}")

eigs210_vals, _ = mpmath.eigsy(D210)
eigs210 = sorted(eigs210_vals, key=lambda x: abs(x))
L210 = eigs210[0]
delta210 = L210 + 1/mpmath.sqrt(2)
print(f"L(210) = {mpmath.nstr(L210, 60)}")
print(f"delta(210) = {mpmath.nstr(delta210, 60)}")

print("\n=== PSLQ for L(210) over Q ===")
for deg in range(1, 25):
    vec = [L210**k for k in range(deg + 1)]
    rel = mpmath.pslq(vec, maxcoeff=10**6, maxsteps=10000)
    if rel is not None:
        res = sum(c * L210**k for k, c in enumerate(rel))
        print(f"  Degree {deg}: residual = {mpmath.nstr(res, 10)}")
        if abs(res) < mpmath.mpf('1e-100'):
            print(f"    *** GENUINE — coeffs = {rel} ***")
            break
        else:
            print(f"    *** SPURIOUS ***")

print("\n=== PSLQ for delta(210) over Q(sqrt(2)) ===")
for deg in range(1, 13):
    vec = []
    for k in range(deg + 1):
        vec.append(delta210**k)
    for k in range(deg + 1):
        vec.append(s2 * delta210**k)
    rel = mpmath.pslq(vec, maxcoeff=10**6, maxsteps=10000)
    if rel is not None:
        n = deg + 1
        rp = rel[:n]
        ip = rel[n:]
        res = sum(rp[k] * delta210**k for k in range(n)) + sum(ip[k] * s2 * delta210**k for k in range(n))
        print(f"  Degree {deg} over Q(sqrt(2)): residual = {mpmath.nstr(res, 10)}")
        if abs(res) < mpmath.mpf('1e-100'):
            print(f"    *** GENUINE ***")
            print(f"    Q-part={rp}, sqrt2-part={ip}")
            break
        else:
            print(f"    *** SPURIOUS ***")
