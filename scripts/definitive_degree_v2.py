"""
Definitive algebraic degree test v2.

FIXED: second_half ordering must match first_half pairing (r <-> m-r).
D_odd = A - B should be symmetric when ordering is correct.
"""
import mpmath
from mpmath import matrix as mp_matrix
mpmath.mp.dps = 200

import math

def coprime_residues(m):
    return sorted(r for r in range(1, m) if math.gcd(r, m) == 1)

def build_D_odd(m):
    """Build D_odd = A - B correctly: second_half matches first_half pairing."""
    res = coprime_residues(m)
    N = len(res)
    half = N // 2
    
    # Build full D_sym
    D = {}
    for r in res:
        for s in res:
            diff = abs(r - s)
            D[(r,s)] = min(diff, m - diff)
    
    # Pair residues: first_half (r < m/2), second_half = [m-r for r in first_half], same order
    first_half = sorted(r for r in res if r < m / 2)
    second_half = [m - r for r in first_half]  # MATCHED pair ordering
    
    # Build blocks
    A = mp_matrix(half, half)
    B = mp_matrix(half, half)
    for i in range(half):
        for j in range(half):
            A[i,j] = D[(first_half[i], first_half[j])]
            B[i,j] = D[(first_half[i], second_half[j])]
    
    D_odd = A - B
    
    # Verify symmetry
    is_sym = True
    for i in range(half):
        for j in range(half):
            if D_odd[i,j] != D_odd[j,i]:
                is_sym = False
                break
    print(f"  D_odd({m}) is {half}x{half}, symmetric={is_sym}")
    
    return D_odd

print("=== Computing D_odd eigenvalues at 200-digit precision ===\n")

# ===== m = 30 =====
print("--- m = 30 ---")
D30 = build_D_odd(30)
print(f"  D_odd(30) =")
for i in range(D30.rows):
    row = [int(D30[i,j]) for j in range(D30.cols)]
    print(f"    {row}")

eigs30, _ = mpmath.eigsy(D30)
eigs30 = sorted(eigs30, key=lambda x: abs(x))
print(f"\n  Eigenvalues (sorted by |lambda|):")
for e in eigs30:
    print(f"    {mpmath.nstr(e, 60)}")

# The eigenvalue closest to -1/sqrt(2)
inv_sqrt2 = -1/mpmath.sqrt(2)
L30 = min(eigs30, key=lambda e: abs(e - inv_sqrt2))
delta30 = L30 - inv_sqrt2
print(f"\n  L(30) closest to -1/sqrt(2): {mpmath.nstr(L30, 60)}")
print(f"  delta(30) = {mpmath.nstr(delta30, 30)}")

# CharPoly verification
cp_val = L30**4 + 28*L30**3 + 144*L30**2 + 224*L30 + 96
print(f"  CharPoly at L(30): {mpmath.nstr(cp_val, 10)}")

# Compute actual CharPoly using det(D - lambda*I) symbolically
# For 4x4, just print the known one
print(f"  Known CharPoly: x^4 + 28x^3 + 144x^2 + 224x + 96")

# PSLQ for L(30) over Q
print("\n  PSLQ for L(30) over Q:")
for deg in range(1, 7):
    vec = [L30**k for k in range(deg + 1)]
    rel = mpmath.pslq(vec, maxcoeff=10**8, maxsteps=10000)
    if rel is not None:
        res = sum(c * L30**k for k, c in enumerate(rel))
        genuine = abs(res) < mpmath.mpf('1e-100')
        print(f"    Degree {deg}: {rel}, res={mpmath.nstr(res, 8)}, {'GENUINE' if genuine else 'SPURIOUS'}")
        if genuine:
            break

# PSLQ for delta(30) over Q
print(f"\n  PSLQ for delta(30) over Q:")
for deg in range(1, 13):
    vec = [delta30**k for k in range(deg + 1)]
    rel = mpmath.pslq(vec, maxcoeff=10**8, maxsteps=10000)
    if rel is not None:
        res = sum(c * delta30**k for k, c in enumerate(rel))
        genuine = abs(res) < mpmath.mpf('1e-100')
        print(f"    Degree {deg}: {rel}, res={mpmath.nstr(res, 8)}, {'GENUINE' if genuine else 'SPURIOUS'}")
        if genuine:
            break

# PSLQ for delta(30) over Q(sqrt(2))
print(f"\n  PSLQ for delta(30) over Q(sqrt(2)):")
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
        rp, ip = rel[:n], rel[n:]
        res = sum(rp[k] * delta30**k for k in range(n)) + sum(ip[k] * s2 * delta30**k for k in range(n))
        genuine = abs(res) < mpmath.mpf('1e-100')
        print(f"    Degree {deg}: Q-part={rp}, sqrt2-part={ip}")
        print(f"      res={mpmath.nstr(res, 8)}, {'GENUINE' if genuine else 'SPURIOUS'}")
        if genuine:
            break

# ===== m = 210 =====
print("\n\n--- m = 210 (D_odd is 24x24) ---")
D210 = build_D_odd(210)

eigs210, _ = mpmath.eigsy(D210)
L210 = min(eigs210, key=lambda e: abs(e - inv_sqrt2))
delta210 = L210 - inv_sqrt2
print(f"  L(210) = {mpmath.nstr(L210, 60)}")
print(f"  delta(210) = {mpmath.nstr(delta210, 30)}")

# Verify L(210) is a root — compute CharPoly via det(D - lambda*I)
# Use Berkowitz or just evaluate polynomial from eigenvalues
print(f"  (Skipping full CharPoly computation — using PSLQ instead)")

# PSLQ for L(210) over Q — expect degree ≤ 24
print(f"\n  PSLQ for L(210) over Q:")
for deg in range(1, 25):
    vec = [L210**k for k in range(deg + 1)]
    rel = mpmath.pslq(vec, maxcoeff=10**6, maxsteps=10000)
    if rel is not None:
        res = sum(c * L210**k for k, c in enumerate(rel))
        genuine = abs(res) < mpmath.mpf('1e-100')
        status = 'GENUINE' if genuine else 'SPURIOUS'
        print(f"    Degree {deg}: res={mpmath.nstr(res, 8)}, {status}")
        if genuine:
            # Check if these match CharPoly coefficients
            print(f"      coeffs = {rel}")
            break
    
print(f"\n  PSLQ for delta(210) over Q(sqrt(2)):")
for deg in range(1, 13):
    vec = []
    for k in range(deg + 1):
        vec.append(delta210**k)
    for k in range(deg + 1):
        vec.append(s2 * delta210**k)
    rel = mpmath.pslq(vec, maxcoeff=10**6, maxsteps=10000)
    if rel is not None:
        n = deg + 1
        rp, ip = rel[:n], rel[n:]
        res = sum(rp[k] * delta210**k for k in range(n)) + sum(ip[k] * s2 * delta210**k for k in range(n))
        genuine = abs(res) < mpmath.mpf('1e-100')
        status = 'GENUINE' if genuine else 'SPURIOUS'
        print(f"    Degree {deg}: res={mpmath.nstr(res, 8)}, {status}")
        if genuine:
            print(f"      Q-part={rp}, sqrt2-part={ip}")
            break
