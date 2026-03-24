"""
theorem_A_solve.py — Exact algebraic investigation of max eigenvalue of D_odd

QUESTION: Does max(eigenvalue(D_odd(m))) converge to -1/sqrt(2), 
or does it freeze at an algebraic constant set by D_odd(210)?

APPROACH:
1. Build D_odd exactly (integer matrices) for m=30, 210, 2310, 30030
2. Compare max eigenvalues to 15+ decimal places
3. Check if m=210 value == m=2310 value == m=30030 value EXACTLY
4. If frozen: compute characteristic polynomial of D_odd(210) symbolically
5. Find the minimal polynomial of the max eigenvalue
6. Determine if it has a closed form

Author: Antonio P. Matos / Fancyland LLC
"""

import numpy as np
from math import gcd
import time
import sys

# =============================================================
# STEP 1: High-precision eigenvalue comparison
# =============================================================
print("=" * 70)
print("STEP 1: HIGH-PRECISION EIGENVALUE COMPARISON")
print("=" * 70)

def build_D_odd_integer(m):
    """Build D_odd as exact integer matrix."""
    coprimes = [x for x in range(1, m) if gcd(x, m) == 1]
    pairs = [a for a in coprimes if a < m - a]
    n = len(pairs)
    reps = np.array(pairs, dtype=np.int64)
    
    ai = reps[:, None]
    aj = reps[None, :]
    diff = np.abs(ai - aj)
    d_diff = np.minimum(diff, m - diff)
    s = ai + aj
    s_mod = np.where(s >= m, s - m, s)
    d_sum = np.minimum(s_mod, m - s_mod)
    
    D_odd = (d_diff - d_sum).astype(np.int64)
    return D_odd, n, pairs

# Compute with numpy float64 first
for m in [30, 210, 2310, 30030]:
    D_odd, n, pairs = build_D_odd_integer(m)
    evals = np.linalg.eigvalsh(D_odd.astype(np.float64))
    max_ev = np.max(evals)
    print(f"m={m:>6}, n={n:>4}, max eigenvalue = {max_ev:.15f}")

print()

# Now compare with higher precision using numpy's float64 limit
# and check if the values are bitwise identical
print("Comparing max eigenvalues across primorials:")
results = {}
for m in [30, 210, 2310, 30030]:
    D_odd, n, pairs = build_D_odd_integer(m)
    evals = np.linalg.eigvalsh(D_odd.astype(np.float64))
    max_ev = np.max(evals)
    results[m] = max_ev

print(f"  m=210   vs m=2310:  delta = {results[210] - results[2310]:.18e}")
print(f"  m=210   vs m=30030: delta = {results[210] - results[30030]:.18e}")
print(f"  m=2310  vs m=30030: delta = {results[2310] - results[30030]:.18e}")

# Check if they're bitwise equal
import struct
def float_to_hex(f):
    return struct.pack('d', f).hex()

print(f"\n  m=210   hex: {float_to_hex(results[210])}")
print(f"  m=2310  hex: {float_to_hex(results[2310])}")
print(f"  m=30030 hex: {float_to_hex(results[30030])}")
print(f"  Bitwise equal 210==2310:  {float_to_hex(results[210]) == float_to_hex(results[2310])}")
print(f"  Bitwise equal 2310==30030: {float_to_hex(results[2310]) == float_to_hex(results[30030])}")

# =============================================================
# STEP 2: Is the max eigenvalue of D_odd(210) embedded in larger blocks?
# =============================================================
print("\n" + "=" * 70)
print("STEP 2: EIGENVALUE EMBEDDING CHECK")
print("=" * 70)

# If the Nyquist hypothesis is correct, the max eigenvalue of D_odd(210)
# should appear as an eigenvalue of D_odd(2310) and D_odd(30030).
# Check: is -0.707043... an eigenvalue of D_odd(2310)?

D_odd_2310, n_2310, _ = build_D_odd_integer(2310)
evals_2310 = np.linalg.eigvalsh(D_odd_2310.astype(np.float64))

# Find eigenvalue closest to max_ev of D_odd(210)
target = results[210]
closest_idx = np.argmin(np.abs(evals_2310 - target))
closest_val = evals_2310[closest_idx]
print(f"  Target (from m=210): {target:.15f}")
print(f"  Closest eigenvalue in D_odd(2310): {closest_val:.15f}")
print(f"  This IS the max eigenvalue: {closest_idx == len(evals_2310) - 1}")
print(f"  Delta: {abs(closest_val - target):.18e}")

# Same for m=30030
D_odd_30030, n_30030, _ = build_D_odd_integer(30030)
evals_30030 = np.linalg.eigvalsh(D_odd_30030.astype(np.float64))

closest_idx_30030 = np.argmin(np.abs(evals_30030 - target))
closest_val_30030 = evals_30030[closest_idx_30030]
print(f"\n  Closest eigenvalue in D_odd(30030): {closest_val_30030:.15f}")
print(f"  This IS the max eigenvalue: {closest_idx_30030 == len(evals_30030) - 1}")
print(f"  Delta: {abs(closest_val_30030 - target):.18e}")

# How many eigenvalues of D_odd(2310) are near -0.707?
near_707 = evals_2310[np.abs(evals_2310 - target) < 0.001]
print(f"\n  Eigenvalues of D_odd(2310) within 0.001 of target: {len(near_707)}")
for ev in near_707:
    print(f"    {ev:.15f}")

# =============================================================
# STEP 3: Symbolic computation of D_odd(210) characteristic polynomial
# =============================================================
print("\n" + "=" * 70)
print("STEP 3: SYMBOLIC CHARACTERISTIC POLYNOMIAL OF D_odd(210)")
print("=" * 70)

try:
    from sympy import Matrix, Rational, sqrt, nroots, Poly, Symbol, factor
    from sympy import nsimplify, minimal_polynomial
    
    D_odd_210, n_210, pairs_210 = build_D_odd_integer(210)
    print(f"  Block size: {n_210} x {n_210}")
    print(f"  Palindromic pairs: {pairs_210}")
    
    # Build SymPy matrix
    t0 = time.time()
    M = Matrix(D_odd_210.tolist())
    print(f"  SymPy matrix built in {time.time()-t0:.1f}s")
    
    # Compute characteristic polynomial
    print("  Computing characteristic polynomial (24x24, may take a minute)...")
    t0 = time.time()
    x = Symbol('x')
    char_poly = M.charpoly(x)
    elapsed = time.time() - t0
    print(f"  Done in {elapsed:.1f}s")
    
    # Get the polynomial
    poly_expr = char_poly.as_expr()
    p = Poly(poly_expr, x)
    coeffs = p.all_coeffs()
    print(f"  Degree: {p.degree()}")
    print(f"  Leading coeff: {coeffs[0]}")
    print(f"  Constant term: {coeffs[-1]}")
    
    # Print all coefficients
    print(f"\n  Characteristic polynomial coefficients (degree 24 down to 0):")
    for i, c in enumerate(coeffs):
        deg = p.degree() - i
        print(f"    x^{deg:>2}: {c}")
    
    # Find numerical roots to high precision
    print(f"\n  Finding numerical roots...")
    t0 = time.time()
    numerical_roots = nroots(poly_expr, n=30)  # 30 digits
    elapsed = time.time() - t0
    print(f"  Done in {elapsed:.1f}s")
    
    # Sort roots (they should all be real for a symmetric matrix)
    real_roots = sorted([complex(r).real for r in numerical_roots])
    
    print(f"\n  All eigenvalues (30-digit precision):")
    for i, r in enumerate(real_roots):
        marker = " <-- MAX" if i == len(real_roots) - 1 else ""
        print(f"    lambda_{i+1:>2} = {r:>30.20f}{marker}")
    
    max_root = real_roots[-1]
    print(f"\n  Max eigenvalue = {max_root:.20f}")
    print(f"  -1/sqrt(2)     = {-1/2**0.5:.20f}")
    print(f"  Deficit         = {max_root - (-1/2**0.5):.20e}")
    
except ImportError:
    print("  SymPy not available, skipping symbolic computation")
    max_root = results[210]

# =============================================================
# STEP 4: Try to identify the algebraic number
# =============================================================
print("\n" + "=" * 70)
print("STEP 4: ALGEBRAIC IDENTIFICATION")
print("=" * 70)

try:
    from sympy import nsimplify, pi, E, sqrt as ssqrt, Rational as R
    from sympy import cos, sin, tan
    
    val = max_root
    
    # Try nsimplify with various constants
    print("  Attempting nsimplify with various constant pools...")
    
    # Basic
    result = nsimplify(val, rational=False, tolerance=1e-12)
    print(f"    nsimplify(basic): {result}")
    
    # With sqrt(2)
    result2 = nsimplify(val, [ssqrt(2)], rational=False, tolerance=1e-12)
    print(f"    nsimplify(sqrt(2)): {result2}")
    
    # With pi
    result3 = nsimplify(val, [pi], rational=False, tolerance=1e-12)
    print(f"    nsimplify(pi): {result3}")
    
    # With cos values
    result4 = nsimplify(val, [cos(pi/24), cos(pi/48)], rational=False, tolerance=1e-12)
    print(f"    nsimplify(cos(pi/24)): {result4}")
    
    # Try: is it related to a Gauss sum?
    # Check: val^2
    val_sq = val ** 2
    print(f"\n  val^2 = {val_sq:.20f}")
    print(f"  1/2   = {0.5:.20f}")
    print(f"  val^2 - 1/2 = {val_sq - 0.5:.20e}")
    
    result5 = nsimplify(val_sq, rational=False, tolerance=1e-12)
    print(f"  nsimplify(val^2): {result5}")
    
    result6 = nsimplify(val_sq, [ssqrt(2), ssqrt(3), ssqrt(5), ssqrt(7)], 
                         rational=False, tolerance=1e-12)
    print(f"  nsimplify(val^2, sqrt primes): {result6}")
    
    # Check: is val related to cos(pi * k/n) for small n?
    print(f"\n  Checking cos(pi*k/n) for small n:")
    for n in range(3, 100):
        for k in range(1, n):
            c = float(cos(R(k, n) * pi))
            if abs(c - val) < 1e-8:
                print(f"    MATCH: cos({k}*pi/{n}) = {c:.15f}, delta = {c - val:.2e}")
    
    # Check: val = -cos(pi/n) for some n?
    print(f"\n  Checking -cos(pi/n):")
    for n in range(3, 200):
        c = -float(cos(pi / n))
        if abs(c - val) < 1e-4:
            print(f"    Near: -cos(pi/{n}) = {c:.15f}, delta = {c - val:.2e}")
    
    # Check if val is a root of a small polynomial
    print(f"\n  Checking small polynomials:")
    # If val satisfies ax^2 + bx + c = 0 for small integers
    from sympy import Integer
    for a in range(1, 50):
        for b in range(-50, 51):
            for c in range(-50, 51):
                if a == 0:
                    continue
                result = a * val**2 + b * val + c
                if abs(result) < 1e-8:
                    print(f"    {a}*x^2 + {b}*x + {c} = {result:.2e}")
    
except Exception as e:
    print(f"  Error in algebraic identification: {e}")

# =============================================================
# STEP 5: Factor the characteristic polynomial
# =============================================================
print("\n" + "=" * 70)
print("STEP 5: FACTORING CHARACTERISTIC POLYNOMIAL")
print("=" * 70)

try:
    from sympy import factor, ZZ
    
    print("  Attempting to factor over Z[x]...")
    t0 = time.time()
    factored = factor(poly_expr, domain='ZZ')
    elapsed = time.time() - t0
    print(f"  Done in {elapsed:.1f}s")
    print(f"  Factored form: {factored}")
    
    # Get the individual factors
    from sympy import Mul, Pow
    print(f"\n  Factor analysis:")
    
    # Use Poly to factor over ZZ
    p_zz = Poly(poly_expr, x, domain='ZZ')
    factors_list = p_zz.factor_list()
    print(f"  Content: {factors_list[0]}")
    print(f"  Number of irreducible factors: {len(factors_list[1])}")
    
    for i, (fac, mult) in enumerate(factors_list[1]):
        fac_poly = Poly(fac, x)
        deg = fac_poly.degree()
        print(f"\n  Factor {i+1}: degree {deg}, multiplicity {mult}")
        fac_coeffs = fac_poly.all_coeffs()
        print(f"    Coefficients: {fac_coeffs}")
        
        # Find roots of this factor
        fac_roots = nroots(fac, n=20)
        real_fac_roots = sorted([complex(r).real for r in fac_roots])
        print(f"    Roots:")
        for j, r in enumerate(real_fac_roots):
            marker = ""
            if abs(r - max_root) < 1e-10:
                marker = " <-- MAX EIGENVALUE IS HERE"
            print(f"      r_{j+1} = {r:>25.15f}{marker}")

except Exception as e:
    print(f"  Error in factoring: {e}")

# =============================================================  
# STEP 6: Nyquist interpretation
# =============================================================
print("\n" + "=" * 70)
print("STEP 6: NYQUIST INTERPRETATION")
print("=" * 70)

print(f"""
  The max eigenvalue of D_odd freezes at m=210 (n=24).
  
  Hypothesis A (Nyquist): The value is an algebraic constant determined
  entirely by D_odd(210), frozen because the Nyquist mode is resolved.
  
  Hypothesis B (Convergence): The value continues to approach -1/sqrt(2)
  but the convergence is too slow to detect in float64.

  TEST: If the eigenvalues at m=210 and m=30030 differ by < 1e-15
  (below float64 precision), we cannot distinguish. But if factoring
  shows the max eigenvalue lives in a low-degree factor of the
  characteristic polynomial, we can compute it exactly.
""")

# Final check: what is D_odd(30) exactly?
D_odd_30, n_30, pairs_30 = build_D_odd_integer(30)
print(f"  D_odd(30) [{n_30}x{n_30}]:")
print(f"  Pairs: {pairs_30}")
for i in range(n_30):
    row = "    "
    for j in range(n_30):
        row += f"{D_odd_30[i][j]:>5}"
    print(row)

try:
    M30 = Matrix(D_odd_30.tolist())
    cp30 = M30.charpoly(x)
    print(f"\n  Characteristic polynomial of D_odd(30):")
    print(f"    {cp30.as_expr()}")
    
    f30 = factor(cp30.as_expr(), domain='ZZ')
    print(f"  Factored: {f30}")
    
    roots30 = nroots(cp30.as_expr(), n=30)
    roots30_real = sorted([complex(r).real for r in roots30])
    print(f"  Eigenvalues:")
    for r in roots30_real:
        print(f"    {r:>30.20f}")
    
    max30 = roots30_real[-1]
    print(f"\n  Max eigenvalue of D_odd(30) = {max30:.20f}")
    print(f"  -1/sqrt(2) = {-float(ssqrt(2))/2:.20f}")
    
    # Is max eigenvalue of D_odd(30) a root of a nice polynomial?
    result_30 = nsimplify(max30, [ssqrt(2), ssqrt(3), ssqrt(5), ssqrt(7)], 
                           rational=False, tolerance=1e-15)
    print(f"  nsimplify: {result_30}")
    
except Exception as e:
    print(f"  Error: {e}")

print("\n" + "=" * 70)
print("ALL COMPUTATIONS COMPLETE")
print("=" * 70)
