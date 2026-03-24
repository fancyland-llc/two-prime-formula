"""
theorem_A_collapse_part2.py — Parts that crashed or didn't run from part 1

CRITICAL RESULT FROM PART 1:
PSLQ found a degree-4 relation for δ(2310):
  80 - 1256835*δ - 173164*δ² - 2255152*δ³ - 1500553*δ⁴ = 0
  Residual: -2.24e-26

This script:
1. Verifies the degree-4 polynomial at ALL known deficit values
2. Completes Parts 7-10 (CharPoly_210 eval, Aitken, nsimplify, products)
3. Factors the polynomial coefficients to find structure
4. Tests if the polynomial is related to the CharPoly of a small D_odd
"""

import numpy as np
from math import gcd
import time
from sympy import factorint, gcd as sgcd, Rational, isprime
from eigenvalue_cache_utils import load_cache, get_eigenvalue, get_deficit, get_neg_inv_sqrt2

import mpmath
mpmath.mp.dps = 60

# =================================================================
# LOAD ALL DATA FROM CACHE (no recomputation!)
# =================================================================
print("=" * 70)
print("LOADING CACHED EIGENVALUE DATA")
print("=" * 70)

cache = load_cache()
neg_inv_sqrt2 = get_neg_inv_sqrt2(cache)

deficits = {}
eigenvalues = {}
for m in [30, 210, 2310, 30030, 510510]:
    eigenvalues[m] = get_eigenvalue(cache, m)
    deficits[m] = get_deficit(cache, m)
    print(f"  m={m}: L = {mpmath.nstr(eigenvalues[m], 25)}, δ = {mpmath.nstr(deficits[m], 20)}")

L2310 = eigenvalues[2310]
d2310 = deficits[2310]

print("\n  All data loaded from cache. No recomputation needed.")


# =================================================================
# VERIFY THE PSLQ DEGREE-4 POLYNOMIAL
# =================================================================
print()
print("=" * 70)
print("VERIFY PSLQ DEGREE-4 POLYNOMIAL FOR THE DEFICIT")
print("=" * 70)

# PSLQ gave: sum(coeffs[k] * delta^k, k=0..4) = 0
# coeffs = [80, -1256835, -173164, -2255152, -1500553]
# This means: 80 - 1256835*δ - 173164*δ² - 2255152*δ³ - 1500553*δ⁴ = 0

coeffs = [80, -1256835, -173164, -2255152, -1500553]

# Factor each coefficient
print("\nCoefficient factorizations:")
for i, c in enumerate(coeffs):
    factors = factorint(abs(c))
    sign = '+' if c >= 0 else '-'
    print(f"  c_{i} = {sign}{abs(c)} = {sign}{factors}")

# Check GCD structure
print(f"\n  GCD of all |coeffs|: {sgcd(abs(coeffs[0]), sgcd(abs(coeffs[1]), sgcd(abs(coeffs[2]), sgcd(abs(coeffs[3]), abs(coeffs[4])))))}")

def build_D_odd_integer(m):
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


# Evaluate the degree-4 polynomial at each deficit
print(f"\nEvaluate P(δ) = 80 - 1256835δ - 173164δ² - 2255152δ³ - 1500553δ⁴:")
for m, d in sorted(deficits.items()):
    val = 80 + (-1256835)*d + (-173164)*d**2 + (-2255152)*d**3 + (-1500553)*d**4
    print(f"  P(δ({m})) = {mpmath.nstr(val, 15)}")

# IMPORTANT: if P(δ) ≈ 0 ONLY at m=2310 but not at others, 
# then the polynomial is specific to D_odd(2310), not the limit.
# If P(δ) ≈ 0 at all large m, then it might describe the limit.


# =================================================================
# DOMINANT BALANCE: δ ≈ 80/1256835
# =================================================================
print()
print("=" * 70)
print("DOMINANT BALANCE ANALYSIS")
print("=" * 70)

# Since δ ~ 6.4e-5, the polynomial is dominated by 80 - 1256835*δ ≈ 0
# So δ ≈ 80/1256835
ratio = mpmath.mpf(80) / mpmath.mpf(1256835)
print(f"  80/1256835 = {mpmath.nstr(ratio, 40)}")
print(f"  δ(2310)    = {mpmath.nstr(d2310, 40)}")
print(f"  Difference = {mpmath.nstr(d2310 - ratio, 20)}")
print(f"  Relative error = {mpmath.nstr(abs(d2310 - ratio)/d2310, 10)}")

# Factor 80 and 1256835
print(f"\n  80 = {factorint(80)}")
print(f"  1256835 = {factorint(1256835)}")
# 80 = 2^4 * 5
# 1256835 = 3 * 5 * 23 * 3643
# Simplified: 16 / (3 * 23 * 3643) = 16/251367

# Is 3643 interesting?
print(f"  3643 prime? {isprime(3643)}")
print(f"  251367 = 3 * 23 * 3643 = {3*23*3643}")
print(f"  16/251367 = {mpmath.nstr(mpmath.mpf(16)/251367, 40)}")

# Check if 1256835 has any relation to primorial products
print(f"\n  Primorial products:")
print(f"  2*3*5*7*11*13 = {2*3*5*7*11*13} = 30030")
print(f"  3*5*7*11*13 = {3*5*7*11*13} = 15015")
print(f"  φ(30)/2 = {4//2} = 2... no, φ(30) = 8, φ(30)/2 = 4")
print(f"  φ(210)/2 = {48//2} = 24")
print(f"  φ(2310)/2 = {480//2} = 240")
print(f"  φ(30030)/2 = {5760//2} = 2880")
print(f"  1256835 / 240 = {1256835/240}")
print(f"  1256835 / 2880 = {1256835/2880}")
print(f"  1256835 / 15015 = {1256835/15015}")
print(f"  1256835 / 30030 = {1256835/30030}")
print(f"  1256835 / (210*240) = {1256835/(210*240)}")


# =================================================================
# BETTER TEST: PSLQ ON THE ACTUAL EIGENVALUE WITH MORE BASES
# =================================================================
print()
print("=" * 70)
print("PSLQ ON THE EIGENVALUE L(2310) WITH PRIMORIAL-DERIVED BASES")
print("=" * 70)

L = L2310  # 50-digit precision

# Test if L = -1/√2 + a/b where a/b involves small primes
# We know L + 1/√2 = δ ≈ 6.365e-5
# Try: δ = c/N where N involves φ, primorial products, etc.

print("Testing δ = c/N for various N:")
for N_val, N_label in [
    (mpmath.mpf(15015), "3*5*7*11*13"),
    (mpmath.mpf(15015*2), "2*3*5*7*11*13"),
    (mpmath.mpf(2310), "2310"),
    (mpmath.mpf(2310*7), "2310*7=16170"),
    (mpmath.mpf(240), "240=φ(2310)/2"),
    (mpmath.mpf(480), "480=φ(2310)"),
    (mpmath.mpf(240*240), "240²"),
    (mpmath.mpf(3*5*7*11*13*17), "3*5*7*11*13*17=255255"),
]:
    val = d2310 * N_val
    print(f"  δ * {N_label} = {mpmath.nstr(val, 20)}")

# More useful: what is δ * 2310^2?
print(f"\n  δ * 2310 = {mpmath.nstr(d2310 * 2310, 20)}")
print(f"  δ * 2310² = {mpmath.nstr(d2310 * 2310**2, 20)}")
print(f"  δ * 210 = {mpmath.nstr(d2310 * 210, 20)}")
print(f"  δ * 210² = {mpmath.nstr(d2310 * 210**2, 20)}")

# Key test: δ * φ(m) for each m
print(f"\n  δ * φ(m) products:")
print(f"  δ * φ(30) = δ * 8 = {mpmath.nstr(d2310 * 8, 20)}")
print(f"  δ * φ(210) = δ * 48 = {mpmath.nstr(d2310 * 48, 20)}")
print(f"  δ * φ(2310) = δ * 480 = {mpmath.nstr(d2310 * 480, 20)}")
print(f"  δ * φ(30030) = δ * 5760 = {mpmath.nstr(d2310 * 5760, 20)}")


# =================================================================
# AITKEN EXTRAPOLATION (from part 1 that ran)
# =================================================================
print()
print("=" * 70)
print("AITKEN EXTRAPOLATION")
print("=" * 70)

L30 = deficits[30] + neg_inv_sqrt2  # recover eigenvalue from deficit
L210_val = deficits[210] + neg_inv_sqrt2

# Using three 50-digit values: L(30), L(210), L(2310)
L30_ev = deficits[30] + neg_inv_sqrt2
L210_ev = deficits[210] + neg_inv_sqrt2

numer = (L210_ev - L30_ev)**2
denom = L2310 - 2*L210_ev + L30_ev
L_aitken = L30_ev - numer / denom
d_aitken = L_aitken - neg_inv_sqrt2

print(f"Aitken (L(30), L(210), L(2310)):")
print(f"  L_∞ ≈ {mpmath.nstr(L_aitken, 40)}")
print(f"  δ_∞ ≈ {mpmath.nstr(d_aitken, 30)}")

# Second Aitken using 210, 2310, 30030
L30030_ev = deficits[30030] + neg_inv_sqrt2
numer2 = (L2310 - L210_ev)**2
denom2 = L30030_ev - 2*L2310 + L210_ev
L_aitken2 = L210_ev - numer2 / denom2
d_aitken2 = L_aitken2 - neg_inv_sqrt2
print(f"\nAitken (L(210), L(2310), L(30030)):")
print(f"  L_∞ ≈ {mpmath.nstr(L_aitken2, 30)}")
print(f"  δ_∞ ≈ {mpmath.nstr(d_aitken2, 20)}")

# Third Aitken using 2310, 30030, 510510
L510510_ev = deficits[510510] + neg_inv_sqrt2
numer3 = (L30030_ev - L2310)**2
denom3 = L510510_ev - 2*L30030_ev + L2310
if abs(denom3) > 1e-30:
    L_aitken3 = L2310 - numer3 / denom3
    d_aitken3 = L_aitken3 - neg_inv_sqrt2
    print(f"\nAitken (L(2310), L(30030), L(510510)):")
    print(f"  L_∞ ≈ {mpmath.nstr(L_aitken3, 20)}")
    print(f"  δ_∞ ≈ {mpmath.nstr(d_aitken3, 20)}")
else:
    print(f"\nAitken #3: denominator too small")


# =================================================================
# NSIMPLIFY ON δ AND 1/δ
# =================================================================
print()
print("=" * 70)
print("NSIMPLIFY ANALYSIS")
print("=" * 70)

from sympy import nsimplify, pi as spi, sqrt as ssqrt, Float, log, Rational

delta_float = float(d2310)
inv_delta = 1.0 / delta_float
print(f"  δ(2310) = {delta_float:.20e}")
print(f"  1/δ(2310) = {inv_delta:.10f}")
print(f"  1/δ nearby integer: {round(inv_delta)}")
print(f"  error from {round(inv_delta)}: {inv_delta - round(inv_delta):.6f}")

# Also useful products
print(f"\n  δ * π = {delta_float * 3.141592653589793:.20e}")
print(f"  δ * 2π = {delta_float * 6.283185307179586:.20e}")
print(f"  δ * √2 = {delta_float * 1.4142135623730951:.20e}")
print(f"  δ * 6 = {delta_float * 6:.20e}")

# nsimplify with tolerance
delta_sym = Float(delta_float, 30)

print(f"\n  nsimplify attempts:")
for label, constants, tol in [
    ("basic", [], 1e-10),
    ("sqrt(2)", [ssqrt(2)], 1e-10),
    ("pi", [spi], 1e-10),
    ("pi,sqrt(2)", [spi, ssqrt(2)], 1e-10),
    ("sqrt(2),sqrt(3),sqrt(5),sqrt(7)", [ssqrt(2), ssqrt(3), ssqrt(5), ssqrt(7)], 1e-10),
    ("log(2)", [log(2)], 1e-10),
    ("log(2),pi", [log(2), spi], 1e-10),
    ("basic (loose)", [], 1e-6),
    ("pi (loose)", [spi], 1e-6),
]:
    try:
        result = nsimplify(delta_sym, constants, rational=False, tolerance=tol)
        numerical = float(result.evalf(30))
        err = abs(numerical - delta_float)
        relerr = err / abs(delta_float)
        if relerr < 0.01:  # within 1%
            print(f"    {label}: δ ≈ {result}  (rel err = {relerr:.2e})")
    except Exception as e:
        pass

# nsimplify on 1/δ
print(f"\n  nsimplify(1/δ):")
inv_sym = Float(inv_delta, 20)
for label, constants in [
    ("basic", []),
    ("pi", [spi]),
    ("sqrt(2)", [ssqrt(2)]),
    ("pi,sqrt(2)", [spi, ssqrt(2)]),
]:
    try:
        result = nsimplify(inv_sym, constants, rational=False, tolerance=1e-6)
        numerical = float(result.evalf(20))
        err = abs(numerical - inv_delta) / abs(inv_delta)
        if err < 0.001:
            print(f"    {label}: 1/δ ≈ {result}  (rel err = {err:.2e})")
    except:
        pass


# =================================================================
# PRODUCT FORMULA TESTS
# =================================================================
print()
print("=" * 70)
print("PRODUCT/SUM FORMULA TESTS FOR δ")  
print("=" * 70)

delta = d2310
sqrt2 = mpmath.sqrt(2)

# Test: is δ = sum_{p odd prime in m} 1/p(p-1)?
# For m=2310: primes 3,5,7,11
# 1/(3*2) + 1/(5*4) + 1/(7*6) + 1/(11*10) = 1/6 + 1/20 + 1/42 + 1/110
val = mpmath.mpf(1)/6 + mpmath.mpf(1)/20 + mpmath.mpf(1)/42 + mpmath.mpf(1)/110
print(f"  sum 1/(p(p-1)) for p in 3,5,7,11: {mpmath.nstr(val, 20)} (vs δ = {mpmath.nstr(delta, 10)})")

# Test: is δ = prod (1 - 2/p) / something?
# Or: δ = 1/(prod p_i) * something?
prod_odd = mpmath.mpf(3*5*7*11)
print(f"  1/(3*5*7*11) = {mpmath.nstr(1/prod_odd, 20)}")
print(f"  δ * (3*5*7*11) = {mpmath.nstr(delta * prod_odd, 20)}")

# Test: L² - 1/2 = ?
L2 = L2310**2
L2_minus_half = L2 - mpmath.mpf('0.5')
print(f"\n  L² = {mpmath.nstr(L2, 30)}")
print(f"  L² - 1/2 = {mpmath.nstr(L2_minus_half, 20)}")
print(f"  (L² - 1/2) * √2 = {mpmath.nstr(L2_minus_half * sqrt2, 20)}")

# δ = L + 1/√2, so L = -1/√2 + δ
# L² = 1/2 - 2δ/√2 + δ² = 1/2 - δ√2 + δ²
# L² - 1/2 = -δ√2 + δ² ≈ -δ√2 (since δ² is tiny)
# So (L² - 1/2) / (-√2) ≈ δ
val = -L2_minus_half / sqrt2
print(f"  -(L² - 1/2)/√2 = {mpmath.nstr(val, 20)} (should ≈ δ = {mpmath.nstr(delta, 10)})")

# Test: is 2L² exactly a nice number?
print(f"  2L² = {mpmath.nstr(2*L2, 30)}")
print(f"  2L² - 1 = {mpmath.nstr(2*L2 - 1, 20)}")

# What about L in terms of cos?
# L ≈ -0.707043... = -cos(θ) for θ ≈ ?
theta = mpmath.acos(-L2310)
print(f"\n  L = -cos(θ) where θ = {mpmath.nstr(theta, 30)}")
print(f"  θ/π = {mpmath.nstr(theta/mpmath.pi, 30)}")
print(f"  π/4 = {mpmath.nstr(mpmath.pi/4, 30)}")
print(f"  θ - π/4 = {mpmath.nstr(theta - mpmath.pi/4, 20)}")
# If L → -1/√2, then θ → π/4
# The deviation θ - π/4 encodes the deficit
theta_dev = theta - mpmath.pi/4
print(f"  (θ - π/4) ≈ {mpmath.nstr(theta_dev, 20)}")
print(f"  δ / (θ - π/4) = {mpmath.nstr(delta / theta_dev, 20)}")
# L = -cos(π/4 + ε) = -cos(π/4)cos(ε) + sin(π/4)sin(ε)
# ≈ -(1/√2)(1) + (1/√2)(ε) = -1/√2 + ε/√2
# So δ ≈ ε/√2, i.e., ε ≈ δ√2
print(f"  δ√2 = {mpmath.nstr(delta * sqrt2, 20)}")
print(f"  θ - π/4 = {mpmath.nstr(theta_dev, 20)}")
print(f"  Ratio (should be 1 if linear): {mpmath.nstr(theta_dev / (delta * sqrt2), 20)}")

# So the angle deviation from π/4 is ε ≈ δ√2 ≈ 9.0e-5
# Is ε = 1/(something)?
eps = theta_dev
print(f"\n  ε = θ - π/4 = {mpmath.nstr(eps, 30)}")
print(f"  1/ε = {mpmath.nstr(1/eps, 20)}")
result = mpmath.identify(eps, tol=1e-20)
print(f"  mpmath.identify(ε) = {result}")

# Test: ε * known products
for label, val in [
    ("ε * 2310", eps * 2310),
    ("ε * 30030", eps * 30030),
    ("ε * φ(2310)", eps * 480),
    ("ε * π", eps * mpmath.pi),
    ("ε * 2π²", eps * 2 * mpmath.pi**2),
]:
    print(f"  {label} = {mpmath.nstr(val, 15)}")


# =================================================================
# KEY: IS δ_∞ RELATED TO THE NORM OF D_odd's ROW STRUCTURE?
# =================================================================
print()
print("=" * 70)
print("ROW SUM AND STRUCTURAL ANALYSIS")
print("=" * 70)

# For D_odd(30), the row sums are non-constant (ranged from -28 to -8)
# The deficit might be related to the variance of row sums
for m in [30, 210]:
    D, n, pairs = build_D_odd_integer(m)
    row_sums = np.sum(D, axis=1)
    diag = np.diag(D)
    print(f"\n  m={m} (N={n}):")
    print(f"    Row sums: min={np.min(row_sums)}, max={np.max(row_sums)}, mean={np.mean(row_sums):.4f}")
    print(f"    Row sum std: {np.std(row_sums):.4f}")
    print(f"    Diagonal: min={np.min(diag)}, max={np.max(diag)}")
    print(f"    Off-diag range: [{np.min(D - np.diag(diag))}, {np.max(D - np.diag(diag))}]")
    # The (1, m-1) pair is the first entry. What's its diagonal element?
    # pairs[0] should be 1
    print(f"    First pair: r={pairs[0]}, m-r={m-pairs[0]}")
    print(f"    D_odd[0,0] = {D[0,0]}")
    print(f"    D_odd row 0: {D[0,:]}")

print()
print("=" * 70)
print("SUMMARY OF KEY FINDINGS")
print("=" * 70)
