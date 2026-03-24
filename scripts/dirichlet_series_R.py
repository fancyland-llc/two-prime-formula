"""
dirichlet_series_R.py — The Dirichlet series of the palindromic distance ratio

Computes R(s) = sum_{m odd, squarefree} R(m) / m^s

Uses:
  - Closed form R(p) = -((p-1)^2 - 2)/2  for single primes
  - Closed form R(pq) = [-3p(p-2)q^2 + 2p(3p-7)q + 3]/6  for two-prime products
  - Direct D_sym determinant computation for three-prime+ products

Splits into integer part (3|m) and fractional part (3 does not divide m).
Evaluates at s = 3, 3.5, 4, 5 and compares to known constants.
"""

import numpy as np
from fractions import Fraction
from math import gcd
import json
import sys

# ============================================================
# Core formulas (exact rational arithmetic)
# ============================================================

def R_single(p):
    """R(p) for prime p >= 3."""
    return Fraction(-((p - 1)**2 - 2), 2)

def R_two_prime(p, q):
    """R(pq) for distinct odd primes p, q >= 3."""
    num = -3 * p * (p - 2) * q**2 + 2 * p * (3 * p - 7) * q + 3
    return Fraction(num, 6)

def prime_factors(n):
    """Return sorted list of prime factors of n."""
    factors = []
    d = 2
    temp = n
    while d * d <= temp:
        if temp % d == 0:
            factors.append(d)
            while temp % d == 0:
                temp //= d
        d += 1
    if temp > 1:
        factors.append(temp)
    return sorted(factors)

def is_squarefree(n):
    """Check if n is squarefree."""
    d = 2
    temp = n
    while d * d <= temp:
        if temp % (d * d) == 0:
            return False
        d += 1
    return True

# ============================================================
# Direct D_sym computation for multi-prime products
# ============================================================

def compute_R_direct(m):
    """Compute R(m) via direct D_sym block determinant ratio.
    Returns a Fraction, or None if matrices are too large."""

    # Get coprime residues
    coprimes = sorted([x for x in range(1, m) if gcd(x, m) == 1])
    phi_m = len(coprimes)
    half = phi_m // 2

    if half > 200:  # skip if blocks would be > 200x200
        return None

    # Build palindromic pairs {r, m-r} with r < m-r
    pairs = []
    for x in coprimes:
        if x < m - x:
            pairs.append((x, m - x))

    if len(pairs) != half:
        return None  # unexpected

    # Index map
    idx = {x: i for i, x in enumerate(coprimes)}

    # Build D_sym
    D_sym = np.zeros((phi_m, phi_m), dtype=np.int64)
    for i in range(phi_m):
        for j in range(phi_m):
            d = abs(coprimes[i] - coprimes[j]) % m
            D_sym[i, j] = min(d, m - d)

    # Build orthogonal transformation P
    P = np.zeros((phi_m, phi_m))
    for k, (x, mx) in enumerate(pairs):
        i = idx[x]
        j = idx[mx]
        P[i, k] = 1.0 / np.sqrt(2)
        P[j, k] = 1.0 / np.sqrt(2)
        P[i, k + half] = 1.0 / np.sqrt(2)
        P[j, k + half] = -1.0 / np.sqrt(2)

    # Transform
    D_transformed = P.T @ D_sym.astype(np.float64) @ P
    D_even = D_transformed[:half, :half]
    D_odd = D_transformed[half:, half:]

    # Verify block diagonal
    cross = np.max(np.abs(D_transformed[:half, half:]))
    if cross > 1e-6:
        print(f"  WARNING: cross-coupling {cross:.2e} for m={m}", file=sys.stderr)
        return None

    det_even = np.linalg.det(D_even)
    det_odd = np.linalg.det(D_odd)

    if abs(det_odd) < 1e-10:
        return None  # singular

    ratio = det_even / det_odd

    # Try to rationalize (denominator should be 1 or 3)
    # Check if it's close to an integer
    rounded = round(ratio)
    if abs(ratio - rounded) < 1e-4:
        return Fraction(rounded)

    # Check if it's close to n/3
    tripled = round(ratio * 3)
    if abs(ratio * 3 - tripled) < 1e-4:
        return Fraction(tripled, 3)

    # Check if it's close to n/5
    quintupled = round(ratio * 5)
    if abs(ratio * 5 - quintupled) < 1e-4:
        return Fraction(quintupled, 5)

    # Check n/15
    x15 = round(ratio * 15)
    if abs(ratio * 15 - x15) < 1e-4:
        return Fraction(x15, 15)

    # Fallback: return as float approximation
    print(f"  WARNING: could not rationalize R({m}) = {ratio:.6f}", file=sys.stderr)
    return None

# ============================================================
# Compute R(m) for all odd squarefree m up to bound
# ============================================================

BOUND = 500
print(f"Computing R(m) for odd squarefree m in [3, {BOUND}]")
print("=" * 80)

results = {}  # m -> Fraction

for m in range(3, BOUND + 1, 2):
    if not is_squarefree(m):
        continue

    factors = prime_factors(m)

    if len(factors) == 1:
        p = factors[0]
        results[m] = R_single(p)
    elif len(factors) == 2:
        p, q = factors
        results[m] = R_two_prime(p, q)
    else:
        # 3+ prime factors: direct computation
        r = compute_R_direct(m)
        if r is not None:
            results[m] = r

print(f"Computed R(m) for {len(results)} values of m")

# ============================================================
# Split into integer and fractional parts
# ============================================================

integer_terms = {}  # m -> R(m) where R(m) is integer
fractional_terms = {}  # m -> R(m) where R(m) has denominator > 1

for m, r in results.items():
    if r.denominator == 1:
        integer_terms[m] = r
    else:
        fractional_terms[m] = r

print(f"\nInteger-valued R(m): {len(integer_terms)} terms")
print(f"Fractional R(m): {len(fractional_terms)} terms")

# Check denominators
den_counts = {}
for m, r in fractional_terms.items():
    d = r.denominator
    den_counts[d] = den_counts.get(d, 0) + 1
print(f"Denominator distribution: {den_counts}")

# Verify: integer terms should be 3|m, fractional should be 3 does not divide m
# (for two-prime products; three-prime may differ)
integer_has_3 = sum(1 for m in integer_terms if m % 3 == 0)
frac_no_3 = sum(1 for m in fractional_terms if m % 3 != 0)
print(f"Integer terms with 3|m: {integer_has_3}/{len(integer_terms)}")
print(f"Fractional terms with 3 does not divide m: {frac_no_3}/{len(fractional_terms)}")

# ============================================================
# Display some values
# ============================================================

print(f"\n{'='*80}")
print("Sample values:")
print(f"{'='*80}")
print(f"{'m':>6} {'factors':>20} {'R(m)':>20} {'float':>14} {'den':>4}")
print("-" * 70)

for m in sorted(results.keys())[:40]:
    r = results[m]
    factors = prime_factors(m)
    fstr = " * ".join(str(f) for f in factors)
    print(f"{m:>6} {fstr:>20} {str(r):>20} {float(r):>14.4f} {r.denominator:>4}")

# ============================================================
# Dirichlet series partial sums
# ============================================================

print(f"\n{'='*80}")
print("DIRICHLET SERIES: R(s) = sum R(m)/m^s over odd squarefree m")
print(f"{'='*80}")

s_values = [3.0, 3.5, 4.0, 4.5, 5.0]

for s in s_values:
    total = 0.0
    total_int = 0.0
    total_frac = 0.0

    for m in sorted(results.keys()):
        r = float(results[m])
        term = r / (m ** s)
        total += term
        if results[m].denominator == 1:
            total_int += term
        else:
            total_frac += term

    print(f"\ns = {s}:")
    print(f"  R(s)           = {total:.12f}")
    print(f"  R_int(s)       = {total_int:.12f}")
    print(f"  R_frac(s)      = {total_frac:.12f}")
    print(f"  R_frac/R_int   = {total_frac/total_int:.12f}" if abs(total_int) > 1e-15 else "")

# ============================================================
# Compare to known constants
# ============================================================

print(f"\n{'='*80}")
print("COMPARISON TO KNOWN CONSTANTS")
print(f"{'='*80}")

import math

zeta3 = 1.2020569031595942
pi = math.pi
euler_gamma = 0.5772156649015329
apery = zeta3
catalan = 0.9159655941772190

known = {
    "zeta(3)": zeta3,
    "1/zeta(3)": 1.0 / zeta3,
    "pi^2/6": pi**2 / 6,
    "pi^2/12": pi**2 / 12,
    "-pi^2/6": -pi**2 / 6,
    "-pi^2/12": -pi**2 / 12,
    "-1/2": -0.5,
    "-1/3": -1.0/3,
    "-1/6": -1.0/6,
    "-zeta(3)/pi^2": -zeta3 / pi**2,
    "-pi^4/90": -pi**4 / 90,
    "-pi^4/180": -pi**4 / 180,
    "euler_gamma": euler_gamma,
    "-euler_gamma": -euler_gamma,
    "-1": -1.0,
    "-2": -2.0,
    "0": 0.0,
    "-3/pi^2": -3.0 / pi**2,
    "-6/pi^2": -6.0 / pi**2,
    "-15/pi^2": -15.0 / pi**2,
    "-1/(2*zeta(3))": -1.0 / (2 * zeta3),
    "-zeta(3)/2": -zeta3 / 2,
    "-3*zeta(3)/pi^2": -3 * zeta3 / pi**2,
}

for s in s_values:
    total = sum(float(results[m]) / (m ** s) for m in results)
    print(f"\ns = {s}: R(s) = {total:.12f}")

    matches = []
    for name, val in known.items():
        if abs(val) < 1e-15:
            continue
        ratio = total / val
        if 0.9 < abs(ratio) < 1.1:
            matches.append((name, val, ratio))

    if matches:
        for name, val, ratio in sorted(matches, key=lambda x: abs(x[2] - 1)):
            print(f"  NEAR: {name} = {val:.12f}, ratio = {ratio:.8f}")
    else:
        print(f"  No close matches to standard constants")

# ============================================================
# Convergence check: cumulative partial sums at s=3
# ============================================================

print(f"\n{'='*80}")
print("CONVERGENCE AT s=3 (cumulative partial sums)")
print(f"{'='*80}")

sorted_m = sorted(results.keys())
cumsum = 0.0
print(f"{'N terms':>8} {'m_max':>8} {'partial sum':>18} {'last term':>14}")
print("-" * 55)

checkpoints = [5, 10, 20, 30, 50, 75, 100, 150, len(sorted_m)]
for i, m in enumerate(sorted_m):
    term = float(results[m]) / (m ** 3)
    cumsum += term
    if (i + 1) in checkpoints:
        print(f"{i+1:>8} {m:>8} {cumsum:>18.12f} {term:>14.2e}")

# ============================================================
# The 3-adic split at s=3
# ============================================================

print(f"\n{'='*80}")
print("3-ADIC SPLIT AT s=3")
print(f"{'='*80}")

cum_int = 0.0
cum_frac = 0.0

for m in sorted_m:
    r = results[m]
    term = float(r) / (m ** 3)
    if r.denominator == 1:
        cum_int += term
    else:
        cum_frac += term

print(f"Integer part  R_Z(3)   = {cum_int:.12f}")
print(f"Fractional part R_Q(3) = {cum_frac:.12f}")
print(f"Total R(3)             = {cum_int + cum_frac:.12f}")
print(f"Ratio R_Q/R_Z          = {cum_frac/cum_int:.12f}" if abs(cum_int) > 1e-15 else "")

# Check if the ratio is a known constant
ratio_val = cum_frac / cum_int if abs(cum_int) > 1e-15 else 0
print(f"\nRatio R_Q(3)/R_Z(3) = {ratio_val:.12f}")
for name, val in known.items():
    if abs(val) < 1e-15:
        continue
    r = ratio_val / val
    if 0.95 < abs(r) < 1.05:
        print(f"  NEAR: {name} = {val:.12f}, ratio = {r:.8f}")

# ============================================================
# Primorial chain
# ============================================================

print(f"\n{'='*80}")
print("PRIMORIAL CHAIN")
print(f"{'='*80}")

primorials = [
    (6, "2*3"),
    (30, "2*3*5"),
    (210, "2*3*5*7"),
    (2310, "2*3*5*7*11"),
]

for m, label in primorials:
    if m in results:
        r = results[m]
        print(f"R({m:>5}) = {str(r):>15}  ({label})")
    elif m % 2 == 0:
        # Even primorials: R(m) = R(m/2) (since 2 doesn't affect coprime structure)
        m_odd = m // 2
        if m_odd in results:
            r = results[m_odd]
            print(f"R({m_odd:>5}) = {str(r):>15}  (odd part of {label})")

# ============================================================
# v_3 analysis for products involving 3
# ============================================================

print(f"\n{'='*80}")
print("v_3 ANALYSIS FOR PRODUCTS INVOLVING 3")
print(f"{'='*80}")

def v_p(n, p):
    """p-adic valuation of rational number n (as Fraction)."""
    if n == 0:
        return float('inf')
    num = abs(n.numerator)
    den = n.denominator
    v = 0
    while num % p == 0:
        num //= p
        v += 1
    while den % p == 0:
        den //= p
        v -= 1
    return v

print(f"{'m':>8} {'R(m)':>20} {'v_3(R)':>8} {'factors':>25}")
print("-" * 70)

for m in sorted(results.keys()):
    r = results[m]
    if r == 0:
        continue
    v3 = v_p(r, 3)
    factors = prime_factors(m)
    if 3 in factors or abs(v3) >= 2:
        fstr = " * ".join(str(f) for f in factors)
        print(f"{m:>8} {str(r):>20} {v3:>8} {fstr:>25}")

print("\nDone.")
