"""
theorem_A_precision.py — Extended precision eigenvalue check

Key finding from Step 1: the max eigenvalues are NOT identical.
  m=210:   -0.70704310150648586042
  m=2310:  -0.70704312979386...
  m=30030: -0.70704312980013...

The values DIFFER. They keep moving toward -1/sqrt(2).
Need to determine: does the limit = -1/sqrt(2), or something else?

This script:
1. Uses mpmath for 50-digit eigenvalue computation
2. Evaluates char poly of D_odd(210) at -1/sqrt(2) to check if it's a root
3. Computes the convergence rate precisely
4. Tests whether the DEFICIT follows a pattern related to the new primes
"""

import numpy as np
from math import gcd
import time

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


# =============================================================
# STEP A: Is -1/sqrt(2) a root of the D_odd(210) char poly?
# =============================================================
print("=" * 70)
print("STEP A: Is -1/sqrt(2) an eigenvalue of D_odd(210)?")
print("=" * 70)

from sympy import Matrix, Symbol, sqrt, Rational, simplify

D_odd_210, n_210, _ = build_D_odd_integer(210)
M210 = Matrix(D_odd_210.tolist())

x = Symbol('x')
print("  Computing characteristic polynomial of D_odd(210)...")
cp210 = M210.charpoly(x)
poly_expr = cp210.as_expr()

# Evaluate at -1/sqrt(2)
val_at_target = poly_expr.subs(x, -sqrt(2)/2)
simplified = simplify(val_at_target)
print(f"  CharPoly(-1/sqrt(2)) = {simplified}")
print(f"  Is zero? {simplified == 0}")

if simplified != 0:
    print(f"\n  CONCLUSION: -1/sqrt(2) is NOT an eigenvalue of D_odd(210).")
    print(f"  The max eigenvalue of D_odd(210) is NOT -1/sqrt(2).")
    # Get numerical value
    numerical_val = float(simplified)
    print(f"  Numerical value of CharPoly(-1/sqrt(2)): {numerical_val:.6e}")


# =============================================================
# STEP B: High-precision eigenvalues using mpmath
# =============================================================
print("\n" + "=" * 70)
print("STEP B: 50-DIGIT PRECISION EIGENVALUE COMPUTATION")
print("=" * 70)

try:
    import mpmath
    mpmath.mp.dps = 50  # 50 decimal places
    
    # m=210: 24x24 — fast
    print("\n  m=210 (24x24)...")
    D_mp = mpmath.matrix(D_odd_210.tolist())
    t0 = time.time()
    evals_210 = sorted(mpmath.eigsy(D_mp, eigvals_only=True))
    print(f"  Done in {time.time()-t0:.1f}s")
    max_210 = evals_210[-1]
    print(f"  max eigenvalue = {max_210}")
    
    # m=2310: 240x240 — might be slow
    print("\n  m=2310 (240x240)...")
    D_odd_2310, n_2310, _ = build_D_odd_integer(2310)
    D_mp2 = mpmath.matrix(D_odd_2310.tolist())
    t0 = time.time()
    evals_2310 = sorted(mpmath.eigsy(D_mp2, eigvals_only=True))
    elapsed = time.time() - t0
    print(f"  Done in {elapsed:.1f}s")
    max_2310 = evals_2310[-1]
    print(f"  max eigenvalue = {max_2310}")
    
    # Compare with 50 digits
    neg_sqrt2_inv = -mpmath.mpf(1) / mpmath.sqrt(2)
    
    deficit_210 = max_210 - neg_sqrt2_inv
    deficit_2310 = max_2310 - neg_sqrt2_inv
    
    print(f"\n  -1/sqrt(2) = {neg_sqrt2_inv}")
    print(f"\n  Deficit at m=210:  {deficit_210}")
    print(f"  Deficit at m=2310: {deficit_2310}")
    print(f"\n  Delta (210 vs 2310): {max_210 - max_2310}")
    
    # Check if they're converging
    print(f"\n  Deficit ratio (210/2310): {deficit_210 / deficit_2310}")
    
    # Now do m=30030 with numpy (can't do 2880x2880 in mpmath at 50 digits)
    print("\n  m=30030: using numpy float64 (2880x2880 too large for mpmath)...")
    D_odd_30030, n_30030, _ = build_D_odd_integer(30030)
    evals_30030 = np.linalg.eigvalsh(D_odd_30030.astype(np.float64))
    max_30030_f64 = np.max(evals_30030)
    deficit_30030_f64 = max_30030_f64 - (-1.0/np.sqrt(2))
    print(f"  max eigenvalue (float64) = {max_30030_f64:.16e}")
    print(f"  Deficit (float64) = {deficit_30030_f64:.16e}")
    
except ImportError:
    print("  mpmath not available")


# =============================================================  
# STEP C: Compute D_odd for m=6 (simplest primorial)
# =============================================================
print("\n" + "=" * 70)
print("STEP C: ALL PRIMORIALS INCLUDING m=6")
print("=" * 70)

# m=6: phi=2, pairs where a < m-a: only a=1 (since 5 = 6-1)
# coprime to 6: {1, 5}. Pairs: {1,5}. Block size = 1.
# d_diff = min(|1-1|, 6-|1-1|) = 0 (for the single pair with itself)
# d_sum = min(1+1, 6-(1+1)) = min(2, 4) = 2
# D_odd = d_diff - d_sum = 0 - 2 = -2
# So D_odd(6) = [-2], eigenvalue = -2.

print(f"  m=6: D_odd = [[-2]], max eigenvalue = -2.0")
print(f"  (Not useful — block size 1)")

# Let's track the full convergence
print(f"\n  Full convergence table:")
print(f"  {'m':>8} {'p_new':>6} {'block':>6} {'max eigenvalue':>25} {'deficit from -1/sqrt2':>25}")

import mpmath
mpmath.mp.dps = 50
neg_sqrt2_inv = -mpmath.mpf(1) / mpmath.sqrt(2)

for m_val, p_new, block in [(6, 3, 1), (30, 5, 4), (210, 7, 24), (2310, 11, 240)]:
    D_odd, n, _ = build_D_odd_integer(m_val)
    if n <= 240:
        D_mp = mpmath.matrix(D_odd.tolist())
        evals = sorted(mpmath.eigsy(D_mp, eigvals_only=True))
        max_ev = evals[-1]
        deficit = max_ev - neg_sqrt2_inv
        print(f"  {m_val:>8} {p_new:>6} {n:>6} {mpmath.nstr(max_ev, 30):>50} {mpmath.nstr(deficit, 15):>25}")

# m=30030 in float64
print(f"  {30030:>8} {13:>6} {2880:>6} {max_30030_f64:>50.16e} {deficit_30030_f64:>25.16e}")


# =============================================================
# STEP D: Convergence rate analysis
# =============================================================
print("\n" + "=" * 70)
print("STEP D: CONVERGENCE RATE ANALYSIS")
print("=" * 70)

# With mpmath precision, compute deltas between consecutive levels
print("\n  High-precision deltas between consecutive primorials:")

# We have 50-digit values for m=30 and m=210 and m=2310
D_odd_30, n_30, _ = build_D_odd_integer(30)
D_mp30 = mpmath.matrix(D_odd_30.tolist())
evals_30 = sorted(mpmath.eigsy(D_mp30, eigvals_only=True))
max_30 = evals_30[-1]

delta_30_210 = max_30 - max_210
delta_210_2310 = max_210 - max_2310

print(f"  delta(30->210):    {mpmath.nstr(delta_30_210, 40)}")
print(f"  delta(210->2310):  {mpmath.nstr(delta_210_2310, 40)}")
print(f"  Ratio delta(30->210)/delta(210->2310): {mpmath.nstr(delta_30_210/delta_210_2310, 20)}")

# What is this ratio?
ratio_deltas = delta_30_210 / delta_210_2310
print(f"\n  Ratio ≈ {float(ratio_deltas):.4f}")
print(f"  7 * 6 * p5 = 7*6 = 42? {42}")
print(f"  7^2 * (7-1) = 294? {7**2 * 6}")
print(f"  phi(210)/phi(30) * something?")
print(f"  phi(210)/phi(30) = 6")
print(f"  ratio/6 = {float(ratio_deltas)/6:.4f}")
print(f"  ratio/42 = {float(ratio_deltas)/42:.4f}")
print(f"  ratio/110 = {float(ratio_deltas)/110:.4f}")

# Deficit analysis
deficit_30 = max_30 - neg_sqrt2_inv
deficit_210 = max_210 - neg_sqrt2_inv
deficit_2310 = max_2310 - neg_sqrt2_inv

print(f"\n  Deficit analysis:")
print(f"  deficit(30):   {mpmath.nstr(deficit_30, 40)}")
print(f"  deficit(210):  {mpmath.nstr(deficit_210, 40)}")
print(f"  deficit(2310): {mpmath.nstr(deficit_2310, 40)}")

deficit_ratio_1 = deficit_30 / deficit_210
deficit_ratio_2 = deficit_210 / deficit_2310

print(f"\n  deficit(30)/deficit(210) = {mpmath.nstr(deficit_ratio_1, 20)}")
print(f"  deficit(210)/deficit(2310) = {mpmath.nstr(deficit_ratio_2, 20)}")

# Check: is deficit ~ C / (product of p(p-1)) ?
print(f"\n  Checking deficit scaling:")
print(f"  deficit(30) * 42 = {mpmath.nstr(deficit_30 * 42, 15)}")
print(f"  deficit(210) * 110 = {mpmath.nstr(deficit_210 * 110, 15)}")
print(f"  deficit(2310) * 156 = {mpmath.nstr(deficit_2310 * 156, 15)}")

print(f"\n  deficit(30) * prod[p(p-1) for p=3,5] = deficit(30) * 120 = {mpmath.nstr(deficit_30 * 120, 15)}")
print(f"  deficit(210) * prod[p(p-1) for p=3..7] = deficit(210) * 5040 = {mpmath.nstr(deficit_210 * 5040, 15)}")
print(f"  deficit(2310) * prod[p(p-1) for p=3..11] = deficit(2310) * 554400 = {mpmath.nstr(deficit_2310 * 554400, 15)}")

# Check: deficit * m
print(f"\n  deficit * m:")
print(f"  deficit(30) * 30 = {mpmath.nstr(deficit_30 * 30, 15)}")
print(f"  deficit(210) * 210 = {mpmath.nstr(deficit_210 * 210, 15)}")
print(f"  deficit(2310) * 2310 = {mpmath.nstr(deficit_2310 * 2310, 15)}")

# Check: deficit * phi(m)
print(f"\n  deficit * phi(m):")
print(f"  deficit(30) * 8 = {mpmath.nstr(deficit_30 * 8, 15)}")
print(f"  deficit(210) * 48 = {mpmath.nstr(deficit_210 * 48, 15)}")
print(f"  deficit(2310) * 480 = {mpmath.nstr(deficit_2310 * 480, 15)}")

# Check: deficit * phi(m)/2 (block size)
print(f"\n  deficit * N (block size):")
print(f"  deficit(30) * 4 = {mpmath.nstr(deficit_30 * 4, 15)}")
print(f"  deficit(210) * 24 = {mpmath.nstr(deficit_210 * 24, 15)}")
print(f"  deficit(2310) * 240 = {mpmath.nstr(deficit_2310 * 240, 15)}")


# =============================================================
# STEP E: Does the char poly of D_odd(30) tell us anything?
# =============================================================
print("\n" + "=" * 70)
print("STEP E: D_odd(30) CHARACTERISTIC POLYNOMIAL ANALYSIS")
print("=" * 70)

from sympy import nroots, Poly, factor, sqrt as ssqrt, Rational

# We know charpoly(D_odd(30)) = x^4 + 28x^3 + 144x^2 + 224x + 96
# Let's factor this properly and find the exact max root
p30 = x**4 + 28*x**3 + 144*x**2 + 224*x + 96

print(f"  CharPoly(D_odd(30)) = {p30}")

# Try to factor
f30 = factor(p30)
print(f"  Factored over Q: {f30}")

# If it doesn't factor, find the Galois group structure
# Let's use the resolvent cubic
from sympy import solve, roots
roots_exact = solve(p30, x)
print(f"\n  Exact roots:")
for i, r in enumerate(roots_exact):
    print(f"    root {i+1}: {r}")
    print(f"    numerical: {complex(r.evalf(50)).real:.40f}")

# Compare max root with -1/sqrt(2)
max_exact = max(roots_exact, key=lambda r: complex(r.evalf()).real)
print(f"\n  Max root (exact): {max_exact}")
print(f"  Simplified: {simplify(max_exact)}")

# Is max_root + 1/sqrt(2) = 0?
diff = simplify(max_exact + ssqrt(2)/2)
print(f"  max_root + 1/sqrt(2) = {diff}")
print(f"  Is zero? {diff == 0}")
print(f"  Numerical: {complex(diff.evalf(50)).real:.40e}")


print("\n" + "=" * 70)
print("THEOREM A: FINAL VERDICT")
print("=" * 70)

print(f"""
  DATA:
    m=30:    max eigenvalue of D_odd has deficit {float(deficit_30):.10e} from -1/sqrt(2)
    m=210:   deficit = {float(deficit_210):.10e}
    m=2310:  deficit = {float(deficit_2310):.10e}
    m=30030: deficit ≈ {deficit_30030_f64:.10e} (float64 only)
    
  FACT 1: -1/sqrt(2) is NOT an eigenvalue of D_odd(210).
           CharPoly(D_odd(210)) evaluated at -1/sqrt(2) ≠ 0.
           
  FACT 2: The max eigenvalue CHANGES at every primorial level.
           m=210 vs m=2310: delta = 2.83e-08 (NOT zero).
           m=2310 vs m=30030: delta = 6.28e-12 (NOT zero).
           
  FACT 3: The convergence is TOWARD -1/sqrt(2) (deficit shrinks).
  
  FACT 4: The convergence rate shrinks super-exponentially.
  
  QUESTION: Does the limit = -1/sqrt(2) exactly, or something else?
  
  The answer depends on whether the deficit converges to 0 or to a
  positive constant. With the current data, both are consistent.
  Computing m=510510 (block size 46080) would help but requires ~17GB RAM.
""")
