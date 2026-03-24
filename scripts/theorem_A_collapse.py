"""
theorem_A_collapse.py — Analytical collapse of the deficit constant

Strategy: We have L ≈ -0.70704312980... (the limiting eigenvalue).
Instead of computing larger matrices, we analytically identify what L is.

Tests:
1. Is L a root of CharPoly_30? (degree 4)
2. Is L a root of CharPoly_210? (degree 24)
3. What is the minimal polynomial of L over Q?
4. PSLQ: find integer relation between powers of L
5. Test: is the deficit related to known constants (pi, ln2, euler-gamma)?
6. Trace formula: compute tr(D_odd^k)/N for small k at each primorial
   to see if traces converge, giving us the limit via moments.
"""

import numpy as np
from math import gcd
import time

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


print("=" * 70)
print("PART 1: TRACE ANALYSIS (fast — no eigendecomposition needed)")
print("=" * 70)
print()
print("If the eigenvalue distribution stabilizes, then tr(D^k)/N should")
print("converge. The largest eigenvalue dominates tr(D^k) for large k.")
print("We can extract the limit eigenvalue from trace ratios WITHOUT")
print("computing eigenvalues of large matrices.")
print()

# For each primorial, compute tr(D_odd^k) for k=1..20
# Then use tr(D^k)/tr(D^{k-1}) -> max eigenvalue as k -> inf

primorials = [
    (30, 5),
    (210, 7),
    (2310, 11),
    (30030, 13),
]

max_k = 40  # high enough that power method converges

for m, p_new in primorials:
    D_odd, n, _ = build_D_odd_integer(m)
    D = D_odd.astype(np.float64)
    
    print(f"m={m} (N={n}, added p={p_new}):")
    
    # Power iteration via trace: tr(D^k) = sum of lambda_i^k
    # For large k, dominated by the eigenvalue with largest |lambda|
    # But D_odd is negative definite, so all eigenvalues < 0
    # The LARGEST eigenvalue (closest to 0) has SMALLEST absolute value
    # So tr(D^k) is dominated by the MOST NEGATIVE eigenvalue
    
    # Better approach: use the trace of (D - shift*I)^k for a shift
    # that makes the largest eigenvalue dominant
    
    # Actually, for max eigenvalue extraction, use power iteration directly
    # v_{k+1} = D * v_k / ||D * v_k||, converges to eigvec of largest |eigenvalue|
    
    # Since D is negative definite, all eigenvalues are negative.
    # The eigenvalue closest to zero has the SMALLEST absolute value.
    # The most negative eigenvalue has the LARGEST absolute value.
    # Power iteration gives us the MOST NEGATIVE eigenvalue.
    
    # To get the LARGEST (closest to 0) eigenvalue, we need inverse iteration
    # or shift-invert. Let's use a shift.
    
    # Shift: (D - sigma*I) where sigma is near the target eigenvalue
    # The eigenvalue of D closest to sigma becomes the dominant eigenvalue of (D - sigma*I)^{-1}
    
    # But simpler: just compute eigenvalues directly for these sizes (all <= 2880)
    t0 = time.time()
    evals = np.linalg.eigvalsh(D)
    elapsed = time.time() - t0
    max_ev = np.max(evals)
    min_ev = np.min(evals)
    
    # Trace checks
    tr1 = np.trace(D)
    tr1_computed = np.sum(evals)
    tr2 = np.trace(D @ D)
    tr2_from_evals = np.sum(evals**2)
    
    print(f"  max eigenvalue = {max_ev:.20e}")
    print(f"  min eigenvalue = {min_ev:.6e}")
    print(f"  tr(D)/N = {tr1/n:.6f}")
    print(f"  tr(D^2)/N = {tr2/n:.6f}")
    print(f"  eigendecomp took {elapsed:.2f}s")
    
    # Compute tr(D^k)/N for k=1..6 (exact via matrix powers)
    traces = [0] * 7
    Dk = np.eye(n)
    for k in range(1, 7):
        Dk = Dk @ D
        traces[k] = np.trace(Dk) / n
    print(f"  tr(D^k)/N: {['%.4e' % traces[k] for k in range(1,7)]}")
    print()


print()
print("=" * 70)
print("PART 2: EXACT SYMBOLIC ANALYSIS OF THE DEFICIT")
print("=" * 70)
print()

import mpmath
mpmath.mp.dps = 60  # 60 digits for safety margin

# Best precision values we have:
# m=30 (50 digits from mpmath)
D30, n30, _ = build_D_odd_integer(30)
D30_mp = mpmath.matrix(D30.tolist())
evals_30 = sorted(mpmath.eigsy(D30_mp, eigvals_only=True))
L30 = evals_30[-1]

# m=210 (50 digits from mpmath)  
D210, n210, _ = build_D_odd_integer(210)
D210_mp = mpmath.matrix(D210.tolist())
evals_210 = sorted(mpmath.eigsy(D210_mp, eigvals_only=True))
L210 = evals_210[-1]

# m=2310 (50 digits from mpmath — 240x240 is fine)
D2310, n2310, _ = build_D_odd_integer(2310)
D2310_mp = mpmath.matrix(D2310.tolist())
print("Computing 50-digit eigenvalues for m=2310 (240x240)...")
t0 = time.time()
evals_2310 = sorted(mpmath.eigsy(D2310_mp, eigvals_only=True))
print(f"  Done in {time.time()-t0:.1f}s")
L2310 = evals_2310[-1]

neg_inv_sqrt2 = -mpmath.mpf(1) / mpmath.sqrt(2)

print(f"\n50-digit eigenvalues:")
print(f"  L(30)   = {mpmath.nstr(L30, 50)}")
print(f"  L(210)  = {mpmath.nstr(L210, 50)}")
print(f"  L(2310) = {mpmath.nstr(L2310, 50)}")
print(f"  -1/√2   = {mpmath.nstr(neg_inv_sqrt2, 50)}")

d30 = L30 - neg_inv_sqrt2
d210 = L210 - neg_inv_sqrt2
d2310 = L2310 - neg_inv_sqrt2
print(f"\nDeficits (50 digits):")
print(f"  δ(30)   = {mpmath.nstr(d30, 30)}")
print(f"  δ(210)  = {mpmath.nstr(d210, 30)}")
print(f"  δ(2310) = {mpmath.nstr(d2310, 30)}")


print()
print("=" * 70)
print("PART 3: DOES THE LIMIT SATISFY CHARPOLY_30?")
print("=" * 70)

# CharPoly_30: x^4 + 28x^3 + 144x^2 + 224x + 96
# Evaluate at the m=2310 eigenvalue (our best 50-digit approximation of the limit)
L_limit = L2310  # best available approximation to the limit

cp30_at_L = L_limit**4 + 28*L_limit**3 + 144*L_limit**2 + 224*L_limit + 96
print(f"  CharPoly_30(L_limit) = {mpmath.nstr(cp30_at_L, 20)}")
print(f"  Is ~zero? {'YES' if abs(cp30_at_L) < 1e-10 else 'NO'}")

# Also evaluate CharPoly_30 at its own max root (should be 0)
cp30_at_L30 = L30**4 + 28*L30**3 + 144*L30**2 + 224*L30 + 96
print(f"  CharPoly_30(L(30)) = {mpmath.nstr(cp30_at_L30, 20)} (sanity check, should be ~0)")


print()
print("=" * 70)
print("PART 4: PSLQ — FIND INTEGER RELATION FOR THE DEFICIT")
print("=" * 70)
print()
print("Testing if δ(2310) satisfies a low-degree polynomial with small")
print("integer coefficients, or is a simple expression in known constants.")

delta = d2310  # 50-digit deficit

# Test 1: Is δ a simple rational? PSLQ on [1, δ]
for label, test_val in [
    ("δ", delta),
    ("δ²", delta**2),
    ("1/δ", 1/delta),
]:
    result = mpmath.identify(test_val, tol=1e-25)
    if result:
        print(f"  mpmath.identify({label}) = {result}")
    else:
        print(f"  mpmath.identify({label}) = None (no match)")

# Test 2: PSLQ on {1, δ, π, √2, ln2, γ}
print()
print("PSLQ tests for δ(2310):")
pi_val = mpmath.pi
sqrt2 = mpmath.sqrt(2)
sqrt3 = mpmath.sqrt(3)
sqrt5 = mpmath.sqrt(5)
ln2 = mpmath.log(2)
euler = mpmath.euler

for label, vec in [
    ("δ = a + b·π", [delta, mpmath.mpf(1), pi_val]),
    ("δ = a + b·√2", [delta, mpmath.mpf(1), sqrt2]),
    ("δ = a + b·ln2", [delta, mpmath.mpf(1), ln2]),
    ("δ = a/b (rational)", [delta, mpmath.mpf(1)]),
    ("δ = a + b·(1/√2)", [delta, mpmath.mpf(1), neg_inv_sqrt2]),
    ("δ = a + b·π + c·√2", [delta, mpmath.mpf(1), pi_val, sqrt2]),
]:
    try:
        rel = mpmath.pslq(vec, maxcoeff=10**6, tol=mpmath.mpf(10)**(-30))
        if rel:
            print(f"  PSLQ: {label} => coefficients {rel}")
        else:
            print(f"  PSLQ: {label} => no relation found")
    except Exception as e:
        print(f"  PSLQ: {label} => error: {e}")

# Test 3: Is δ a root of a polynomial of degree <= 10?
print()
print("PSLQ for minimal polynomial of δ (degree 2..12):")
for deg in range(2, 13):
    vec = [delta**k for k in range(deg + 1)]
    try:
        rel = mpmath.pslq(vec, maxcoeff=10**8, tol=mpmath.mpf(10)**(-25))
        if rel:
            print(f"  Degree {deg}: coefficients = {rel}")
            # Verify
            val = sum(c * delta**k for k, c in enumerate(rel))
            print(f"    Residual: {mpmath.nstr(val, 10)}")
            break
    except:
        pass
else:
    print("  No minimal polynomial of degree <= 12 with coefficients < 10^8")


print()
print("=" * 70)
print("PART 5: PSLQ ON THE EIGENVALUE ITSELF (not the deficit)")
print("=" * 70)

print()
print("PSLQ for minimal polynomial of L(2310):")
for deg in range(2, 13):
    vec = [L_limit**k for k in range(deg + 1)]
    try:
        rel = mpmath.pslq(vec, maxcoeff=10**8, tol=mpmath.mpf(10)**(-25))
        if rel:
            print(f"  Degree {deg}: coefficients = {rel}")
            val = sum(c * L_limit**k for k, c in enumerate(rel))
            print(f"    Residual: {mpmath.nstr(val, 10)}")
            break
    except:
        pass
else:
    print("  No minimal polynomial of degree <= 12 with coefficients < 10^8")

# Test: L = a + b*sqrt(2) + c*sqrt(3) + ...?
print()
print("PSLQ: Is L a linear combination of known irrationals?")
for label, vec in [
    ("L = a + b·√2", [L_limit, mpmath.mpf(1), sqrt2]),
    ("L = a + b·π", [L_limit, mpmath.mpf(1), pi_val]),
    ("L = a + b/π", [L_limit, mpmath.mpf(1), 1/pi_val]),
    ("L = a + b·√2 + c·√3", [L_limit, mpmath.mpf(1), sqrt2, sqrt3]),
    ("L = a + b·√2 + c·π", [L_limit, mpmath.mpf(1), sqrt2, pi_val]),
]:
    try:
        rel = mpmath.pslq(vec, maxcoeff=10**6, tol=mpmath.mpf(10)**(-25))
        if rel:
            print(f"  {label} => {rel}")
        else:
            print(f"  {label} => no relation")
    except Exception as e:
        print(f"  {label} => error: {e}")


print()
print("=" * 70)
print("PART 6: TRACE MOMENTS — EXTRACTING THE LIMIT WITHOUT EIGENVALUES")
print("=" * 70)
print()
print("Key insight: for negative definite D_odd, all eigenvalues are negative.")
print("If we define A = -D_odd (positive definite), then:")
print("  tr(A^k) = sum |lambda_i|^k")
print("For large k, this is dominated by |lambda_min(D_odd)| = max eigenvalue of A.")
print("But we want lambda_MAX(D_odd) = -lambda_MIN(A), which is the SMALLEST")  
print("eigenvalue of A — this is NOT captured by traces of high powers.")
print()
print("Instead: use the RESOLVENT trace.")
print("tr((D - z*I)^{-1}) = sum 1/(lambda_i - z)")
print("A pole at z = lambda_max gives the max eigenvalue.")
print()
print("Or: use the characteristic polynomial directly. For sizes up to 240,")
print("SymPy can compute the exact char poly and we can extract exact roots.")

from sympy import Matrix, Symbol, Rational, sqrt as ssqrt, solve, factor, Poly, ZZ

print()
print("Computing exact CharPoly of D_odd(30), degree 4...")
x = Symbol('x')
M30 = Matrix(D30.tolist())
cp30 = M30.charpoly(x)
p30 = cp30.as_expr()
print(f"  CharPoly_30 = {p30}")

# Exact roots of the quartic
print("  Solving quartic exactly...")
roots30 = solve(p30, x)
for i, r in enumerate(roots30):
    print(f"    root {i}: {r}")
    print(f"      = {float(r.evalf(50)):.20f}")

max_root_30 = max(roots30, key=lambda r: float(r.evalf()))
print(f"\n  Max root of CharPoly_30 = {max_root_30}")
print(f"  Numerically: {mpmath.nstr(mpmath.mpf(str(max_root_30.evalf(50))), 50)}")


print()
print("=" * 70)
print("PART 7: KEY TEST — EVALUATE CHARPOLY_210 AT L(2310)")
print("=" * 70)
print()
print("If L_∞ is the max root of CharPoly_210, then CharPoly_210(L(2310))")
print("should be very close to zero (since L(2310) ≈ L(210) ≈ L_∞).")
print("But L(2310) differs from L(210) by 2.83e-8. So CharPoly_210(L(2310))")
print("will NOT be zero — it will tell us the derivative structure.")

# Build CharPoly_210 symbolically
print("  Computing CharPoly of D_odd(210), degree 24... (may take a while)")
t0 = time.time()
M210 = Matrix(D210.tolist())
cp210 = M210.charpoly(x)
p210 = cp210.as_expr()
elapsed = time.time() - t0
print(f"  Done in {elapsed:.1f}s")

# Evaluate at at L(2310) using mpmath
p210_poly = Poly(p210, x)
coeffs_210 = p210_poly.all_coeffs()  # highest degree first
deg_210 = len(coeffs_210) - 1
print(f"  Degree: {deg_210}")
print(f"  Leading coeff: {coeffs_210[0]}")
print(f"  Constant term: {coeffs_210[-1]}")

# Evaluate using Horner's method in mpmath for precision
val = mpmath.mpf(0)
for c in coeffs_210:
    val = val * L2310 + mpmath.mpf(str(c))
print(f"  CharPoly_210(L(2310)) = {mpmath.nstr(val, 20)}")

# Also evaluate at L(210) — should be ~0
val_at_210 = mpmath.mpf(0)
for c in coeffs_210:
    val_at_210 = val_at_210 * L210 + mpmath.mpf(str(c))
print(f"  CharPoly_210(L(210)) = {mpmath.nstr(val_at_210, 20)} (sanity, should be ~0)")

# Evaluate derivative at L(210) to get sensitivity
deriv_coeffs = [(deg_210 - i) * int(coeffs_210[i]) for i in range(deg_210)]
deriv_val = mpmath.mpf(0)
for c in deriv_coeffs:
    deriv_val = deriv_val * L210 + mpmath.mpf(str(c))
print(f"  CharPoly'_210(L(210)) = {mpmath.nstr(deriv_val, 20)}")

# Predicted polynomial value at L(2310):
# CharPoly_210(L(2310)) ≈ CharPoly'_210(L(210)) · (L(2310) - L(210))
delta_L = L2310 - L210
predicted = deriv_val * delta_L
print(f"  L(2310) - L(210) = {mpmath.nstr(delta_L, 20)}")
print(f"  Predicted CharPoly_210(L(2310)) ≈ {mpmath.nstr(predicted, 20)}")


print()
print("=" * 70)
print("PART 8: CESARO / RICHARDSON EXTRAPOLATION OF THE LIMIT")
print("=" * 70)
print()
print("Use the 50-digit values at m=30, 210, 2310 to extrapolate the limit.")
print("Richardson extrapolation assumes geometric convergence: L(m_k) = L + c * r^k")

# We have L30, L210, L2310 at 50 digits
# Assume L(m_k) = L_inf + A * mu^k
# Three points give us L_inf, A, mu
# L30 = L_inf + A * mu^0 = L_inf + A
# L210 = L_inf + A * mu
# L2310 = L_inf + A * mu^2

# From these: mu = (L2310 - L210) / (L210 - L30)
mu = (L2310 - L210) / (L210 - L30)
print(f"  mu = (L(2310) - L(210)) / (L(210) - L(30)) = {mpmath.nstr(mu, 20)}")

# L_inf = L210 - (L210 - L30) * mu / (1 - mu) 
# Actually: A = L30 - L_inf, A*mu = L210 - L_inf, A*mu^2 = L2310 - L_inf
# (L210 - L_inf)/(L30 - L_inf) = mu
# (L2310 - L_inf)/(L210 - L_inf) = mu
# So (L2310 - L_inf)*(L30 - L_inf) = (L210 - L_inf)^2
# This is Aitken's delta-squared extrapolation

# Aitken's: L_inf = L30 - (L210 - L30)^2 / (L2310 - 2*L210 + L30)
numer = (L210 - L30)**2
denom = L2310 - 2*L210 + L30
L_aitken = L30 - numer / denom

d_aitken = L_aitken - neg_inv_sqrt2

print(f"\n  Aitken's delta² extrapolation:")
print(f"  L_∞ ≈ {mpmath.nstr(L_aitken, 50)}")
print(f"  δ_∞ = L_∞ + 1/√2 = {mpmath.nstr(d_aitken, 30)}")
print(f"  Compare: δ(2310) = {mpmath.nstr(d2310, 30)}")

# Second extrapolation: use m=210, 2310, and m=30030 (float64)
D30030, n30030, _ = build_D_odd_integer(30030)
evals_30030 = np.linalg.eigvalsh(D30030.astype(np.float64))
L30030 = mpmath.mpf(str(np.max(evals_30030)))
d30030 = L30030 - neg_inv_sqrt2

mu2 = (L30030 - L2310) / (L2310 - L210)
print(f"\n  mu2 = (L(30030) - L(2310)) / (L(2310) - L(210)) = {mpmath.nstr(mu2, 20)}")

numer2 = (L2310 - L210)**2
denom2 = L30030 - 2*L2310 + L210
L_aitken2 = L210 - numer2 / denom2
d_aitken2 = L_aitken2 - neg_inv_sqrt2
print(f"  Aitken #2 (using 210, 2310, 30030):")
print(f"  L_∞ ≈ {mpmath.nstr(L_aitken2, 30)}")
print(f"  δ_∞ = {mpmath.nstr(d_aitken2, 30)}")


# Use m=510510 float64 data too
L510510 = mpmath.mpf('-0.70704312963974159')
d510510 = L510510 - neg_inv_sqrt2
mu3 = (L510510 - L30030) / (L30030 - L2310)
numer3 = (L30030 - L2310)**2
denom3 = L510510 - 2*L30030 + L2310
if abs(denom3) > 1e-30:
    L_aitken3 = L2310 - numer3 / denom3
    d_aitken3 = L_aitken3 - neg_inv_sqrt2
    print(f"\n  Aitken #3 (using 2310, 30030, 510510):")
    print(f"  L_∞ ≈ {mpmath.nstr(L_aitken3, 20)}")
    print(f"  δ_∞ = {mpmath.nstr(d_aitken3, 20)}")
else:
    print(f"\n  Aitken #3: denominator too small, sequence already converged")


print()
print("=" * 70)
print("PART 9: NSIMPLIFY THE DEFICIT WITH SYMPY")
print("=" * 70)

from sympy import nsimplify, pi as spi, sqrt as ssqrt, E as sE, log, Rational, Float

# Use the best deficit estimate
delta_str = mpmath.nstr(d2310, 40)
delta_float = float(d2310)

print(f"\n  δ(2310) = {delta_str}")
print(f"  1/δ(2310) = {mpmath.nstr(1/d2310, 40)}")
print(f"  δ(2310) * π = {mpmath.nstr(d2310 * mpmath.pi, 40)}")
print(f"  δ(2310) * 2π = {mpmath.nstr(d2310 * 2 * mpmath.pi, 40)}")
print(f"  δ(2310) * √2 = {mpmath.nstr(d2310 * sqrt2, 40)}")
print(f"  δ(2310) * 6 = {mpmath.nstr(d2310 * 6, 40)}")
print(f"  δ(2310) * 30 = {mpmath.nstr(d2310 * 30, 40)}")
print(f"  δ(2310) * 210 = {mpmath.nstr(d2310 * 210, 40)}")
print(f"  δ(2310) * 2310 = {mpmath.nstr(d2310 * 2310, 40)}")

print(f"\n  1/δ = {mpmath.nstr(1/d2310, 20)}")
print(f"  Nearby: 1/δ ≈ {float(1/d2310):.2f}")

# Try nsimplify with various hint sets
from sympy import S
delta_sym = Float(delta_str, 40)

for label, constants in [
    ("basic", []),
    ("sqrt(2)", [ssqrt(2)]),
    ("pi", [spi]),
    ("pi, sqrt(2)", [spi, ssqrt(2)]),
    ("sqrt(2), sqrt(3), sqrt(5), sqrt(7)", [ssqrt(2), ssqrt(3), ssqrt(5), ssqrt(7)]),
    ("pi, sqrt(2), sqrt(3)", [spi, ssqrt(2), ssqrt(3)]),
    ("log(2)", [log(2)]),
]:
    try:
        result = nsimplify(delta_sym, constants, rational=False, tolerance=1e-15)
        numerical = float(result.evalf(30))
        err = abs(numerical - delta_float) / abs(delta_float)
        if err < 1e-6:
            print(f"  nsimplify(δ, {label}) = {result}  (err={err:.2e})")
    except:
        pass

# Also try nsimplify on 1/delta
inv_delta_sym = Float(str(float(1/d2310)), 30)
print(f"\n  nsimplify(1/δ):")
for label, constants in [
    ("basic", []),
    ("sqrt(2)", [ssqrt(2)]),
    ("pi", [spi]),
    ("pi, sqrt(2)", [spi, ssqrt(2)]),
]:
    try:
        result = nsimplify(inv_delta_sym, constants, rational=False, tolerance=1e-10)
        numerical = float(result.evalf(30))
        err = abs(numerical - float(1/d2310)) / abs(float(1/d2310))
        if err < 1e-4:
            print(f"    nsimplify(1/δ, {label}) = {result}  (err={err:.2e})")
    except:
        pass


print()
print("=" * 70)
print("PART 10: PRODUCT FORMULA TEST")
print("=" * 70)
print()
print("The deficit might be an Euler product over primes.")
print("Testing: δ = prod_{p odd prime} f(p) for various f.")

# δ ≈ 6.3651e-5
# Test: δ = prod_{p=3}^{inf} (1 - 1/p^2)? That's 1/zeta(2) * ... no.
# Actually prod_{p} (1 - 1/p^2) = 6/pi^2 = 0.6079...

# What about restricted products over the primes in the primorial?
# For m=30030 = 2*3*5*7*11*13:
# odd primes: 3, 5, 7, 11, 13

# Test various products
import functools, operator
odd_primes_30030 = [3, 5, 7, 11, 13]
odd_primes_510510 = [3, 5, 7, 11, 13, 17]

for label, f in [
    ("1/p",         lambda p: mpmath.mpf(1)/p),
    ("1/p^2",       lambda p: mpmath.mpf(1)/p**2),
    ("(p-1)/p^2",   lambda p: mpmath.mpf(p-1)/p**2),
    ("1/(p(p-1))",  lambda p: mpmath.mpf(1)/(p*(p-1))),
    ("1/(p^2-1)",   lambda p: mpmath.mpf(1)/(p**2-1)),
    ("(p-2)/p^2",   lambda p: mpmath.mpf(p-2)/p**2),
    ("1/(p(p+1))",  lambda p: mpmath.mpf(1)/(p*(p+1))),
]:
    # Partial products up to each primorial's largest prime
    for primes, m_label in [(odd_primes_30030, "m=30030"), (odd_primes_510510, "m=510510")]:
        prod = functools.reduce(operator.mul, [f(p) for p in primes])
        ratio = d2310 / prod
        print(f"  prod({label}, {m_label}) = {mpmath.nstr(prod, 10)}, δ/prod = {mpmath.nstr(ratio, 10)}")

# Infinite product tests
print(f"\n  Testing δ against infinite products:")
# prod_{p odd prime} (1 - 1/p^2) = (6/π²) / (1 - 1/4) = (6/π²) * (4/3) = 8/(π²) ... 
# Actually prod_{all p} (1-1/p^2) = 1/ζ(2) = 6/π²
# prod_{p>=3} (1-1/p^2) = (6/π²) / (1 - 1/4) = 8/π²

prod_all = 8 / mpmath.pi**2
print(f"  prod_{{p>=3}} (1-1/p²) = 8/π² = {mpmath.nstr(prod_all, 20)}")
print(f"  δ / (8/π²) = {mpmath.nstr(d2310 / prod_all, 20)}")

# Mertens-like: prod_{p<=P} (1-1/p) ~ e^{-gamma}/ln(P)
# Not directly useful but let's check

# Try: δ = 1/(2 * prod_{p=3..13} p)
prod_primes = mpmath.mpf(3*5*7*11*13)
print(f"  1/(2*prod(3..13)) = 1/{2*int(prod_primes)} = {mpmath.nstr(1/(2*prod_primes), 10)}")
print(f"  δ / above = {mpmath.nstr(d2310 * 2 * prod_primes, 10)}")

# Try: δ = 1/(2*prod * sqrt(2))
print(f"  1/(2*prod*√2) = {mpmath.nstr(1/(2*prod_primes*sqrt2), 10)}")


print()
print("=" * 70)
print("SUMMARY")
print("=" * 70)
print(f"  δ(30)   = {mpmath.nstr(d30, 20)}")
print(f"  δ(210)  = {mpmath.nstr(d210, 20)}")
print(f"  δ(2310) = {mpmath.nstr(d2310, 20)}")
print(f"  δ_∞ (Aitken from 30,210,2310) = {mpmath.nstr(d_aitken, 20)}")
