"""
degree_collapse_probe.py — PSLQ minimal polynomial degree at each primorial level

KEY HYPOTHESIS: The minimal polynomial degree of δ(m_k) DECREASES as k grows.
  - δ(30):    CharPoly is degree 4 → δ is algebraic degree ≤ 4
  - δ(210):   CharPoly is degree 24 (irreducible) → δ is algebraic degree ≤ 24
  - δ(2310):  PSLQ found degree 4 → δ is algebraic degree ≤ 4
  
If δ(210) is degree 24 but δ(2310) is degree 4, that's a COLLAPSE.
The 240×240 matrix's leading eigenvalue is algebraically SIMPLER than the 24×24.

This script uses PSLQ to find the minimal polynomial of δ at each level.
"""

import mpmath
mpmath.mp.dps = 60  # extra precision for PSLQ

# 50-digit deficits
deficits = {
    30:   mpmath.mpf('6.7893321456248026092356277738878228722378068577e-4'),
    210:  mpmath.mpf('6.3679680061618191126003418125724796767571471442145e-5'),
    2310: mpmath.mpf('6.3651392461622893926053416153392131834560858413e-5'),
}

# Also test on the eigenvalue L itself (not just the deficit)
neg_inv_sqrt2 = -1/mpmath.sqrt(2)
eigenvalues = {m: deficits[m] + neg_inv_sqrt2 for m in deficits}

print("=" * 70)
print("PSLQ MINIMAL POLYNOMIAL DEGREE AT EACH PRIMORIAL LEVEL")
print("=" * 70)

for m in [30, 210, 2310]:
    d = deficits[m]
    L = eigenvalues[m]
    
    print(f"\n{'='*70}")
    print(f"m = {m}:  δ = {mpmath.nstr(d, 20)}")
    print(f"         L = {mpmath.nstr(L, 20)}")
    print(f"{'='*70}")
    
    # PSLQ on δ: find min degree polynomial
    # Try degrees 1 through 24
    for target_name, target_val in [("delta", d), ("L", L)]:
        print(f"\n  --- PSLQ on {target_name}(m={m}) ---")
        found = False
        for deg in range(1, 25):
            # Build vector [1, x, x^2, ..., x^deg]
            vec = [target_val**k for k in range(deg + 1)]
            try:
                rel = mpmath.pslq(vec, maxcoeff=10**9, maxsteps=5000)
                if rel is not None:
                    # Verify: compute residual
                    residual = sum(c * target_val**k for k, c in enumerate(rel))
                    if abs(residual) < mpmath.mpf(10)**(-20):
                        # Check it's not trivial (all zeros except constant)
                        nonzero = sum(1 for c in rel if c != 0)
                        if nonzero >= 2:
                            print(f"    DEGREE {deg}: coeffs = {rel}")
                            print(f"    Residual = {mpmath.nstr(residual, 10)}")
                            # Factor the leading coefficient
                            from sympy import factorint
                            for i, c in enumerate(rel):
                                if abs(c) > 1:
                                    print(f"      c_{i} = {c} = {'+' if c>0 else '-'}{factorint(abs(c))}")
                            found = True
                            break
                    # If residual is large, this isn't a genuine relation
            except Exception as e:
                pass
        
        if not found:
            print(f"    No minimal polynomial found up to degree 24 (coeffs < 10^9)")


# =====================================================================
# DIRECT TEST: Is δ(210) a root of its CharPoly?
# =====================================================================
print(f"\n\n{'='*70}")
print("DIRECT TEST: δ(210) vs CharPoly(D_odd(210))")  
print(f"{'='*70}")
print("  We know CharPoly(D_odd(210)) is irreducible of degree 24.")
print("  If δ(210) is degree 24, PSLQ should find it above.")
print("  If PSLQ found degree < 24, CharPoly must factor when")
print("  specialized to the max eigenvalue's irreducible factor.")

# Also: PSLQ on δ(30) should match the known quartic
print(f"\n\n{'='*70}")
print("CROSS-CHECK: δ(30) vs known quartic")
print(f"{'='*70}")
# CharPoly(D_odd(30)) = x^4 + 28x^3 + 144x^2 + 224x + 96
# Roots are the 4 eigenvalues. Max root has L(30) = -1/sqrt(2) + delta(30)
# So L(30) is a root of x^4 + 28x^3 + 144x^2 + 224x + 96 = 0
L30 = eigenvalues[30]
cp30_val = L30**4 + 28*L30**3 + 144*L30**2 + 224*L30 + 96
print(f"  L(30) = {mpmath.nstr(L30, 25)}")
print(f"  CharPoly(L(30)) = {mpmath.nstr(cp30_val, 10)}")
print(f"  (Should be ≈ 0 if L(30) is a root of the quartic)")

# And what about δ(30) directly?
# L = -1/sqrt(2) + δ, substitute into x^4+28x^3+144x^2+224x+96:
# This gives a degree-4 polynomial in δ with irrational coefficients.
# PSLQ should find a degree-4 relation for δ(30) over Q if L(30) is algebraic degree 4.

print("\n\nDone.")
