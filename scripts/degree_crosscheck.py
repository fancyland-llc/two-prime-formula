"""
Quick cross-check: Why does PSLQ find degree 5 for L(30) when we know
CharPoly(D_odd(30)) = x^4 + 28x^3 + 144x^2 + 224x + 96?

And: verify the original degree-4 PSLQ for delta(2310) still holds.
"""
import mpmath
mpmath.mp.dps = 60

# Known eigenvalue of D_odd(30) — smallest magnitude (closest to 0)
L30 = mpmath.mpf('-0.70642784797198504414')

# Verify it's a root of the quartic
cp_val = L30**4 + 28*L30**3 + 144*L30**2 + 224*L30 + 96
print(f"CharPoly(L(30)) at L30 = {mpmath.nstr(cp_val, 10)}")
print(f"  (Residual {mpmath.nstr(abs(cp_val), 6)} — genuinely zero)")

# Direct PSLQ with [1, L, L^2, L^3, L^4]
vec4 = [L30**k for k in range(5)]
rel4 = mpmath.pslq(vec4, maxcoeff=10**6)
print(f"\nPSLQ degree 4 on L(30): {rel4}")
if rel4:
    res = sum(c * L30**k for k, c in enumerate(rel4))
    print(f"  Residual: {mpmath.nstr(res, 10)}")
    print(f"  Expected: [96, 224, 144, 28, 1]")

# Now try degree 4 on delta(2310) — the original hit
d2310 = mpmath.mpf('6.3651392461622893926053416153392131834560858413e-5')
vec4d = [d2310**k for k in range(5)]
rel4d = mpmath.pslq(vec4d, maxcoeff=10**7)
print(f"\nPSLQ degree 4 on delta(2310): {rel4d}")
if rel4d:
    res = sum(c * d2310**k for k, c in enumerate(rel4d))
    print(f"  Residual: {mpmath.nstr(res, 10)}")
    print(f"  Expected: [80, -1256835, -173164, -2255152, -1500553]")

# Also try degree 4 on delta(210) and delta(30)
d210 = mpmath.mpf('6.3679680061618191126003418125724796767571471442145e-5')
d30 = mpmath.mpf('6.7893321456248026092356277738878228722378068577e-4')

for label, d in [("delta(30)", d30), ("delta(210)", d210)]:
    vec = [d**k for k in range(5)]
    rel = mpmath.pslq(vec, maxcoeff=10**7)
    print(f"\nPSLQ degree 4 on {label}: {rel}")
    if rel:
        res = sum(c * d**k for k, c in enumerate(rel))
        print(f"  Residual: {mpmath.nstr(res, 10)}")

# Key question: what degree is delta(210) REALLY?
# Try degrees 1-12 with moderate coefficients
print("\n\n=== SYSTEMATIC: delta(210) minimal degree ===")
for deg in range(1, 13):
    vec = [d210**k for k in range(deg + 1)]
    rel = mpmath.pslq(vec, maxcoeff=10**8)
    if rel is not None:
        res = sum(c * d210**k for k, c in enumerate(rel))
        if abs(res) < 1e-20:
            print(f"  Degree {deg}: {rel}")
            print(f"    Residual: {mpmath.nstr(res, 10)}")
            break
    # else: print(f"  Degree {deg}: no relation")

print("\n=== SYSTEMATIC: L(210) minimal degree ===")
L210 = d210 + (-1/mpmath.sqrt(2))
for deg in range(1, 25):
    vec = [L210**k for k in range(deg + 1)]
    rel = mpmath.pslq(vec, maxcoeff=10**8)
    if rel is not None:
        res = sum(c * L210**k for k, c in enumerate(rel))
        if abs(res) < 1e-20:
            print(f"  Degree {deg}: {rel}") 
            print(f"    Residual: {mpmath.nstr(res, 10)}")
            # Check: is this the CharPoly of D_odd(210)?
            break

print("\n=== SYSTEMATIC: L(30) minimal degree ===")
for deg in range(1, 10):
    vec = [L30**k for k in range(deg + 1)]
    rel = mpmath.pslq(vec, maxcoeff=10**4)
    if rel is not None:
        res = sum(c * L30**k for k, c in enumerate(rel))
        if abs(res) < 1e-20:
            print(f"  Degree {deg}: {rel}")
            print(f"    Residual: {mpmath.nstr(res, 10)}")
            break
