"""
Degree cross-check v2: Use full-precision eigenvalues from cache.
Find TRUE minimal polynomial degree for delta and L at each level.
"""
import mpmath, json, os
mpmath.mp.dps = 80  # extra headroom

# Load eigenvalue cache
cache_path = os.path.join(os.path.dirname(__file__), 'eigenvalue_cache.json')
with open(cache_path, encoding='utf-8') as f:
    cache = json.load(f)

def get_delta(m):
    """Get delta from cache."""
    key = f'm={m}'
    lmin = mpmath.mpf(cache[key]['L_min'])
    return lmin - (-1/mpmath.sqrt(2))

def get_L(m):
    key = f'm={m}'
    return mpmath.mpf(cache[key]['L_min'])

print("=== Loading eigenvalues ===")
for m in [30, 210, 2310]:
    d = get_delta(m)
    L = get_L(m)
    print(f"  m={m}: delta = {mpmath.nstr(d, 30)}, L = {mpmath.nstr(L, 30)}")

print("\n=== PSLQ minimal degree search ===")
print("(Testing degrees 1-12, maxcoeff = 10^8)\n")

for m in [30, 210, 2310]:
    delta = get_delta(m)
    L = get_L(m)
    
    # Search for delta
    found_d = False
    for deg in range(1, 13):
        vec = [delta**k for k in range(deg + 1)]
        rel = mpmath.pslq(vec, maxcoeff=10**8, maxsteps=10000)
        if rel is not None:
            res = sum(c * delta**k for k, c in enumerate(rel))
            if abs(res) < mpmath.mpf('1e-30'):
                print(f"  m={m} delta: degree {deg}, coeffs={rel}")
                print(f"    Residual: {mpmath.nstr(res, 8)}")
                found_d = True
                break
    if not found_d:
        print(f"  m={m} delta: no relation found up to degree 12")
    
    # Search for L
    found_L = False
    for deg in range(1, 25):
        vec = [L**k for k in range(deg + 1)]
        rel = mpmath.pslq(vec, maxcoeff=10**8, maxsteps=10000)
        if rel is not None:
            res = sum(c * L**k for k, c in enumerate(rel))
            if abs(res) < mpmath.mpf('1e-30'):
                print(f"  m={m} L:     degree {deg}, coeffs={rel}")
                print(f"    Residual: {mpmath.nstr(res, 8)}")
                found_L = True
                break
    if not found_L:
        print(f"  m={m} L: no relation found up to degree 24")
    print()

# Cross-check: known CharPoly for m=30
print("=== Cross-check: CharPoly of D_odd(30) ===")
L30 = get_L(30)
cp_val = L30**4 + 28*L30**3 + 144*L30**2 + 224*L30 + 96
print(f"  x^4 + 28x^3 + 144x^2 + 224x + 96 at L(30) = {mpmath.nstr(cp_val, 10)}")

# Also try: does the degree-4 poly from earlier work for delta(2310)?
print("\n=== Cross-check: earlier degree-4 for delta(2310) ===")
d2310 = get_delta(2310)
# 80 - 1256835*d - 173164*d^2 - 2255152*d^3 - 1500553*d^4
val = 80 - 1256835*d2310 - 173164*d2310**2 - 2255152*d2310**3 - 1500553*d2310**4
print(f"  80 - 1256835d - 173164d^2 - 2255152d^3 - 1500553d^4 = {mpmath.nstr(val, 10)}")

# Try: minimal poly of delta(2310) over Q(sqrt(2))
# i.e. PSLQ with basis [1, d, d^2, ..., sqrt(2), sqrt(2)*d, sqrt(2)*d^2, ...]
print("\n=== PSLQ over Q(sqrt(2)) for delta(2310) ===")
s2 = mpmath.sqrt(2)
for deg in range(1, 8):
    vec = []
    for k in range(deg + 1):
        vec.append(d2310**k)
    for k in range(deg + 1):
        vec.append(s2 * d2310**k)
    rel = mpmath.pslq(vec, maxcoeff=10**8, maxsteps=10000)
    if rel is not None:
        n = deg + 1
        rat_part = rel[:n]
        irr_part = rel[n:]
        res = sum(rat_part[k] * d2310**k for k in range(n)) + sum(irr_part[k] * s2 * d2310**k for k in range(n))
        if abs(res) < mpmath.mpf('1e-30'):
            print(f"  Over Q(sqrt(2)), degree {deg}:")
            print(f"    Rational part:    {rat_part}")
            print(f"    sqrt(2) part:     {irr_part}")
            print(f"    Residual: {mpmath.nstr(res, 8)}")
            break
else:
    print("  No relation found up to degree 7 over Q(sqrt(2))")

# Same for delta(30)
print("\n=== PSLQ over Q(sqrt(2)) for delta(30) ===")
d30 = get_delta(30)
for deg in range(1, 8):
    vec = []
    for k in range(deg + 1):
        vec.append(d30**k)
    for k in range(deg + 1):
        vec.append(s2 * d30**k)
    rel = mpmath.pslq(vec, maxcoeff=10**8, maxsteps=10000)
    if rel is not None:
        n = deg + 1
        rat_part = rel[:n]
        irr_part = rel[n:]
        res = sum(rat_part[k] * d30**k for k in range(n)) + sum(irr_part[k] * s2 * d30**k for k in range(n))
        if abs(res) < mpmath.mpf('1e-30'):
            print(f"  Over Q(sqrt(2)), degree {deg}:")
            print(f"    Rational part:    {rat_part}")
            print(f"    sqrt(2) part:     {irr_part}")
            print(f"    Residual: {mpmath.nstr(res, 8)}")
            break
else:
    print("  No relation found up to degree 7 over Q(sqrt(2))")
