"""
Degree cross-check v3: Full-precision eigenvalues from cache.
Find TRUE minimal polynomial degree for L at each primorial level.
Also test over Q(sqrt(2)).
"""
import mpmath, json, os
mpmath.mp.dps = 80

cache_path = os.path.join(os.path.dirname(__file__), 'eigenvalue_cache.json')
with open(cache_path, encoding='utf-8') as f:
    cache = json.load(f)

def get_L(m):
    return mpmath.mpf(cache[f'm={m}']['max_eigenvalue'])

def get_delta(m):
    return get_L(m) - (-1/mpmath.sqrt(2))

print("=== Eigenvalues (50-digit) ===")
for m in [30, 210, 2310]:
    L = get_L(m)
    d = get_delta(m)
    print(f"  m={m}: L = {mpmath.nstr(L, 40)}")
    print(f"         delta = {mpmath.nstr(d, 20)}")

# CrossCheck: known CharPoly for m=30
L30 = get_L(30)
cp_val = L30**4 + 28*L30**3 + 144*L30**2 + 224*L30 + 96
print(f"\nCharPoly(D_odd(30)) at L(30) = {mpmath.nstr(cp_val, 10)}")

# ==== PSLQ over Q for L(m) ====
print("\n=== PSLQ over Q for L(m) — degree search ===")
for m in [30, 210, 2310]:
    L = get_L(m)
    found = False
    for deg in range(1, 13):
        vec = [L**k for k in range(deg + 1)]
        rel = mpmath.pslq(vec, maxcoeff=10**8, maxsteps=10000)
        if rel is not None:
            res = sum(c * L**k for k, c in enumerate(rel))
            if abs(res) < mpmath.mpf('1e-30'):
                print(f"  m={m} L: degree {deg}")
                print(f"    coeffs = {rel}")
                print(f"    residual = {mpmath.nstr(res, 8)}")
                found = True
                break
    if not found:
        print(f"  m={m} L: no relation deg <= 12 over Q")

# ==== PSLQ over Q for delta(m) ====
print("\n=== PSLQ over Q for delta(m) — degree search ===")
for m in [30, 210, 2310]:
    d = get_delta(m)
    found = False
    for deg in range(1, 13):
        vec = [d**k for k in range(deg + 1)]
        rel = mpmath.pslq(vec, maxcoeff=10**8, maxsteps=10000)
        if rel is not None:
            res = sum(c * d**k for k, c in enumerate(rel))
            if abs(res) < mpmath.mpf('1e-30'):
                print(f"  m={m} delta: degree {deg}")
                print(f"    coeffs = {rel}")
                print(f"    residual = {mpmath.nstr(res, 8)}")
                found = True
                break
    if not found:
        print(f"  m={m} delta: no relation deg <= 12 over Q")

# ==== PSLQ over Q(sqrt(2)) for delta(m) ====
# Basis: [1, d, d^2, ..., d^k, sqrt2, sqrt2*d, ..., sqrt2*d^k]
print("\n=== PSLQ over Q(sqrt(2)) for delta(m) ===")
s2 = mpmath.sqrt(2)
for m in [30, 210, 2310]:
    d = get_delta(m)
    found = False
    for deg in range(1, 8):
        vec = []
        for k in range(deg + 1):
            vec.append(d**k)
        for k in range(deg + 1):
            vec.append(s2 * d**k)
        rel = mpmath.pslq(vec, maxcoeff=10**8, maxsteps=10000)
        if rel is not None:
            n = deg + 1
            rp = rel[:n]
            ip = rel[n:]
            res = sum(rp[k] * d**k for k in range(n)) + sum(ip[k] * s2 * d**k for k in range(n))
            if abs(res) < mpmath.mpf('1e-30'):
                print(f"  m={m}: degree {deg} over Q(sqrt(2))")
                print(f"    Q-part:     {rp}")
                print(f"    sqrt2-part: {ip}")
                print(f"    residual = {mpmath.nstr(res, 8)}")
                found = True
                break
    if not found:
        print(f"  m={m}: no relation deg <= 7 over Q(sqrt(2))")

# ==== KEY: Does the ORIGINAL degree-4 poly work on delta(2310)? ====
print("\n=== Original degree-4 poly on delta(2310) ===")
d2310 = get_delta(2310)
# From theorem_A_collapse.py: 80 - 1256835*d - 173164*d^2 - 2255152*d^3 - 1500553*d^4
val = 80 - 1256835*d2310 - 173164*d2310**2 - 2255152*d2310**3 - 1500553*d2310**4
print(f"  P(delta(2310)) = {mpmath.nstr(val, 15)}")
print(f"  |P| = {mpmath.nstr(abs(val), 6)}")
# If this is ~10^-26, the degree-4 relation IS valid
# If this is O(1) or O(10^-2), it's spurious

# Also test on delta(210) and delta(30) — should NOT be zero
d210 = get_delta(210)
d30 = get_delta(30)
val210 = 80 - 1256835*d210 - 173164*d210**2 - 2255152*d210**3 - 1500553*d210**4
val30 = 80 - 1256835*d30 - 173164*d30**2 - 2255152*d30**3 - 1500553*d30**4
print(f"  P(delta(210))  = {mpmath.nstr(val210, 15)}")
print(f"  P(delta(30))   = {mpmath.nstr(val30, 15)}")
