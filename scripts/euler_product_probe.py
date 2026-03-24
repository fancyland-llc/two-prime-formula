"""
euler_product_probe.py — Test Euler product candidates for δ∞

The deficit δ∞ ≈ 6.36514 × 10⁻⁵ is the limit of a sequence of algebraic
numbers defined by max eigenvalues of D_odd blocks at primorial levels.

Strategy: products over primes of the form ∏(1 - f(p)/p^s) are the natural
objects in this arena. We test hundreds of candidates systematically.

The key insight: δ(m_k) is determined by the block D_odd(m_k) whose size
is φ(m_k)/2. The eigenvalues of integer matrices with entries ~ m have
characteristic polynomials with coefficients ~ m^N. The *ratio* of the
max eigenvalue to -1/√2 is what produces δ. So δ is a correction term
encoding the difference between the primorial geometry and the circle.

We know:
  δ(210) = 6.3680 × 10⁻⁵  (50-digit, dominant contribution from p=7)
  δ∞     ≈ 6.36514 × 10⁻⁵  (Aitken estimate)
"""

import mpmath
mpmath.mp.dps = 50

# Target values
delta_210  = mpmath.mpf('6.3679680061618191126003418125724796767571471442145e-5')
delta_2310 = mpmath.mpf('6.3651392461622893926053416153392131834560858413e-5')
delta_aitken = mpmath.mpf('6.36514e-5')  # 5 sig figs from Aitken

# For testing, we'll use delta_210 (our best 50-digit value closest to limit)
# and delta_2310 (also 50-digit)
targets = {
    "delta(210)":  delta_210,
    "delta(2310)": delta_2310,
}

sqrt2 = mpmath.sqrt(2)
pi = mpmath.pi
log2 = mpmath.log(2)
euler = mpmath.euler  # Euler-Mascheroni gamma
catalan = mpmath.catalan  # Catalan's constant G

print("=" * 70)
print("EULER PRODUCT PROBE FOR delta_inf")
print("=" * 70)

# =====================================================================
# PART 1: Euler products over primes
# =====================================================================
print("\n--- PART 1: Euler products over ALL primes ---")

primes = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
          59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113,
          127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181,
          191, 193, 197, 199, 211, 223, 227, 229, 233, 239, 241, 251]

def euler_product(f, primes_list):
    """Compute product of f(p) over primes."""
    result = mpmath.mpf(1)
    for p in primes_list:
        result *= f(p)
    return result

def euler_product_odd(f, primes_list):
    """Compute product of f(p) over ODD primes only."""
    result = mpmath.mpf(1)
    for p in primes_list:
        if p > 2:
            result *= f(p)
    return result

candidates = []

# Type 1: ∏(1 - 1/p^s) for various s
for s in [2, 3, 4, 5, 6]:
    val = euler_product(lambda p: 1 - mpmath.mpf(1)/p**s, primes)
    candidates.append((f"prod(1-1/p^{s})", val))
    val_odd = euler_product_odd(lambda p: 1 - mpmath.mpf(1)/p**s, primes)
    candidates.append((f"prod_odd(1-1/p^{s})", val_odd))

# Type 2: ∏(1 - chi(p)/p^s) where chi(p) = (-1)^((p-1)/2) = Legendre symbol
def chi_minus4(p):
    """Non-principal character mod 4: +1 if p≡1(4), -1 if p≡3(4), 0 if p=2."""
    if p == 2: return 0
    return 1 if p % 4 == 1 else -1

for s in [2, 3, 4]:
    val = euler_product_odd(lambda p: 1 - mpmath.mpf(chi_minus4(p))/p**s, primes)
    candidates.append((f"prod_odd(1-chi4(p)/p^{s})", val))

# Type 3: ∏(1 - 2/p^s)
for s in [2, 3]:
    val = euler_product_odd(lambda p: 1 - mpmath.mpf(2)/p**s, primes)
    candidates.append((f"prod_odd(1-2/p^{s})", val))

# Type 4: ∏(p/(p+1)) and ∏((p-1)/(p+1))
val = euler_product_odd(lambda p: mpmath.mpf(p)/(p+1), primes)
candidates.append(("prod_odd(p/(p+1))", val))
val = euler_product_odd(lambda p: mpmath.mpf(p-1)/(p+1), primes)
candidates.append(("prod_odd((p-1)/(p+1))", val))

# Type 5: ∏(1 - 1/(p(p-1))) — related to primorial totient
val = euler_product_odd(lambda p: 1 - mpmath.mpf(1)/(p*(p-1)), primes)
candidates.append(("prod_odd(1-1/p(p-1))", val))

# Type 6: 6/pi^2 (= 1/zeta(2)) and variants
candidates.append(("6/pi^2", 6/pi**2))
candidates.append(("1/zeta(3)", 1/mpmath.zeta(3)))
candidates.append(("1/zeta(4)", 1/mpmath.zeta(4)))

# Now: for each candidate, test if delta = c * candidate for simple c
print(f"\n  {'Candidate':40} {'Value':>25} {'d(210)/val':>20} {'d(2310)/val':>20}")
print("  " + "-" * 107)

for label, val in candidates:
    if abs(val) < 1e-100:
        continue
    r210 = delta_210 / val
    r2310 = delta_2310 / val
    print(f"  {label:40} {mpmath.nstr(val, 12):>25} {mpmath.nstr(r210, 10):>20} {mpmath.nstr(r2310, 10):>20}")


# =====================================================================
# PART 2: Known constants and simple combinations
# =====================================================================
print("\n\n--- PART 2: Known constants ---")

known = {
    "1/pi^4":           1/pi**4,
    "1/pi^5":           1/pi**5,
    "1/(2*pi^4)":       1/(2*pi**4),
    "1/(4*pi^4)":       1/(4*pi**4),
    "6/pi^4":           6/pi**4,
    "G/pi^2":           catalan/pi**2,
    "G/pi^3":           catalan/pi**3,
    "G/(2*pi^3)":       catalan/(2*pi**3),
    "log2/pi^3":        log2/pi**3,
    "log2/(2*pi^3)":    log2/(2*pi**3),
    "gamma/pi^3":       euler/pi**3,
    "1/(pi^2*sqrt2)":   1/(pi**2*sqrt2),
    "gamma*log2/pi^3":  euler*log2/pi**3,
    "1/(8*pi^3)":       1/(8*pi**3),
    "1/(16*pi^3)":      1/(16*pi**3),
    "1/15015":          mpmath.mpf(1)/15015,  # = 1/(3*5*7*11*13)
    "1/30030":          mpmath.mpf(1)/30030,
    "2/30030":          mpmath.mpf(2)/30030,
    "1/15750":          mpmath.mpf(1)/15750,
    "1/15710":          mpmath.mpf(1)/15710,
    "1/15711":          mpmath.mpf(1)/15711,  # 1/delta ≈ 15711
}

print(f"\n  {'Expression':25} {'Value':>25} {'delta(210)/val':>20} {'Match?':>10}")
print("  " + "-" * 82)

for label, val in known.items():
    if abs(val) < 1e-100:
        continue
    ratio = delta_210 / val
    # Check if ratio is close to a simple integer or fraction
    r_float = float(ratio)
    near_int = round(r_float)
    frac_err = abs(r_float - near_int) / max(abs(near_int), 1) if near_int != 0 else 999
    match = "~" + str(near_int) if frac_err < 0.01 else ""
    print(f"  {label:25} {mpmath.nstr(val, 12):>25} {r_float:>20.6f} {match:>10}")


# =====================================================================
# PART 3: Partial Euler products (over primes dividing m only)
# =====================================================================
print("\n\n--- PART 3: Partial Euler products (primes in m_k) ---")
print("  These test if delta is determined by the primes IN the primorial.\n")

m_primes = {
    30:    [3, 5],       # odd primes in 30=2*3*5
    210:   [3, 5, 7],
    2310:  [3, 5, 7, 11],
    30030: [3, 5, 7, 11, 13],
}

for m, ps in sorted(m_primes.items()):
    print(f"  m = {m}, odd primes = {ps}")
    
    # ∏ 1/(p(p-1)) = 1/∏ p(p-1)
    prod_p_pm1 = 1
    for p in ps:
        prod_p_pm1 *= p * (p - 1)
    inv = mpmath.mpf(1) / prod_p_pm1
    print(f"    1/prod(p(p-1)) = 1/{prod_p_pm1} = {mpmath.nstr(inv, 15)}")
    
    # ∏ (p-2)/(p(p-1))
    val = mpmath.mpf(1)
    for p in ps:
        val *= mpmath.mpf(p-2) / (p*(p-1))
    print(f"    prod((p-2)/p(p-1)) = {mpmath.nstr(val, 15)}")
    
    # ∏ 1/(p^2 - 1) = ∏ 1/((p-1)(p+1))
    val2 = mpmath.mpf(1)
    for p in ps:
        val2 *= mpmath.mpf(1) / ((p-1)*(p+1))
    print(f"    1/prod((p^2-1)) = {mpmath.nstr(val2, 15)}")

    # ∏ (1 - 1/p^2)
    val3 = mpmath.mpf(1)
    for p in ps:
        val3 *= 1 - mpmath.mpf(1)/p**2
    print(f"    prod(1-1/p^2) = {mpmath.nstr(val3, 15)}")

    # phi(m)/(2m) * 1/prod_something
    phi_m = 1
    for p in [2] + ps:
        phi_m *= (p - 1)
    print(f"    phi(m)/(2m) = {phi_m}/{2*m} = {mpmath.nstr(mpmath.mpf(phi_m)/(2*m), 15)}")
    print()


# =====================================================================
# PART 4: Ratio analysis — what FRACTION of 1/√2 is δ?
# =====================================================================
print("\n--- PART 4: Ratio δ / (known quantities) ---")

inv_sqrt2 = 1/sqrt2
ratios = {
    "delta/inv_sqrt2":       delta_210 / inv_sqrt2,
    "delta*sqrt2":           delta_210 * sqrt2,
    "delta*2":               delta_210 * 2,
    "delta*pi":              delta_210 * pi,
    "delta*pi^2":            delta_210 * pi**2,
    "delta*6":               delta_210 * 6,
    "delta*12":              delta_210 * 12,
    "delta*24":              delta_210 * 24,  # = phi(210)/2
    "delta*240":             delta_210 * 240, # = phi(2310)/2
    "delta*2880":            delta_210 * 2880, # = phi(30030)/2
    "delta*prod(p-1)_odd":   delta_210 * (2*4*6*10*12),  # prod (p-1) for p=3..13
    "delta*prod(p)_odd":     delta_210 * (3*5*7*11*13),
    "delta*15015":           delta_210 * 15015,
    "delta*30030":           delta_210 * 30030,
    "delta*2310":            delta_210 * 2310,
    "delta*210":             delta_210 * 210,
    "delta*210^2":           delta_210 * 210**2,
}

print(f"\n  {'Expression':30} {'Value':>30}")
print("  " + "-" * 62)
for label, val in ratios.items():
    print(f"  {label:30} {mpmath.nstr(val, 25):>30}")


# =====================================================================
# PART 5: The BIG test — truncated Euler products matching δ(m_k)
# =====================================================================
print("\n\n--- PART 5: Truncated Euler products vs. actual deficits ---")
print("  If δ(m_k) = C * ∏_{p|m_k, p odd} f(p), what is f?")
print()

# We have 50-digit deficits for m=30, 210, 2310.
# delta(30) = 6.789332e-4
# delta(210) = 6.368e-5
# So delta(210)/delta(30) tells us the multiplicative factor from adding p=7.

delta_30 = mpmath.mpf('6.7893321456248026092356277738878228722378068577e-4')

r_7 = delta_210 / delta_30    # factor from adding p=7
r_11 = delta_2310 / delta_210  # factor from adding p=11

print(f"  delta(30)  = {mpmath.nstr(delta_30, 20)}")
print(f"  delta(210) = {mpmath.nstr(delta_210, 20)}")
print(f"  delta(2310) = {mpmath.nstr(delta_2310, 20)}")
print(f"  ratio 210/30 (added p=7)  = {mpmath.nstr(r_7, 20)}")
print(f"  ratio 2310/210 (added p=11) = {mpmath.nstr(r_11, 20)}")
print()

# Test: does ratio_7 = something involving 7?
print(f"  Ratio tests for p=7:")
print(f"    r_7 = {mpmath.nstr(r_7, 15)}")
print(f"    1/7 = {mpmath.nstr(mpmath.mpf(1)/7, 15)}")
print(f"    1/42 = {mpmath.nstr(mpmath.mpf(1)/42, 15)}")
print(f"    1/7^2 = {mpmath.nstr(mpmath.mpf(1)/49, 15)}")
print(f"    6/7^2 = {mpmath.nstr(mpmath.mpf(6)/49, 15)}")
print(f"    (7-2)/(7*6) = 5/42 = {mpmath.nstr(mpmath.mpf(5)/42, 15)}")
print(f"    r_7 * 42 = {mpmath.nstr(r_7 * 42, 15)}")
print(f"    r_7 * 49 = {mpmath.nstr(r_7 * 49, 15)}")
print(f"    r_7 * 7 = {mpmath.nstr(r_7 * 7, 15)}")

print(f"\n  Ratio tests for p=11:")
print(f"    r_11 = {mpmath.nstr(r_11, 15)}")
print(f"    1/11 = {mpmath.nstr(mpmath.mpf(1)/11, 15)}")
print(f"    1/110 = {mpmath.nstr(mpmath.mpf(1)/110, 15)}")
print(f"    1/11^2 = {mpmath.nstr(mpmath.mpf(1)/121, 15)}")
print(f"    r_11 * 110 = {mpmath.nstr(r_11 * 110, 15)}")
print(f"    r_11 * 121 = {mpmath.nstr(r_11 * 121, 15)}")
print(f"    r_11 * 11 = {mpmath.nstr(r_11 * 11, 15)}")

# The key question: after extracting the p-dependent factor,
# what's the BASE constant at m=30?
# If delta(m) ≈ C * prod_{p|m, p odd} f(p), then
# delta(30) = C * f(3) * f(5)
# delta(210) = C * f(3) * f(5) * f(7) => f(7) = delta(210)/delta(30)
# delta(2310) = C * f(3) * f(5) * f(7) * f(11) => f(11) = delta(2310)/delta(210)

print(f"\n\n  If delta is multiplicative:")
print(f"    f(7)  = delta(210)/delta(30)   = {mpmath.nstr(r_7, 20)}")
print(f"    f(11) = delta(2310)/delta(210) = {mpmath.nstr(r_11, 20)}")
print(f"    ratio f(7)/f(11) = {mpmath.nstr(r_7/r_11, 15)}")
print(f"    11/7 = {mpmath.nstr(mpmath.mpf(11)/7, 15)}")
print(f"    7*11 = 77, f(7)*f(11) = {mpmath.nstr(r_7*r_11, 15)}")

# PSLQ on the ratios
print("\n\n--- PART 6: PSLQ on delta ratios ---")

# Is ln(f(7)) a rational multiple of ln(f(11))?
lnr7 = mpmath.log(r_7)
lnr11 = mpmath.log(r_11)
print(f"  ln(f(7))  = {mpmath.nstr(lnr7, 20)}")
print(f"  ln(f(11)) = {mpmath.nstr(lnr11, 20)}")
print(f"  ln(f(7))/ln(f(11)) = {mpmath.nstr(lnr7/lnr11, 20)}")

# PSLQ: find integers a,b such that a*ln(r7) + b*ln(r11) + c = 0
vec = [lnr7, lnr11, mpmath.mpf(1)]
try:
    rel = mpmath.pslq(vec, maxcoeff=10000)
    if rel:
        print(f"  PSLQ [ln(r7), ln(r11), 1]: {rel}")
        a, b, c = rel
        print(f"  => {a}*ln(f(7)) + {b}*ln(f(11)) + {c} = 0")
        print(f"  => f(7)^{a} * f(11)^{b} = exp({-c})")
    else:
        print(f"  PSLQ: no relation found")
except:
    print(f"  PSLQ: failed")

# PSLQ: is r7 related to 1/p(p-1)?
# f(7) = r7, test: is r7 = a/(b*7^c)?
print(f"\n  Testing r7 against 7-based expressions:")
for a in range(1, 20):
    for b in [6, 7, 42, 49, 48, 56, 43, 36, 8, 12, 24, 30, 60, 120, 210, 2520]:
        val = mpmath.mpf(a) / b
        if abs(val - r_7) / r_7 < 0.001:
            print(f"    r7 ≈ {a}/{b} = {mpmath.nstr(val, 15)} (err = {mpmath.nstr(abs(val-r_7)/r_7, 6)})")

print(f"\n  Testing r11 against 11-based expressions:")
for a in range(1, 20):
    for b in [10, 11, 110, 121, 100, 120, 132, 99, 55, 22, 44, 66, 88, 112, 2310]:
        val = mpmath.mpf(a) / b
        if abs(val - r_11) / r_11 < 0.001:
            print(f"    r11 ≈ {a}/{b} = {mpmath.nstr(val, 15)} (err = {mpmath.nstr(abs(val-r_11)/r_11, 6)})")


# =====================================================================
# PART 7: Test L-function values
# =====================================================================
print("\n\n--- PART 7: Dirichlet L-function values ---")

# L(s, chi) for chi = chi_{-4} (the unique Dirichlet character mod 4)
# beta(s) = sum_{n=0}^inf (-1)^n/(2n+1)^s
# beta(1) = pi/4 (Leibniz)
# beta(2) = G = Catalan's constant = 0.9159655...
# L(2,chi_{-4}) = beta(2) = G

print(f"  Catalan G = {mpmath.nstr(catalan, 20)}")
print(f"  G/pi^2 = {mpmath.nstr(catalan/pi**2, 20)}")
print(f"  delta/G = {mpmath.nstr(delta_210/catalan, 20)}")
print(f"  delta*pi^2/G = {mpmath.nstr(delta_210*pi**2/catalan, 20)}")

# zeta(2) = pi^2/6
# L(2,chi_{-4}) = G
# Product: zeta(2) * L(2,chi_{-4}) = pi^2*G/6 = sum related to primes
# But we want something ~ 6e-5

# Try: 1/(zeta(2) * L(2,chi_{-4})) = 6/(pi^2 * G)
val = 6 / (pi**2 * catalan)
print(f"  6/(pi^2*G) = {mpmath.nstr(val, 20)}")
print(f"  delta / (6/(pi^2*G)) = {mpmath.nstr(delta_210/val, 15)}")

# Try: product of (1 - chi(p)/p^2) over odd primes
# = L(2,chi_{-4})^{-1}... no, that's not right
# ∏(1 - chi(p)/p^2) = 1/L(2,chi_{-4}) if chi is multiplicative
# Actually for Euler product: L(s,chi) = ∏_p 1/(1-chi(p)/p^s)
# So ∏(1-chi(p)/p^2) = 1/L(2,chi_{-4}) = 1/G

print(f"\n  1/G = {mpmath.nstr(1/catalan, 20)}")

# Try Mertens-like products
# ∏_{p <= x} (1 - 1/p) ~ 1/(e^gamma * ln(x)) (Mertens theorem)
# But that's for partial products, not full.

# Direct computation: ∏_{p odd} (1 - chi_{-4}(p)/p^2) truncated
val_trunc = mpmath.mpf(1)
for p in primes:
    if p > 2:
        val_trunc *= (1 - mpmath.mpf(chi_minus4(p))/p**2)
print(f"  prod(1-chi4(p)/p^2) for p<=251 = {mpmath.nstr(val_trunc, 20)}")
print(f"  1/prod = {mpmath.nstr(1/val_trunc, 20)}")
print(f"  delta * prod = {mpmath.nstr(delta_210 * val_trunc, 20)}")
print(f"  delta / prod = {mpmath.nstr(delta_210 / val_trunc, 20)}")

# =====================================================================
# PART 8: The structural insight — row sum normalization
# =====================================================================
print("\n\n--- PART 8: Structural — trace and dimension ---")

# tr(D_odd)/N for the first levels (from collapse.py):
# m=30:    tr/N = -7
# m=210:   tr/N = -53
# m=2310:  tr/N = -577
# m=30030: tr/N = -7508

# These are NOT the same as -m/2 or anything simple.
# But: max_eigenvalue / (tr/N) might reveal structure.

traces = {30: -7, 210: -53, 2310: -577, 30030: -7508}
Ns = {30: 4, 210: 24, 2310: 240, 30030: 2880}
deltas = {30: delta_30, 210: delta_210, 2310: delta_2310}

print(f"  {'m':>6} {'N':>6} {'tr/N':>8} {'delta':>20} {'delta*N':>20} {'delta*tr/N':>15}")
for m in [30, 210, 2310]:
    d = deltas[m]
    N = Ns[m]
    t = traces[m]
    print(f"  {m:>6} {N:>6} {t:>8} {mpmath.nstr(d, 12):>20} {mpmath.nstr(d*N, 12):>20} {mpmath.nstr(d*t, 12):>15}")

# delta * N:
# m=30: 6.789e-4 * 4 = 2.716e-3
# m=210: 6.368e-5 * 24 = 1.528e-3
# m=2310: 6.365e-5 * 240 = 1.528e-2
# Hmm, 210: 1.528e-3, 2310: 1.528e-2. Ratio = 10. That's phi(2310)/phi(210) = 480/48 = 10!
# And 30: 2.716e-3, 210: 1.528e-3. Ratio = 1.777... not clean.

print(f"\n  delta*N ratios between levels:")
for m1, m2 in [(30, 210), (210, 2310)]:
    r = (deltas[m2] * Ns[m2]) / (deltas[m1] * Ns[m1])
    print(f"    (d*N)_{m2} / (d*N)_{m1} = {mpmath.nstr(r, 15)}")

print("\n\nDone.")
