"""
Group Axiom Test: Additive vs Multiplicative Inverse on (Z/mZ)*
Tests whether the palindromic (additive) and group-theoretic (multiplicative)
involutions are synchronized at primorial moduli.
"""
import numpy as np

def coprime_residues(m):
    from math import gcd
    return sorted(r for r in range(1, m) if gcd(r, m) == 1)

def prime_factors(m):
    factors = []
    d = 2
    temp = m
    while d * d <= temp:
        if temp % d == 0:
            factors.append(d)
            while temp % d == 0:
                temp //= d
        d += 1
    if temp > 1:
        factors.append(temp)
    return factors

def legendre(a, p):
    """Legendre symbol (a/p)"""
    a = a % p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1

# ============================================================
# PART 1: The two involutions at m=30
# ============================================================
print("=" * 70)
print("PART 1: TWO INVOLUTIONS ON (Z/30Z)*")
print("=" * 70)

m = 30
cols = coprime_residues(m)
n = len(cols)
idx = {r: i for i, r in enumerate(cols)}

# Additive involution sigma: r -> m-r
sigma_map = {r: m - r for r in cols}
# Multiplicative involution tau: r -> r^{-1} mod m
tau_map = {r: pow(r, -1, m) for r in cols}
# Composition: r -> m - r^{-1}
comp_map = {r: m - pow(r, -1, m) for r in cols}

print(f"\n{'r':>3}  {'sigma(r)':>8}  {'tau(r)':>6}  {'sigma*tau(r)':>12}")
print("-" * 35)
for r in cols:
    print(f"{r:3d}  {sigma_map[r]:8d}  {tau_map[r]:6d}  {comp_map[r]:12d}")

# Build permutation matrices
sigma = np.zeros((n, n))
tau = np.zeros((n, n))
for i, r in enumerate(cols):
    sigma[i, idx[sigma_map[r]]] = 1
    tau[i, idx[tau_map[r]]] = 1

comp = sigma @ tau
commute = np.allclose(sigma @ tau, tau @ sigma)
print(f"\nDo sigma and tau commute? {commute}")

# Order of composition
power = comp.copy()
order = 1
while not np.allclose(power, np.eye(n)):
    power = power @ comp
    order += 1
    if order > 100:
        break
print(f"Order of sigma*tau: {order}")

# ============================================================
# PART 2: Character decomposition vs sector assignment
# ============================================================
print("\n" + "=" * 70)
print("PART 2: CHARACTERS vs SECTORS")
print("=" * 70)

odd_primes = [p for p in prime_factors(m) if p > 2]
print(f"\nOdd prime factors of m={m}: {odd_primes}")
print(f"{'r':>3}", end="")
for p in odd_primes:
    print(f"  {'chi_'+str(p):>6}", end="")
print(f"  {'product':>7}  {'add_sec':>7}  {'mult_sec':>8}  {'r*sigma(r)':>10}")
print("-" * 65)

for r in cols:
    chars = [legendre(r, p) for p in odd_primes]
    product = 1
    for c in chars:
        product *= c
    add_sec = "even" if r < m // 2 else "odd"
    mult_sec = "self" if tau_map[r] == r else "pair"
    # r * sigma(r) = r * (m-r) mod m = -r^2 mod m
    rs = (r * sigma_map[r]) % m
    print(f"{r:3d}", end="")
    for c in chars:
        print(f"  {c:6d}", end="")
    print(f"  {product:7d}  {add_sec:>7}  {mult_sec:>8}  {rs:10d}")

# ============================================================
# PART 3: THE REAL TEST - Do this at all primorial levels
# ============================================================
print("\n" + "=" * 70)
print("PART 3: PRIMORIAL TOWER - CROSSING STRUCTURE")
print("=" * 70)

primorials = [6, 30, 210, 2310]

for m in primorials:
    cols = coprime_residues(m)
    n = len(cols)
    half = m // 2
    odd_primes = [p for p in prime_factors(m) if p > 2]
    p_max = max(odd_primes)

    # Count self-inverse elements (r^2 = 1 mod m)
    self_inv = [r for r in cols if pow(r, 2, m) == 1]
    even_sector = [r for r in cols if r < half]
    odd_sector = [r for r in cols if r > half]

    # How many self-inverse in each additive sector?
    si_even = len([r for r in self_inv if r < half])
    si_odd = len([r for r in self_inv if r > half])

    # Chi_{p_max} decomposition
    chi_plus = [r for r in cols if legendre(r, p_max) == 1]
    chi_minus = [r for r in cols if legendre(r, p_max) == -1]

    print(f"\nm = {m}, phi(m) = {n}, odd primes = {odd_primes}")
    print(f"  Self-inverse elements: {len(self_inv)} / {n}")
    print(f"  In even sector: {si_even}, in odd sector: {si_odd}")
    print(f"  chi_{p_max}=+1: {len(chi_plus)}, chi_{p_max}=-1: {len(chi_minus)}")
    print(f"  Self-inv == chi_{p_max}=+1? {set(self_inv) == set(chi_plus)}")

    # The deep question: does sigma*tau preserve the distance matrix?
    # i.e. is d(sigma(tau(r)), sigma(tau(s))) == d(r,s)?
    if n <= 100:  # only test for small groups
        preserved = True
        for r in cols:
            for s in cols:
                d_orig = min(abs(r - s), m - abs(r - s))
                r2 = (m - pow(r, -1, m)) % m
                s2 = (m - pow(s, -1, m)) % m
                d_new = min(abs(r2 - s2), m - abs(r2 - s2))
                if d_orig != d_new:
                    preserved = False
                    break
            if not preserved:
                break
        print(f"  sigma*tau preserves distances? {preserved}")

    # NEW: does multiplication by a FIXED self-inverse element preserve distances?
    if n <= 100:
        for g in self_inv[:4]:
            pres = True
            for r in cols:
                for s in cols:
                    d_orig = min(abs(r - s), m - abs(r - s))
                    rg = (r * g) % m
                    sg = (s * g) % m
                    d_new = min(abs(rg - sg), m - abs(rg - sg))
                    if d_orig != d_new:
                        pres = False
                        break
                if not pres:
                    break
            if pres:
                print(f"  Multiplication by g={g} preserves distances: YES!")

# ============================================================
# PART 4: THE KEY INSIGHT - Additive involution AS a group element
# ============================================================
print("\n" + "=" * 70)
print("PART 4: IS THE ADDITIVE INVOLUTION A GROUP MULTIPLICATION?")
print("=" * 70)

for m in primorials:
    cols = coprime_residues(m)
    n = len(cols)

    # sigma(r) = m-r. Is there a group element g such that g*r = m-r mod m for all r?
    # g*r ≡ -r mod m => g ≡ -1 mod m => g = m-1
    g = m - 1
    from math import gcd
    if gcd(g, m) == 1:
        matches = all((g * r) % m == (m - r) % m for r in cols)
        is_self_inv = pow(g, 2, m) == 1
        chi_values = {p: legendre(g, p) for p in prime_factors(m) if p > 2}
        print(f"\nm={m}: sigma(r) = (m-1)*r mod m?  {matches}")
        print(f"  g = m-1 = {g}")
        print(f"  g^2 = 1 mod m? {is_self_inv}")
        print(f"  Legendre symbols of g={g}:", chi_values)

# ============================================================
# PART 5: THE PUNCHLINE
# ============================================================
print("\n" + "=" * 70)
print("PART 5: THE PUNCHLINE")
print("=" * 70)
print("""
The additive involution sigma: r -> m-r is NOT an independent operation.
It IS multiplication by g = m-1 = -1 in the group (Z/mZ)*.

sigma(r) = (-1) * r mod m

This means:
- sigma is a GROUP ELEMENT, not an external operation
- The palindromic decomposition D_sym -> D+ + D- is the decomposition 
  into EIGENSPACES of the group element g = -1
- D+ = eigenspace where chi(-1) = +1  (characters with chi(-1) = +1)
- D- = eigenspace where chi(-1) = -1  (characters with chi(-1) = -1)

For a character chi of (Z/mZ)*, chi(-1) = product of chi_p(-1) over odd primes p|m.
Since chi_p(-1) = (-1/p) = (-1)^{(p-1)/2}:
  - chi_p(-1) = +1 if p = 1 mod 4
  - chi_p(-1) = -1 if p = 3 mod 4

The PARITY of the number of primes p|m with p = 3 mod 4 determines the sign.
""")

for m in primorials:
    odd_primes = [p for p in prime_factors(m) if p > 2]
    g = m - 1
    for p in odd_primes:
        chi_p_neg1 = legendre(g, p)
        pmod4 = p % 4
        print(f"  m={m:5d}, p={p:2d}: p mod 4 = {pmod4}, chi_p(-1) = {chi_p_neg1:+d}")
    print()

print("""
THE CONNECTION TO THE DOUBLE HELIX:

The palindromic split D+/D- is the decomposition by the action of g = -1.
The Legendre character chi_p selects quadratic residues vs non-residues mod p.
The Double Helix says: the NEWEST prime p_new controls which FFT mode dominates.

chi_{p_new}(-1) = (-1)^{(p_new - 1)/2}

When p_new = 1 mod 4: chi_{p_new}(-1) = +1. The -1 element is "invisible" 
  to chi_{p_new}. The D+/D- split is ALIGNED with the p_new character.

When p_new = 3 mod 4: chi_{p_new}(-1) = -1. The -1 element FLIPS the 
  chi_{p_new} character. The D+/D- split is ANTI-ALIGNED.

This is the Double Helix: the alignment/anti-alignment between the 
palindromic involution (= multiplication by -1) and the Legendre character 
of the newest prime alternates with p mod 4.

The group element -1 is the BRIDGE between additive geometry and 
multiplicative algebra. It lives in both worlds simultaneously.
""")
