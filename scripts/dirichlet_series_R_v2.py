"""
dirichlet_series_R_v2.py — Deeper analysis of the Dirichlet series

Focus on:
1. Much higher bound (primes only + two-prime products dominate, no matrix needed)
2. Euler product structure: does R factor over primes?
3. The ratio R_Q/R_Z and whether it converges to something
4. The v_3 structure along the primorial chain
5. Honest assessment of convergence
"""

from fractions import Fraction
from math import gcd, log
import sys

def sieve_primes(n):
    """Simple sieve of Eratosthenes."""
    is_prime = [True] * (n + 1)
    is_prime[0] = is_prime[1] = False
    for i in range(2, int(n**0.5) + 1):
        if is_prime[i]:
            for j in range(i*i, n + 1, i):
                is_prime[j] = False
    return [i for i in range(2, n + 1) if is_prime[i]]

def R_single(p):
    return Fraction(-((p - 1)**2 - 2), 2)

def R_two_prime(p, q):
    num = -3 * p * (p - 2) * q**2 + 2 * p * (3 * p - 7) * q + 3
    return Fraction(num, 6)

# ============================================================
# Compute all terms: single primes and two-prime products
# up to m = 10000 (no matrix computation needed)
# ============================================================

BOUND = 10000
primes = sieve_primes(BOUND)
odd_primes = [p for p in primes if p >= 3]

print(f"Odd primes up to {BOUND}: {len(odd_primes)}")
print(f"=" * 80)

# Collect all terms: {m: R(m)}
terms = {}

# Single primes
for p in odd_primes:
    terms[p] = R_single(p)

# Two-prime products pq with pq <= BOUND
for i, p in enumerate(odd_primes):
    for q in odd_primes[i+1:]:
        m = p * q
        if m > BOUND:
            break
        terms[m] = R_two_prime(p, q)

print(f"Total terms (1-prime + 2-prime, m <= {BOUND}): {len(terms)}")
n_single = sum(1 for m in terms if len([d for d in range(2, m) if m % d == 0]) == 0 or m in odd_primes)
# Actually just count
n_1prime = len(odd_primes)
n_2prime = len(terms) - n_1prime
print(f"  Single primes: {n_1prime}")
print(f"  Two-prime products: {n_2prime}")

# ============================================================
# Dirichlet series at s=3, cumulative by m
# ============================================================

print(f"\n{'='*80}")
print("CONVERGENCE OF R(3) — cumulative by m")
print(f"{'='*80}")

sorted_m = sorted(terms.keys())
cumsum = 0.0
cum_int = 0.0
cum_frac = 0.0

checkpoints = [10, 25, 50, 100, 200, 500, 1000, 2000, 5000, len(sorted_m)]
print(f"{'N':>6} {'m_max':>7} {'R(3)':>18} {'R_Z(3)':>18} {'R_Q(3)':>18} {'last term':>12}")
print("-" * 85)

for i, m in enumerate(sorted_m):
    r = terms[m]
    t = float(r) / (m ** 3)
    cumsum += t
    if r.denominator == 1:
        cum_int += t
    else:
        cum_frac += t

    if (i + 1) in checkpoints or i == len(sorted_m) - 1:
        print(f"{i+1:>6} {m:>7} {cumsum:>18.12f} {cum_int:>18.12f} {cum_frac:>18.12f} {t:>12.2e}")

print(f"\nFinal R(3)   = {cumsum:.15f}")
print(f"Final R_Z(3) = {cum_int:.15f}")
print(f"Final R_Q(3) = {cum_frac:.15f}")

# ============================================================
# Does R_Q/R_Z converge?
# ============================================================

print(f"\n{'='*80}")
print("RATIO R_Q(3)/R_Z(3) — convergence")
print(f"{'='*80}")

cumsum = 0.0
cum_int = 0.0
cum_frac = 0.0

checkpoints_set = set([10, 25, 50, 100, 200, 500, 1000, 2000, 5000, len(sorted_m)])
print(f"{'N':>6} {'m_max':>7} {'R_Q/R_Z':>18}")
print("-" * 35)

for i, m in enumerate(sorted_m):
    r = terms[m]
    t = float(r) / (m ** 3)
    if r.denominator == 1:
        cum_int += t
    else:
        cum_frac += t

    if (i + 1) in checkpoints_set:
        ratio = cum_frac / cum_int if abs(cum_int) > 1e-15 else 0
        print(f"{i+1:>6} {m:>7} {ratio:>18.12f}")

# ============================================================
# Try to identify R(3) as an Euler product
# ============================================================

print(f"\n{'='*80}")
print("EULER PRODUCT ANALYSIS")
print(f"{'='*80}")

# If R were multiplicative (it's not), R(s) would be prod_p (1 + R(p)/p^s)
# But R is NOT multiplicative. Still, the single-prime sum dominates.
# Let's see what the single-prime-only sum gives.

sum_1prime = sum(float(R_single(p)) / p**3 for p in odd_primes)
sum_2prime = sum(float(terms[m]) / m**3 for m in sorted_m if m not in set(odd_primes))

print(f"Sum over single primes only:     {sum_1prime:.15f}")
print(f"Sum over two-prime products only: {sum_2prime:.15f}")
print(f"Total:                            {sum_1prime + sum_2prime:.15f}")
print(f"Ratio (2-prime)/(1-prime):        {sum_2prime/sum_1prime:.12f}")

# The single-prime sum: sum_p R(p)/p^3 = sum_p -((p-1)^2 - 2)/(2p^3)
#                     = -1/2 * sum_p (p^2 - 2p - 1)/p^3
#                     = -1/2 * [sum 1/p - 2 sum 1/p^2 - sum 1/p^3]
# Wait: (p^2 - 2p - 1)/p^3 = 1/p - 2/p^2 - 1/p^3
# So sum_p R(p)/p^3 = -1/2 * [P(1) - 2*P(2) - P(3)]
# where P(s) = sum over primes 1/p^s (the prime zeta function)

# P(1) diverges! So R(3) from single primes alone diverges...
# unless we're summing over odd primes only (starting at 3).

# Actually R(p)/p^3 ~ -p^2/(2p^3) = -1/(2p) for large p
# So sum R(p)/p^3 ~ -1/2 * sum 1/p which DIVERGES.

# This means R(3) does NOT converge. The abscissa is > 3.

print(f"\n{'='*80}")
print("CONVERGENCE TEST — tail behavior")
print(f"{'='*80}")

# R(p) ~ -p^2/2. So R(p)/p^s ~ -1/(2*p^(s-2)).
# Convergence requires s-2 > 1, i.e., s > 3.
# At s=3 exactly, sum 1/p diverges (Mertens).
# So the series diverges at s=3!

print("R(p) ~ -p^2/2 for large p")  
print("=> R(p)/p^s ~ -1/(2*p^(s-2))")
print("=> Convergence requires s > 3 (prime sum diverges at s-2=1)")
print("=> R(3) DIVERGES (logarithmically, like Mertens' theorem)")

# Let's verify: partial sum should grow like -1/2 * log(log(p_max))
import math

print(f"\nVerification of logarithmic divergence at s=3:")
cumsum_primes = 0.0
for p in odd_primes:
    cumsum_primes += float(R_single(p)) / p**3

    if p in [101, 503, 1009, 2003, 5003, 9973]:
        mertens_approx = -0.5 * (log(log(p)) - log(log(3)))
        print(f"  p={p:>5}: sum = {cumsum_primes:.8f}, "
              f"-1/2*(ln ln p - ln ln 3) = {mertens_approx:.8f}")

# ============================================================
# Try s = 4 (should converge)
# ============================================================

print(f"\n{'='*80}")
print("R(4) — CONVERGENT REGIME")
print(f"{'='*80}")

for s in [4.0, 5.0]:
    total = sum(float(terms[m]) / m**s for m in sorted_m)
    total_int = sum(float(terms[m]) / m**s for m in sorted_m if terms[m].denominator == 1)
    total_frac = sum(float(terms[m]) / m**s for m in sorted_m if terms[m].denominator > 1)

    print(f"\ns = {s}:")
    print(f"  R(s)     = {total:.15f}")
    print(f"  R_Z(s)   = {total_int:.15f}")
    print(f"  R_Q(s)   = {total_frac:.15f}")
    print(f"  R_Q/R_Z  = {total_frac/total_int:.12f}")

    # For single primes at s=4:
    # sum R(p)/p^4 = -1/2 * sum (p^2 - 2p - 1)/p^4
    #             = -1/2 * [P(2) - 2*P(3) - P(4)]
    # where P(s) = sum over odd primes 1/p^s
    # P(2) = sum 1/p^2 (odd primes) = sum_all 1/p^2 - 1/4
    #       = (1 - 6/pi^2)^{-1}... no.
    # Actually: sum_p 1/p^2 = P(2) ≈ 0.4522 (prime zeta) 
    # Odd prime P(2) = P(2) - 1/4 ≈ 0.2022

    # Check known constant matches for R(4)
    pi = math.pi
    zeta3 = 1.2020569031595942
    known = {
        "-1/2 * P_odd(2)": None,  # would need prime zeta
        "-pi^2/6": -pi**2/6,
        "-pi^4/90": -pi**4/90,
        "-pi^4/180": -pi**4/180,
        "-zeta(3)/pi^2": -zeta3/pi**2,
        "-1/24": -1.0/24,
        "-1/20": -1.0/20,
        "-1/22": -1.0/22,
        "-1/21": -1.0/21,
    }

    print(f"  Comparison:")
    for name, val in known.items():
        if val is None:
            continue
        r = total / val
        if 0.5 < abs(r) < 2.0:
            print(f"    R({s})/({name}) = {r:.8f}")

# ============================================================
# The REAL question: Euler product form at s=4
# ============================================================

print(f"\n{'='*80}")
print("EULER PRODUCT PROBE AT s=4")
print(f"{'='*80}")

# If R had an Euler product: R(s) = prod_p F_p(s) for some local factor F_p
# The local factor at prime p would include R(p)/p^s + sum_{q>p} R(pq)/(pq)^s + ...
# Since R is NOT multiplicative, there's no clean Euler product.
# But we can check: does the 2-prime contribution factor?

# For two-prime sum at s=4:
# sum_{p<q} R(pq)/(pq)^4
# R(pq) = [-3p(p-2)q^2 + 2p(3p-7)q + 3]/6
# The leading term at large q: R(pq) ~ -p(p-2)q^2/2
# So R(pq)/(pq)^4 ~ -p(p-2)q^2 / (2 p^4 q^4) = -(p-2)/(2p^3 q^2)
# Sum over q: ~ -(p-2)/(2p^3) * P_>p(2)
# This looks like it factors!

print("Two-prime sum decomposition test:")
print("If R(pq)/(pq)^s factors, we expect sum_q R(pq)/(pq)^s to be a function of p only")
print()

s = 4.0
for p in [3, 5, 7, 11, 13]:
    local_sum = 0.0
    count = 0
    for q in odd_primes:
        if q == p:
            continue
        m = p * q
        if m > BOUND:
            break
        r = R_two_prime(min(p,q), max(p,q))
        local_sum += float(r) / m**s
        count += 1

    # Compare to expected: ~ -(p-2)/(2p^3) * sum_q 1/q^2
    approx = -(p-2) / (2 * p**3) * sum(1.0/q**2 for q in odd_primes if q != p and q <= BOUND//p)
    print(f"  p={p:>3}: actual sum = {local_sum:.10f} ({count} terms), "
          f"leading approx = {approx:.10f}, ratio = {local_sum/approx:.6f}")

# ============================================================
# v_3 structure: what's the pattern?
# ============================================================

print(f"\n{'='*80}")
print("v_3 PATTERN FOR R(3q)")
print(f"{'='*80}")

def v3(n):
    """3-adic valuation of a Fraction."""
    if n == 0:
        return float('inf')
    num = abs(n.numerator)
    den = n.denominator
    v = 0
    while num % 3 == 0:
        num //= 3
        v += 1
    while den % 3 == 0:
        den //= 3
        v -= 1
    return v

# R(3q) = -(3q^2 - 4q - 1)/2
# v_3(R(3q)) = v_3(3q^2 - 4q - 1) = v_3(3q^2 - 4q - 1)
# Since q != 3: q^2 ≡ 1 (mod 3), so 3q^2 ≡ 0, -4q ≡ 2q, -1 ≡ 2
# 3q^2 - 4q - 1 ≡ -4q - 1 ≡ 2q + 2 ≡ 2(q+1) (mod 3)
# So v_3 = 1 + v_3(q^2 - (4/3)q - 1/3) ... let me just compute

print(f"{'q':>5} {'3q^2-4q-1':>15} {'v_3':>5} {'q mod 9':>8} {'q mod 27':>8}")
print("-" * 50)

v3_counts = {}
for q in odd_primes[:50]:
    if q == 3:
        continue
    val = 3*q*q - 4*q - 1
    v = 0
    temp = abs(val)
    while temp % 3 == 0:
        temp //= 3
        v += 1
    qmod9 = q % 9
    qmod27 = q % 27
    v3_counts[v] = v3_counts.get(v, 0) + 1
    if v >= 2:
        print(f"{q:>5} {val:>15} {v:>5} {qmod9:>8} {qmod27:>8}")

print(f"\nv_3 distribution: {v3_counts}")
print(f"\nHigh-v_3 primes are those where 3q^2 - 4q - 1 = 0 (mod 9)")
print(f"3q^2 - 4q - 1 mod 9:")

for r in range(1, 9):
    if gcd(r, 3) == 1:  # coprime to 3
        val = (3*r*r - 4*r - 1) % 9
        print(f"  q = {r} mod 9: 3q^2-4q-1 = {val} mod 9")

print(f"\nDone.")
