"""
The zero-waste column is always p# - 1.
Prove it algebraically and check the next level.
"""

from math import gcd

primorials = [
    (30, [2, 3, 5]),
    (210, [2, 3, 5, 7]),
    (2310, [2, 3, 5, 7, 11]),
    (30030, [2, 3, 5, 7, 11, 13]),
]

for m, prime_factors in primorials:
    cols = sorted([r for r in range(1, m) if gcd(r, m) == 1])
    candidate = m - 1  # p# - 1
    
    # Is m-1 admissible? Check gcd(m-1, m)
    # m-1 is always coprime to m (trivially), so YES.
    
    # For c = P - 1 - (m-1) = P - m  ≡  P (mod m)
    # So c mod m = P mod m for all target primes P.
    # Since P is in an admissible column, P mod m is coprime to m.
    # Therefore c mod m is coprime to m. QED for all P columns.
    
    # Verify:
    all_coprime = True
    for P_col in cols:
        c = (P_col - 1 - candidate) % m
        if c == 0:
            # c = 0 means P = m, which for P > m is actually c = m ≡ 0,
            # but we compute (P_col - 1 - candidate) % m
            # P_col - 1 - (m-1) = P_col - m ≡ P_col (mod m)
            pass
        if c != 0 and gcd(c, m) != 1:
            all_coprime = False
    
    # Algebraic proof:
    # p1 = m - 1
    # c = P - 1 - p1 = P - 1 - (m - 1) = P - m
    # c mod m = (P - m) mod m = P mod m
    # P is prime > m (for large enough P), so P mod m is coprime to m.
    # Therefore c mod m is coprime to m. ∎
    
    # BUT: c = P - m. For P in the first octave above m, c = P - m is SMALL.
    # e.g., if m = 30 and P = 31, c = 1 which is coprime to 30. Good.
    # The c residue is exactly the P residue, so it inherits full coprimality.
    
    print(f"m = {m:>5} (= {'*'.join(str(p) for p in prime_factors)})")
    print(f"  m - 1 = {candidate}")
    print(f"  All c coprime to m: {all_coprime}")
    print(f"  Algebraic: c ≡ P (mod m), and P coprime to m → c coprime to m. ∎")
    print()

print("=" * 70)
print("THE PROOF")
print("=" * 70)
print("""
For any primorial m = p#, column (m-1) is the unique "perfect shield."

Proof: Let p1 ≡ (m-1) (mod m). Then for any target prime P:
    c = P - 1 - p1
    c ≡ P - 1 - (m-1) ≡ P - m ≡ P  (mod m)

Since P is prime and P > m, we have gcd(P, m) = 1.
Therefore gcd(c, m) = gcd(P mod m, m) = 1.

Every c remainder inherits P's coprimality to the primorial. ∎

The "zero-waste" column sequence is: 29, 209, 2309, 30029, ...
In general: p# - 1 for each primorial p#.

This is trivial. It's not a fractal or a ghost. The column (m-1) 
maps c directly to P's residue class by construction.

Gemini was right that the column recurses, but the mechanism is 
elementary: subtracting (m-1) is the same as adding 1 modulo m,
so c mod m = (P - m) mod m = P mod m.
""")

# Empirical hit rates to confirm
print("=" * 70)
print("EMPIRICAL CONFIRMATION: col 29 vs col 209 at mod 210")
print("=" * 70)
print("""
From Part 3 of the fractal test:
  col  29 (mod 210): hit rate 0.8576, coprime 40/48
  col 209 (mod 210): hit rate 0.9250, coprime 48/48
  
  Improvement: +7.9% (from eliminating 7-divisible c values)
  
  col 29 at mod 30: 8/8 coprime → "perfect"
  col 29 at mod 210: 40/48 coprime → loses 8 slots to factor 7
  col 209 at mod 210: 48/48 coprime → inherits P's coprimality
  
The empirical hit rate tracks coprimality fraction almost linearly:
  40/48 = 0.833 → hit rate 0.857
  48/48 = 1.000 → hit rate 0.925
  
The ~7.5% gap between 0.925 and 1.000 is the shadow of primes 
11, 13, 17, ... that mod 210 doesn't sieve for.
""")
