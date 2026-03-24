"""
Quick test: Is (1/2 - L^2)/delta = sqrt(2)?
Answer: No. It equals sqrt(2) - delta, which is a tautology.
"""
import mpmath
mpmath.mp.dps = 50

sqrt2 = mpmath.sqrt(2)
inv_sqrt2 = 1/sqrt2

# 50-digit eigenvalues from cache
data = {
    30:    ("-0.70710678118654739788847548553416381515025477737040",
            "0.00067893321456248026092356277738878228722378068577"),
    210:   ("-0.70704310150648590620971835868672331448806836621703",
            "0.000063679680061618191126003418125724796767571471442145"),
    2310:  ("-0.70704313880753837710647765865806007308626258504975",
            "0.000063651392461622893926053416153392131834560858413"),
}

print("=" * 70)
print("TEST: (1/2 - L^2) / delta  vs  sqrt(2)")
print("=" * 70)
print(f"sqrt(2) = {mpmath.nstr(sqrt2, 30)}")
print()

for m, (L_str, d_str) in sorted(data.items()):
    L = mpmath.mpf(L_str)
    delta = mpmath.mpf(d_str)

    half_minus_L2 = mpmath.mpf('0.5') - L**2
    ratio = half_minus_L2 / delta

    # The exact prediction from algebra:
    # (1/2 - L^2)/delta = sqrt(2) - delta
    predicted = sqrt2 - delta

    print(f"m = {m}:")
    print(f"  L           = {mpmath.nstr(L, 30)}")
    print(f"  delta       = {mpmath.nstr(delta, 20)}")
    print(f"  (1/2-L^2)/d = {mpmath.nstr(ratio, 30)}")
    print(f"  sqrt(2)     = {mpmath.nstr(sqrt2, 30)}")
    print(f"  sqrt(2) - d = {mpmath.nstr(predicted, 30)}")
    print(f"  ratio - sqrt(2)          = {mpmath.nstr(ratio - sqrt2, 10)}")
    print(f"  ratio - (sqrt(2) - d)    = {mpmath.nstr(ratio - predicted, 10)}")
    print(f"  => diff from sqrt(2) IS delta: {mpmath.nstr(abs(ratio - sqrt2) / delta, 10)}")
    print()

print("CONCLUSION:")
print("  (1/2 - L^2)/delta = sqrt(2) - delta  (EXACT, by algebra)")
print("  This is a tautology from L = -1/sqrt(2) + delta.")
print("  Error from sqrt(2) is exactly delta itself.")
print("  No new information. Just squaring the definition.")
