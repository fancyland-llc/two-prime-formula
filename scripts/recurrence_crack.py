"""
recurrence_crack.py — Crack the ℓ=5,7 recurrence structure

For ℓ=3: R(3p) = 3·R(p) - (p+1). Perfect. g₃(p) = p+1.
For ℓ=5: R(5p) has denominator 3. What's the recurrence?
For ℓ=7: Same question.

Key observation from denominator_hunt:
  - 3 divides m => R(m) is integer (3 is the FIRST odd prime)
  - 3 does NOT divide m, but m has 2+ prime factors => denominator is 3
  - 3,5 divide m but NOT 7, and m has 3+ prime factors => denominator involves 5 (m=231)

HYPOTHESIS: The denominator of R(m) is the product of the SMALLEST odd prime
NOT dividing m, raised to some power.

This script:
  1. Cracks the exact recurrence for R(ℓp) for ℓ=5,7
  2. Tests the "smallest missing odd prime" denominator hypothesis
  3. Maps the Galois-theoretic structure
"""

from math import gcd
from sympy import (
    Matrix, Rational, isprime, factorint, primerange,
    symbols, solve, simplify
)
from collections import defaultdict
import time


def compute_ratio_exact(m):
    coprimes = sorted([x for x in range(1, m) if gcd(x, m) == 1])
    phi = len(coprimes)
    if phi < 2 or phi % 2 != 0:
        return None
    pairs = [(r, m - r) for r in coprimes if r < m - r]
    half = len(pairs)
    if half == 0:
        return None
    idx = {x: i for i, x in enumerate(coprimes)}
    D = [[0] * phi for _ in range(phi)]
    for i in range(phi):
        for j in range(i + 1, phi):
            d = (coprimes[j] - coprimes[i]) % m
            d = min(d, m - d)
            D[i][j] = d
            D[j][i] = d
    D_even, D_odd = [], []
    for k in range(half):
        row_e, row_o = [], []
        xk, mxk = pairs[k]
        ik, jk = idx[xk], idx[mxk]
        for l in range(half):
            xl, mxl = pairs[l]
            il, jl = idx[xl], idx[mxl]
            se = D[ik][il] + D[ik][jl] + D[jk][il] + D[jk][jl]
            so = D[ik][il] - D[ik][jl] - D[jk][il] + D[jk][jl]
            row_e.append(se // 2)
            row_o.append(so // 2)
        D_even.append(row_e)
        D_odd.append(row_o)
    Me = Matrix(D_even)
    Mo = Matrix(D_odd)
    det_e = Me.det()
    det_o = Mo.det()
    if det_o == 0:
        return None
    R = Rational(det_e, det_o)
    return R


def R_single(p):
    return Rational(-((p - 1) ** 2 - 2), 2)


def main():
    print("=" * 100)
    print("  RECURRENCE CRACKER: Finding R(ℓp) = f(ℓ, p, R(p))")
    print("=" * 100)

    # ── Step 1: Gather data for ℓ=3,5,7 ──────────────────────────────
    test_primes = list(primerange(7, 80))  # companions: 7,11,13,...,79

    for ell in [3, 5, 7]:
        print(f"\n{'='*100}")
        print(f"  ℓ = {ell}")
        print(f"{'='*100}")

        data = []
        for p in test_primes:
            if p == ell:
                continue
            m = ell * p
            phi_m = (ell - 1) * (p - 1)
            half = phi_m // 2
            if half > 60:
                continue

            Rp = R_single(p)
            Rlp = compute_ratio_exact(m)
            if Rlp is None:
                continue

            g = ell * Rp - Rlp
            data.append((p, Rp, Rlp, g))

        if not data:
            continue

        # Display raw data
        print(f"\n  {'p':>4s}  {'R(p)':>10s}  {'R(ℓp)':>16s}  {'g=ℓR(p)-R(ℓp)':>18s}")
        print("-" * 60)
        for p, Rp, Rlp, g in data:
            print(f"  {p:>4d}  {str(Rp):>10s}  {str(Rlp):>16s}  {str(g):>18s}")

        # ── Try to express g as a rational function of p ───────────────
        # For ℓ=3, g = p+1 exactly.
        # For ℓ=5, g has denominator 3. So 3·g is an integer.
        # Hypothesis: 3·g = polynomial in p.

        denom_of_g = data[0][3].q
        print(f"\n  Denominator of g: {denom_of_g}")

        # Multiply g by its denominator to get integer sequence
        int_g = [(p, int(g * denom_of_g)) for p, _, _, g in data]
        print(f"\n  {denom_of_g}·g sequence:")
        for p, ig in int_g:
            print(f"    p={p:>4d}:  {denom_of_g}·g = {ig}")

        # Check if it's a polynomial in p
        # Try degree 1: a*p + b
        if len(int_g) >= 2:
            p0, g0 = int_g[0]
            p1, g1 = int_g[1]
            slope_r = Rational(g1 - g0, p1 - p0)
            intercept_r = Rational(g0) - slope_r * p0

            print(f"\n  Linear fit: {denom_of_g}·g = {slope_r}·p + {intercept_r}")
            all_linear = True
            for p, ig in int_g:
                pred = slope_r * p + intercept_r
                if pred != ig:
                    all_linear = False
                    print(f"    FAIL at p={p}: predicted {pred}, got {ig}")
                    break
            if all_linear:
                print(f"    Linear fit PERFECT for all {len(int_g)} points!")
                print(f"    g = ({slope_r}·p + {intercept_r}) / {denom_of_g}")
                a = Rational(slope_r, denom_of_g)
                b = Rational(intercept_r, denom_of_g)
                print(f"    g = {a}·p + {b}")
                print(f"    R({ell}p) = {ell}·R(p) - ({a}·p + {b})")
                continue

        # Try degree 2: a*p² + b*p + c
        if len(int_g) >= 3:
            p0, g0 = int_g[0]
            p1, g1 = int_g[1]
            p2, g2 = int_g[2]

            a, b, c = symbols('a b c')
            eqs = [
                a * p0**2 + b * p0 + c - g0,
                a * p1**2 + b * p1 + c - g1,
                a * p2**2 + b * p2 + c - g2,
            ]
            sol = solve(eqs, [a, b, c])
            if sol:
                aa, bb, cc = sol[a], sol[b], sol[c]
                print(f"\n  Quadratic fit: {denom_of_g}·g = {aa}·p² + {bb}·p + {cc}")
                all_quad = True
                for p, ig in int_g[3:]:
                    pred = aa * p**2 + bb * p + cc
                    if pred != ig:
                        all_quad = False
                        print(f"    FAIL at p={p}: predicted {pred}, got {ig}")
                        break
                if all_quad:
                    print(f"    Quadratic fit PERFECT for all {len(int_g)} points!")
                    print(f"    g = ({aa}·p² + {bb}·p + {cc}) / {denom_of_g}")
                    # Simplify
                    ga = Rational(aa, denom_of_g)
                    gb = Rational(bb, denom_of_g)
                    gc = Rational(cc, denom_of_g)
                    print(f"    g = {ga}·p² + {gb}·p + {gc}")
                    print(f"    R({ell}p) = {ell}·R(p) - ({ga}·p² + {gb}·p + {gc})")

                    # Verify full recurrence
                    print(f"\n  VERIFICATION:")
                    for p, Rp, Rlp, g_actual in data:
                        g_pred = ga * p**2 + gb * p + gc
                        Rlp_pred = ell * Rp - g_pred
                        match = "OK" if Rlp_pred == Rlp else "FAIL"
                        print(f"    p={p}: R({ell*p}) predicted={Rlp_pred}, actual={Rlp}  {match}")
                    continue

        # Try degree 3
        if len(int_g) >= 4:
            p0, g0 = int_g[0]
            p1, g1 = int_g[1]
            p2, g2 = int_g[2]
            p3, g3 = int_g[3]

            a, b, c, d = symbols('a b c d')
            eqs = [
                a * p0**3 + b * p0**2 + c * p0 + d - g0,
                a * p1**3 + b * p1**2 + c * p1 + d - g1,
                a * p2**3 + b * p2**2 + c * p2 + d - g2,
                a * p3**3 + b * p3**2 + c * p3 + d - g3,
            ]
            sol = solve(eqs, [a, b, c, d])
            if sol:
                aa = sol[a]
                bb = sol[b]
                cc = sol[c]
                dd = sol[d]
                print(f"\n  Cubic fit: {denom_of_g}·g = {aa}·p³ + {bb}·p² + {cc}·p + {dd}")
                all_cubic = True
                for p, ig in int_g[4:]:
                    pred = aa * p**3 + bb * p**2 + cc * p + dd
                    if pred != ig:
                        all_cubic = False
                        print(f"    FAIL at p={p}: predicted {pred}, got {ig}")
                        break
                if all_cubic:
                    print(f"    Cubic fit PERFECT for all {len(int_g)} points!")
                    ga = Rational(aa, denom_of_g)
                    gb = Rational(bb, denom_of_g)
                    gc = Rational(cc, denom_of_g)
                    gd = Rational(dd, denom_of_g)
                    print(f"    g = {ga}·p³ + {gb}·p² + {gc}·p + {gd}")
                    print(f"    R({ell}p) = {ell}·R(p) - ({ga}·p³ + {gb}·p² + {gc}·p + {gd})")

                    # Verify
                    print(f"\n  VERIFICATION:")
                    for p, Rp, Rlp, g_actual in data:
                        g_pred = ga * p**3 + gb * p**2 + gc * p + gd
                        Rlp_pred = ell * Rp - g_pred
                        match = "OK" if Rlp_pred == Rlp else "FAIL"
                        print(f"    p={p}: R({ell*p}) predicted={Rlp_pred}, actual={Rlp}  {match}")
                else:
                    print(f"  No polynomial fit up to degree 3.")

    # ── Step 2: The denominator hypothesis ────────────────────────────
    print(f"\n\n{'='*100}")
    print("  DENOMINATOR HYPOTHESIS: den(R(m)) = smallest odd prime NOT dividing m")
    print("  (when m has 2+ odd prime factors that skip a prime)")
    print("=" * 100)

    # Systematic test: all two-prime odd products pq where p,q > 3 (skip 3)
    # and all two-prime products 3*p where p > 5 (skip 5 - wait, 3*7=21 skips 5 but R is integer)
    # Hmm. Let's be more careful.

    # From the data:
    # R(m) is integer when:
    #   - m is a single prime
    #   - m = 3*p (consecutive from 3)
    #   - m = 3*5*7 = 105 (consecutive primes)
    #   - m = 3*5*11 = 165 (skips 7... wait, is this integer?)

    test_cases = [
        (15,  "[3,5]",     "skip=[2]",        "integer"),
        (21,  "[3,7]",     "skip=[2,5]",      "integer"),
        (33,  "[3,11]",    "skip=[2,5,7]",    "integer"),
        (35,  "[5,7]",     "skip=[2,3]",      "den=3"),
        (77,  "[7,11]",    "skip=[2,3,5]",    "den=3"),
        (105, "[3,5,7]",   "skip=[2]",        "integer"),
        (143, "[11,13]",   "skip=[2,3,5,7]",  "den=3"),
        (165, "[3,5,11]",  "skip=[2,7]",      "integer"),
        (195, "[3,5,13]",  "skip=[2,7,11]",   "integer"),
        (231, "[3,7,11]",  "skip=[2,5]",      "den=5"),
    ]

    print("\n  Key observations from the data:")
    print("  m=15  [3,5]   skip 2     => INTEGER")
    print("  m=21  [3,7]   skip 2,5   => INTEGER (5 skipped but 3 present!)")
    print("  m=33  [3,11]  skip 2,5,7 => INTEGER (5,7 skipped but 3 present!)")
    print("  m=35  [5,7]   skip 2,3   => den=3  (3 skipped!)")
    print("  m=77  [7,11]  skip 2,3,5 => den=3  (3 skipped, not 5!)")
    print("  m=105 [3,5,7] skip 2     => INTEGER")
    print("  m=143 [11,13] skip 2,3,5,7 => den=3 (3 is the smallest odd skip)")
    print("  m=165 [3,5,11] skip 2,7  => INTEGER (7 skipped but 3,5 present)")
    print("  m=195 [3,5,13] skip 2,7,11 => INTEGER")
    print("  m=231 [3,7,11] skip 2,5  => den=5  (5 is smallest odd skip, 3 IS present)")

    print("\n  PATTERN:")
    print("  R(m) is INTEGER iff 3 divides m and (5 divides m OR no prime between 3 and min(factors\\{3}) is odd)")
    print()
    print("  More precisely:")
    print("  Let q = smallest odd prime NOT dividing m.")
    print("  If q = 3: den(R) = 3                   (m skips 3)")
    print("  If q = 5 and 3|m: den(R) = 5           (m has 3, skips 5)")
    print("  If q = 7 and 3,5|m: den(R) = ??        (m has 3,5, skips 7)")
    print("  If consecutive primes 3..p all divide m: R is integer")
    print()
    print("  CONJECTURE: den(R(m)) = smallest odd prime that divides")
    print("  the 'gap' in the consecutive prime factorization of m.")
    print("  i.e., the first odd prime q such that q ∤ m but some prime > q divides m.")

    # ── Step 3: Verify with the three-prime case ──────────────────────
    print(f"\n\n{'='*100}")
    print("  VERIFICATION: Three-prime products with gaps")
    print("=" * 100)

    # Test: m = 3*7*13 = 273 (skips 5 and 11). phi=2*6*12=144, half=72 — too big.
    # Test: m = 3*11*13 = 429 (skips 5,7). phi=2*10*12=240 — too big.
    # We can test m = 5*7*11 = 385 (skips 3). phi=4*6*10=240 — too big.
    # Test: m = 3*7*13 — need half ≤ 60. half = 72. Too big by a bit.
    # But m=231 [3,7,11] already gave den=5. Good.

    # What about m=3*5*7*11=1155? phi=2*4*6*10=480, half=240 — way too big.
    # What about m=3*5*7*13=1365? Also too big.

    # Let's just verify the conjecture on what we have:
    print()
    print("  Checking conjecture: den(R(m)) = first odd prime gap in m's factorization")
    print()

    # Build all results
    all_odd_sf = []
    for m in range(3, 250, 2):
        pf = sorted(factorint(m).keys())
        if any(e > 1 for e in factorint(m).values()):
            continue
        if len(pf) < 2:
            continue  # single primes are always integer
        # Find the "gap prime": smallest odd prime not dividing m but < max(pf)
        max_p = max(pf)
        odd_primes = list(primerange(3, max_p + 1))
        gap_prime = None
        for q in odd_primes:
            if q not in pf:
                gap_prime = q
                break

        # Compute R(m)
        R = compute_ratio_exact(m)
        if R is None:
            continue
        den = int(R.q)
        is_int = (den == 1)

        predicted_den = gap_prime if gap_prime else 1
        match = "OK" if (predicted_den == den or (gap_prime is None and is_int)) else "FAIL"
        if match == "FAIL" and is_int and gap_prime is not None:
            match = "SURPRISE"  # integer despite having a gap

        print(f"  m={m:>4d}  pf={str(pf):>16s}  gap_prime={str(gap_prime):>5s}  "
              f"den={den:>4d}  predicted={str(predicted_den):>5s}  {match}")
        all_odd_sf.append((m, pf, gap_prime, den, match))

    successes = sum(1 for _, _, _, _, m in all_odd_sf if m == "OK")
    surprises = sum(1 for _, _, _, _, m in all_odd_sf if m == "SURPRISE")
    fails = sum(1 for _, _, _, _, m in all_odd_sf if m == "FAIL")
    print(f"\n  Results: {successes} OK, {surprises} SURPRISE (int despite gap), {fails} FAIL")


if __name__ == "__main__":
    main()
