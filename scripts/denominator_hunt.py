"""
denominator_hunt.py — Chase the non-integrality

The rabbit's hiding place: WHY does R(5·7) = -821/3 have a 3 in the denominator?
Why does R(3·7·11) = -31221/5 have a 5 in the denominator?

Hypothesis: the denominator of R(m) encodes which primes are MISSING from m.

Systematic scan of R(m) for all squarefree odd m, mapping:
  - numerator and denominator of R(m) as exact rational
  - prime factorization of denominator
  - which primes divide m vs which primes are "skipped"
"""

from math import gcd
from sympy import Matrix, Rational, isprime, factorint, primerange
from collections import defaultdict
import time


def compute_ratio_exact(m):
    """Compute det(D_even)/det(D_odd) as exact Rational."""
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
        return {"m": m, "R": None, "det_e": int(det_e), "det_o": 0}
    R = Rational(det_e, det_o)
    return {"m": m, "phi": phi, "half": half,
            "det_e": int(det_e), "det_o": int(det_o), "R": R}


def prime_factors(n):
    """Sorted list of prime factors."""
    return sorted(factorint(n).keys())


def is_squarefree(n):
    for p, e in factorint(n).items():
        if e > 1:
            return False
    return True


def skipped_primes(m):
    """Primes less than the largest prime factor of m that DON'T divide m."""
    pf = prime_factors(m)
    if not pf:
        return []
    biggest = pf[-1]
    all_primes = list(primerange(2, biggest + 1))
    return [p for p in all_primes if m % p != 0]


def main():
    print("=" * 110)
    print("  DENOMINATOR HUNT: Why is R(m) non-integer? What do the denominators encode?")
    print("=" * 110)

    # ── Phase 1: Compute R(m) for all odd squarefree m with manageable block size ──
    MAX_HALF = 60  # up to 60x60 determinants
    MAX_M = 500

    targets = []
    for m in range(3, MAX_M + 1, 2):  # odd only (R(2m) = R(m))
        if not is_squarefree(m):
            continue
        pf = prime_factors(m)
        if len(pf) < 1:
            continue
        phi = 1
        for p in pf:
            phi *= (p - 1)
        half = phi // 2
        if half > MAX_HALF and half > 0:
            continue
        if half == 0:
            continue
        targets.append((m, pf, half))

    print(f"  Targets: {len(targets)} odd squarefree m with half ≤ {MAX_HALF}")
    print()

    # Compute all R values
    results = []
    for m, pf, half in targets:
        t0 = time.time()
        res = compute_ratio_exact(m)
        dt = time.time() - t0

        if res is None or res["R"] is None:
            continue

        R = res["R"]
        num = int(R.p)   # numerator (can be negative)
        den = int(R.q)   # denominator (always positive)
        is_int = (den == 1)
        skip = skipped_primes(m)
        den_factors = prime_factors(den) if den > 1 else []

        results.append({
            "m": m, "pf": pf, "half": half,
            "R": R, "num": num, "den": den,
            "is_int": is_int, "skip": skip,
            "den_factors": den_factors, "dt": dt,
        })

        tag = "" if is_int else f"  *** DENOM = {den} = {factorint(den)}"
        if dt > 0.5:
            print(f"  R({m:>4d}) = {str(R):>20s}  factors={pf}  skip={skip}  [{dt:.1f}s]{tag}")
        elif not is_int:
            print(f"  R({m:>4d}) = {str(R):>20s}  factors={pf}  skip={skip}{tag}")

    print(f"\n  Computed {len(results)} values total.")

    # ── Phase 2: Separate integers from non-integers ──────────────────
    integers = [r for r in results if r["is_int"]]
    non_integers = [r for r in results if not r["is_int"]]

    print(f"\n  Integer R(m): {len(integers)}")
    print(f"  Non-integer R(m): {len(non_integers)}")

    # ── Phase 3: Denominator analysis ──────────────────────────────────
    print("\n" + "=" * 110)
    print("  ALL NON-INTEGER R(m) VALUES — denominator structure")
    print("=" * 110)
    print(f"  {'m':>5s}  {'factors':>20s}  {'skip':>20s}  {'den':>10s}  {'den_factors':>15s}  {'R':>24s}  {'skip⊆den?':>10s}")
    print("-" * 110)

    skip_subset_count = 0
    den_subset_skip_count = 0

    for r in non_integers:
        skip_set = set(r["skip"])
        den_set = set(r["den_factors"])
        skip_in_den = skip_set.issubset(den_set)
        den_in_skip = den_set.issubset(skip_set)

        if skip_in_den:
            skip_subset_count += 1
        if den_in_skip:
            den_subset_skip_count += 1

        relation = ""
        if den_set == skip_set:
            relation = "EQUAL"
        elif den_in_skip:
            relation = "den⊂skip"
        elif skip_in_den:
            relation = "skip⊂den"
        else:
            relation = "NEITHER"

        print(f"  {r['m']:>5d}  {str(r['pf']):>20s}  {str(r['skip']):>20s}  "
              f"{r['den']:>10d}  {str(r['den_factors']):>15s}  {str(r['R']):>24s}  {relation:>10s}")

    print(f"\n  Cases where den_factors ⊆ skipped_primes: {den_subset_skip_count} / {len(non_integers)}")
    print(f"  Cases where skipped_primes ⊆ den_factors: {skip_subset_count} / {len(non_integers)}")

    # ── Phase 4: For integers, what's special? ────────────────────────
    print("\n" + "=" * 110)
    print("  INTEGER R(m) VALUES — what makes them integer?")
    print("=" * 110)
    print(f"  {'m':>5s}  {'factors':>20s}  {'skip':>20s}  {'R':>16s}")
    print("-" * 80)
    for r in integers:
        print(f"  {r['m']:>5d}  {str(r['pf']):>20s}  {str(r['skip']):>20s}  {str(r['R']):>16s}")

    # ── Phase 5: Denominator vs skipped primes — detailed ─────────────
    print("\n" + "=" * 110)
    print("  DENOMINATOR = product of skipped primes?")
    print("=" * 110)

    for r in non_integers:
        skip = r["skip"]
        if skip:
            skip_product = 1
            for p in skip:
                skip_product *= p
        else:
            skip_product = 1
        den = r["den"]
        ratio = den / skip_product if skip_product else "N/A"
        match = "EXACT" if den == skip_product else f"ratio={Rational(den, skip_product)}"
        print(f"  m={r['m']:>4d}  skip={str(skip):>20s}  prod(skip)={skip_product:>10d}  "
              f"den={den:>10d}  {match}")

    # ── Phase 6: v_ℓ(denominator) for each skipped prime ℓ ───────────
    print("\n" + "=" * 110)
    print("  ℓ-ADIC VALUATION OF DENOMINATOR for each skipped prime ℓ")
    print("=" * 110)

    for r in non_integers:
        den = r["den"]
        skip = r["skip"]
        vals = {}
        for ell in skip:
            v = 0
            d = den
            while d % ell == 0:
                d //= ell
                v += 1
            vals[ell] = v
        non_skip_in_den = [p for p in r["den_factors"] if p not in skip]
        print(f"  m={r['m']:>4d}  factors={str(r['pf']):>14s}  skip={str(skip):>14s}  "
              f"den={den:>8d}  v_ℓ(den)={vals}  extra={non_skip_in_den}")

    # ── Phase 7: The ℓ=3 recurrence for ALL multipliers ──────────────
    print("\n" + "=" * 110)
    print("  UNIVERSAL RECURRENCE TEST: R(ℓp) = ℓ·R(p) − g(ℓ,p)")
    print("  Focus: is g(ℓ,p)/(p+1) a function of ℓ alone?")
    print("=" * 110)

    # Build R lookup
    R_lookup = {r["m"]: r["R"] for r in results}

    # For each pair (ℓ, p) where ℓp is in our computed set
    recurrence_data = defaultdict(list)
    for r in results:
        pf = r["pf"]
        if len(pf) == 2:
            ell, p = pf[0], pf[1]
            R_ell_p = r["R"]

            # Need R(p) — single prime
            if p in R_lookup:
                R_p = R_lookup[p]
            else:
                R_p = Rational(-((p - 1) ** 2 - 2), 2)

            g = ell * R_p - R_ell_p
            recurrence_data[ell].append((p, R_ell_p, R_p, g))

    for ell in sorted(recurrence_data.keys()):
        entries = sorted(recurrence_data[ell])
        if len(entries) < 2:
            continue
        print(f"\n  ℓ = {ell}:")
        print(f"  {'p':>4s}  {'R(ℓp)':>16s}  {'ℓ*R(p)':>16s}  {'g':>16s}  {'g/(p+1)':>16s}  {'g/(p²-1)':>16s}")

        g_over_p1 = []
        for p, Rlp, Rp, g in entries:
            gp1 = g / (p + 1)
            gp2m1 = g / (p * p - 1)
            g_over_p1.append((p, gp1))
            print(f"  {p:>4d}  {str(Rlp):>16s}  {str(ell * Rp):>16s}  "
                  f"{str(g):>16s}  {str(gp1):>16s}  {str(gp2m1):>16s}")

        # Check if g/(p+1) is constant
        vals = set(gp1 for _, gp1 in g_over_p1)
        if len(vals) == 1:
            print(f"  >>> g/(p+1) = {vals.pop()} CONSTANT! Recurrence: R({ell}p) = {ell}·R(p) - {vals.pop() if vals else g_over_p1[0][1]}·(p+1)")
        else:
            # Check if g/(p+1) is linear in p
            if len(g_over_p1) >= 3:
                p0, g0 = g_over_p1[0]
                p1, g1 = g_over_p1[1]
                slope = (g1 - g0) / (p1 - p0)
                intercept = g0 - slope * p0
                all_linear = True
                for pi, gi in g_over_p1:
                    predicted = slope * pi + intercept
                    if predicted != gi:
                        all_linear = False
                        break
                if all_linear:
                    print(f"  >>> g/(p+1) is LINEAR in p: slope={slope}, intercept={intercept}")
                    print(f"  >>> g = (p+1)·({slope}·p + {intercept})")
                else:
                    # Check if g/(p+1) is quadratic
                    # Use first 3 points to fit
                    if len(g_over_p1) >= 3:
                        p0, g0 = g_over_p1[0]
                        p1, g1 = g_over_p1[1]
                        p2, g2 = g_over_p1[2]
                        # Lagrange interpolation for quadratic
                        # f(p) = a*p^2 + b*p + c
                        # Solve 3x3 system
                        from sympy import symbols, solve
                        a, b, c = symbols('a b c')
                        eqs = [
                            a * p0**2 + b * p0 + c - g0,
                            a * p1**2 + b * p1 + c - g1,
                            a * p2**2 + b * p2 + c - g2,
                        ]
                        sol = solve(eqs, [a, b, c])
                        if sol:
                            aa, bb, cc = sol[a], sol[b], sol[c]
                            # Verify against remaining points
                            all_quad = True
                            for pi, gi in g_over_p1[3:]:
                                pred = aa * pi**2 + bb * pi + cc
                                if pred != gi:
                                    all_quad = False
                                    break
                            if all_quad:
                                print(f"  >>> g/(p+1) is QUADRATIC: {aa}·p² + {bb}·p + {cc}")
                                print(f"  >>> g = (p+1)·({aa}·p² + {bb}·p + {cc})")
                            else:
                                print(f"  >>> g/(p+1) is NOT polynomial up to degree 2")
                                print(f"      Values: {[(p, str(gp1)) for p, gp1 in g_over_p1]}")

    # ── Phase 8: The KEY question — consecutive primes ────────────────
    print("\n" + "=" * 110)
    print("  CONSECUTIVE-PRIME MODULI: R(p₁·p₂·...·pₖ) for first k primes")
    print("  (These are the primorials divided by 2)")
    print("=" * 110)

    primorial_results = []
    for r in results:
        pf = r["pf"]
        # Check if pf is a prefix of the odd primes
        odd_primes = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
        if pf == odd_primes[:len(pf)]:
            primorial_results.append(r)

    for r in primorial_results:
        print(f"  m={r['m']:>6d}  factors={str(r['pf']):>24s}  R = {str(r['R']):>20s}  "
              f"int={r['is_int']}  den={r['den']}  skip={r['skip']}")

    # Also show R for primorials (including factor of 2)
    print("\n  Primorials (2·3·5·...·p_k):")
    primorials = [6, 30, 210]  # 2*3, 2*3*5, 2*3*5*7
    for m in primorials:
        if m // 2 in R_lookup:
            # R(2m) = R(m)
            R_val = R_lookup[m // 2]
            print(f"  m={m}  = R({m//2}) = {R_val}")


if __name__ == "__main__":
    main()
