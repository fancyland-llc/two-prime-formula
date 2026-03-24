"""
multiplicativity_hunt.py — The Big Hunt

Three questions:
  1. Is R(pq) a function of R(p) and R(q) alone? (Multiplicativity)
  2. Does sum(1/R(p)) converge to a recognizable constant? (Dirichlet series)
  3. Does the Euler product of (1 - 1/R(p)) converge cleanly? (L-function)

Uses exact SymPy arithmetic throughout.
"""

from math import gcd
from sympy import Matrix, Rational, isprime, primefactors, primerange
from fractions import Fraction
from collections import defaultdict
import time
import sys


# ══════════════════════════════════════════════════════════════════════════
#  Core: compute R(m) exactly
# ══════════════════════════════════════════════════════════════════════════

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

    D_even = []
    D_odd = []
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
    return {
        "m": m,
        "phi": phi,
        "half": half,
        "det_e": int(det_e),
        "det_o": int(det_o),
        "R": R,
    }


def R_single(p):
    """Exact R(p) for single prime p >= 3."""
    return Rational(-((p - 1) ** 2 - 2), 2)


# ══════════════════════════════════════════════════════════════════════════
#  PART 1: Multiplicativity Hunt
# ══════════════════════════════════════════════════════════════════════════

def multiplicativity_hunt():
    print("=" * 100)
    print("  PART 1: MULTIPLICATIVITY HUNT — Is R(pq) expressible via R(p), R(q)?")
    print("=" * 100)

    # Compute R for single primes first (these are instant via formula)
    test_primes = [3, 5, 7, 11, 13, 17, 19, 23]
    R_cache = {}
    for p in test_primes:
        R_cache[p] = R_single(p)
        print(f"  R({p}) = {R_cache[p]}")

    # Products to test: pq where p, q are odd primes, p < q
    # Constraint: phi(pq)/2 must be manageable. phi(pq) = (p-1)(q-1)
    # For p=3, q=47: phi = 2*46 = 92, half = 46 -> 46x46 determinant. Doable.
    # For p=5, q=23: phi = 4*22 = 88, half = 44 -> 44x44 determinant. Doable.
    # For p=7, q=11: phi = 6*10 = 60, half = 30 -> 30x30 determinant. Doable.
    # MAX_BLOCK constraint: phi(m)/2 <= 24 from original script, but we can go higher.
    # Let's be aggressive: allow up to half=50 (100x100 coprime set).

    MAX_HALF = 50

    # Two-prime products (no factor of 2 since R(2m) = R(m))
    products = []
    for i, p in enumerate(test_primes):
        for q in test_primes[i + 1 :]:
            m = p * q
            phi_m = (p - 1) * (q - 1)
            half = phi_m // 2
            if half <= MAX_HALF:
                products.append((p, q, m, half))

    print(f"\n  Two-prime products to compute ({len(products)} total):")
    for p, q, m, h in products:
        print(f"    {p} * {q} = {m}   (half = {h})")

    # Compute each R(pq) via matrix
    print(f"\n  Computing R(pq) via exact matrix determinants...")
    results = []
    for p, q, m, h in products:
        t0 = time.time()
        res = compute_ratio_exact(m)
        dt = time.time() - t0
        Rpq = res["R"] if res else None
        R_cache[m] = Rpq
        print(f"    R({p}*{q}) = R({m}) = {Rpq}   [{dt:.1f}s]")
        results.append((p, q, m, Rpq))

    # ── Test 1A: Complete multiplicativity R(pq) = R(p)*R(q) ───────────
    print("\n" + "-" * 100)
    print("  TEST 1A: R(pq) =? R(p) * R(q)")
    print("-" * 100)
    print(f"  {'p':>4s}  {'q':>4s}  {'R(p)*R(q)':>16s}  {'R(pq)':>16s}  {'equal?':>7s}  {'ratio':>16s}")
    for p, q, m, Rpq in results:
        product = R_cache[p] * R_cache[q]
        eq = "YES" if product == Rpq else "NO"
        ratio = Rpq / product if product != 0 and Rpq is not None else "N/A"
        print(f"  {p:>4d}  {q:>4d}  {str(product):>16s}  {str(Rpq):>16s}  {eq:>7s}  {str(ratio):>16s}")

    # ── Test 1B: R(pq) = R(p)*R(q) + correction ──────────────────────
    print("\n" + "-" * 100)
    print("  TEST 1B: Additive correction: R(pq) - R(p)*R(q) = ?")
    print("-" * 100)
    corrections = []
    print(f"  {'p':>4s}  {'q':>4s}  {'R(pq)-R(p)R(q)':>18s}  {'/ p':>14s}  {'/ q':>14s}  {'/ pq':>14s}  {'/ (p+q)':>14s}")
    for p, q, m, Rpq in results:
        if Rpq is None:
            continue
        product = R_cache[p] * R_cache[q]
        corr = Rpq - product
        corrections.append((p, q, corr))
        c_p = corr / p if p != 0 else "N/A"
        c_q = corr / q if q != 0 else "N/A"
        c_pq = corr / (p * q)
        c_sum = corr / (p + q)
        print(
            f"  {p:>4d}  {q:>4d}  {str(corr):>18s}  {str(c_p):>14s}  "
            f"{str(c_q):>14s}  {str(c_pq):>14s}  {str(c_sum):>14s}"
        )

    # ── Test 1C: R(pq) / R(p) + R(q) — additive structure ───────────
    print("\n" + "-" * 100)
    print("  TEST 1C: Additive? R(pq) - R(p) - R(q) = ?")
    print("-" * 100)
    print(f"  {'p':>4s}  {'q':>4s}  {'R(pq)':>16s}  {'R(p)+R(q)':>16s}  {'diff':>16s}  {'diff/pq':>14s}")
    for p, q, m, Rpq in results:
        if Rpq is None:
            continue
        s = R_cache[p] + R_cache[q]
        diff = Rpq - s
        dpq = diff / (p * q)
        print(f"  {p:>4d}  {q:>4d}  {str(Rpq):>16s}  {str(s):>16s}  {str(diff):>16s}  {str(dpq):>14s}")

    # ── Test 1D: Universal recurrence R(ℓp) = ℓ*R(p) - g(ℓ,p) ──────
    print("\n" + "-" * 100)
    print("  TEST 1D: Recurrence test: R(ℓp) = ℓ*R(p) - g(ℓ,p)")
    print("  For each ℓ, check if g(ℓ,p) = R(ℓp) - ℓ*R(p) is a polynomial in p")
    print("-" * 100)

    # Group by first prime (the multiplier ℓ)
    by_ell = defaultdict(list)
    for p, q, m, Rpq in results:
        if Rpq is None:
            continue
        by_ell[p].append((q, Rpq))
        by_ell[q].append((p, Rpq))

    for ell in sorted(by_ell.keys()):
        pairs = sorted(by_ell[ell])
        print(f"\n  ℓ = {ell}:  R(ℓ) = {R_cache[ell]}")
        print(f"  {'p':>4s}  {'R(ℓp)':>16s}  {'ℓ*R(p)':>16s}  {'g = ℓ*R(p)-R(ℓp)':>20s}  {'g/(p+1)':>14s}  {'g/p':>14s}")
        for companion, Rlp in pairs:
            ell_Rp = ell * R_cache[companion]
            g = ell_Rp - Rlp  # g = ℓ*R(p) - R(ℓp)
            gp1 = g / (companion + 1) if companion != -1 else "N/A"
            gp = g / companion if companion != 0 else "N/A"
            print(
                f"  {companion:>4d}  {str(Rlp):>16s}  {str(ell_Rp):>16s}  "
                f"{str(g):>20s}  {str(gp1):>14s}  {str(gp):>14s}"
            )

    return R_cache, results


# ══════════════════════════════════════════════════════════════════════════
#  PART 2: Dirichlet Series and Euler Product
# ══════════════════════════════════════════════════════════════════════════

def dirichlet_hunt():
    print("\n\n" + "=" * 100)
    print("  PART 2: DIRICHLET SERIES — Does sum(1/R(p)) converge to a known constant?")
    print("=" * 100)

    # R(p) = -(p^2 - 2p - 1)/2, so 1/R(p) = -2/(p^2 - 2p - 1)
    # For large p, 1/R(p) ~ -2/p^2
    # sum 1/p^2 over primes = P(2) ≈ 0.4522474200...
    # So sum 1/R(p) should approach ~ -2 * P(2) ≈ -0.9045

    import math

    P2_KNOWN = 0.4522474200410654  # Prime zeta P(2) to 16 digits
    PI2_OVER_6 = math.pi ** 2 / 6  # ζ(2) = π²/6
    PI2_OVER_10 = math.pi ** 2 / 10

    # Use a large number of primes for convergence
    MAX_PRIME = 100000
    primes = list(primerange(3, MAX_PRIME))

    print(f"  Using {len(primes)} primes from 3 to {primes[-1]}")
    print(f"  Known P(2) = {P2_KNOWN:.16f}")
    print(f"  ζ(2) = π²/6 = {PI2_OVER_6:.16f}")
    print(f"  -2 * P(2) = {-2*P2_KNOWN:.16f}")
    print(f"  -π²/10 = {-PI2_OVER_10:.16f}")

    # Compute cumulative sums
    cum_sum = 0.0
    cum_sum_exact = Rational(0)
    cum_p2 = 0.0  # cumulative sum of 1/p^2 for comparison
    cum_euler = 1.0  # Euler product
    cum_euler_shifted = 1.0  # Product of (1 + 1/R(p))

    checkpoints = [10, 25, 50, 100, 250, 500, 1000, 2500, 5000, len(primes)]

    print(f"\n  {'n':>6s}  {'p_n':>8s}  {'sum 1/R(p)':>16s}  "
          f"{'-2*P(2,n)':>14s}  {'delta':>14s}  "
          f"{'Euler prod':>14s}  {'1+1/R prod':>14s}")
    print("-" * 100)

    checkpoint_idx = 0

    for i, p in enumerate(primes):
        rp = -(p * p - 2 * p - 1) / 2.0  # R(p) as float
        inv_rp = 1.0 / rp
        cum_sum += inv_rp
        cum_p2 += 1.0 / (p * p)

        # Euler products
        cum_euler *= (1.0 - inv_rp)
        cum_euler_shifted *= (1.0 + inv_rp)

        n = i + 1
        if checkpoint_idx < len(checkpoints) and n == checkpoints[checkpoint_idx]:
            neg2p2 = -2.0 * cum_p2
            delta = cum_sum - neg2p2
            print(
                f"  {n:>6d}  {p:>8d}  {cum_sum:>16.12f}  "
                f"{neg2p2:>14.10f}  {delta:>14.10f}  "
                f"{cum_euler:>14.10f}  {cum_euler_shifted:>14.10f}"
            )
            checkpoint_idx += 1

    # ── Final analysis: what is the sum? ─────────────────────────────
    print("\n" + "-" * 100)
    print("  CONVERGENCE ANALYSIS:")
    print("-" * 100)

    # The exact correction: 1/R(p) = -2/(p^2 - 2p - 1)
    # = -2/p^2 * 1/(1 - 2/p - 1/p^2)
    # = -2/p^2 * (1 + 2/p + (4+1)/p^2 + ...)
    # = -2/p^2 - 4/p^3 - 10/p^4 - ...
    # So sum 1/R(p) = -2*P(2) - 4*P(3) - 10*P(4) - ...
    # where P(s) = sum 1/p^s is the prime zeta function

    print(f"  Final sum(1/R(p)):       {cum_sum:.16f}")
    print(f"  -2 * P(2):               {-2*P2_KNOWN:.16f}")
    print(f"  Difference from -2*P(2): {cum_sum - (-2*P2_KNOWN):.16f}")
    print()

    # Check against named constants
    candidates = {
        "-1": -1.0,
        "-π²/10": -PI2_OVER_10,
        "-2*P(2)": -2 * P2_KNOWN,
        "-π²/6": -PI2_OVER_6,
        "1/ζ(2)": 1.0 / PI2_OVER_6,
        "-1/ζ(2)": -1.0 / PI2_OVER_6,
        "-2/π": -2.0 / math.pi,
        "-π/4": -math.pi / 4,
        "-ln(2)": -math.log(2),
        "-1/2": -0.5,
        "-√2/2": -math.sqrt(2) / 2,
        "-8/√5/10": -8 / math.sqrt(5) / 10,
    }

    print(f"  Comparison with named constants:")
    diffs = []
    for name, val in candidates.items():
        d = abs(cum_sum - val)
        diffs.append((d, name, val))
    diffs.sort()
    for d, name, val in diffs[:8]:
        print(f"    {name:>14s} = {val:>16.12f}   |diff| = {d:.2e}")

    # ── Euler product analysis ───────────────────────────────────────
    print(f"\n  Euler product (1 - 1/R(p)):  {cum_euler:.16f}")
    print(f"  Product (1 + 1/R(p)):        {cum_euler_shifted:.16f}")

    euler_candidates = {
        "1": 1.0,
        "1/2": 0.5,
        "2": 2.0,
        "6/π²": 6.0 / (math.pi ** 2),
        "π²/6": PI2_OVER_6,
        "e^(-1)": math.exp(-1),
        "1/e": 1.0 / math.e,
        "√5/4": math.sqrt(5) / 4,
        "2/π": 2.0 / math.pi,
        "π/4": math.pi / 4,
        "ln(2)": math.log(2),
    }

    print(f"\n  Euler product comparison:")
    diffs_e = []
    for name, val in euler_candidates.items():
        d = abs(cum_euler - val)
        diffs_e.append((d, name, val))
    diffs_e.sort()
    for d, name, val in diffs_e[:6]:
        print(f"    {name:>14s} = {val:>16.12f}   |diff| = {d:.2e}")


# ══════════════════════════════════════════════════════════════════════════
#  PART 3: Exact correction term analysis
# ══════════════════════════════════════════════════════════════════════════

def correction_analysis():
    print("\n\n" + "=" * 100)
    print("  PART 3: EXACT CORRECTION — sum 1/R(p) vs -2*P(2)")
    print("  Theory: 1/R(p) = -2/p² * 1/(1 - 2/p - 1/p²)")
    print("         = -2/p² - 4/p³ - 10/p⁴ - 24/p⁵ - ...")
    print("  So sum 1/R(p) = -2*P(2) - 4*P(3) - 10*P(4) - 24*P(5) - ...")
    print("=" * 100)

    MAX_PRIME = 100000
    primes = list(primerange(3, MAX_PRIME))

    # Compute P(s) for s=2..8
    Ps = {}
    for s in range(2, 9):
        Ps[s] = sum(1.0 / p ** s for p in primes)
        print(f"  P({s}) = {Ps[s]:.16f}")

    # Expansion coefficients of -2/(p^2 - 2p - 1):
    # Write q = 1/p. Then -2p^{-2}/(1 - 2q - q^2)
    # = -2p^{-2} * sum_{n=0}^inf c_n q^n where c_n from (2q + q^2)^n expansion
    # c_0 = 1, c_1 = 2, c_2 = 4+1=5, c_3 = 8+4=12, c_4 = 16+12+1=29, ...
    # Actually, let's just compute: 1/(1 - 2x - x^2) = sum a_n x^n
    # a_0 = 1, a_1 = 2, a_{n} = 2*a_{n-1} + a_{n-2}
    # This is a linear recurrence! (Related to Pell numbers.)
    
    a = [0] * 20
    a[0] = 1
    a[1] = 2
    for n in range(2, 20):
        a[n] = 2 * a[n - 1] + a[n - 2]

    print(f"\n  Expansion coefficients a_n (Pell-like): {a[:12]}")
    print(f"  1/(1-2x-x²) = sum a_n x^n, so:")
    print(f"  sum 1/R(p) = sum_{{n=0}}^inf -2 * a_n * P(n+2)")

    partial = 0.0
    print(f"\n  {'n':>4s}  {'a_n':>10s}  {'-2*a_n':>10s}  {'P(n+2)':>18s}  {'term':>18s}  {'cumulative':>18s}")
    for n in range(min(7, len(a))):
        s = n + 2
        if s not in Ps:
            break
        term = -2.0 * a[n] * Ps[s]
        partial += term
        print(f"  {n:>4d}  {a[n]:>10d}  {-2*a[n]:>10d}  {Ps[s]:>18.14f}  {term:>18.14f}  {partial:>18.14f}")

    # Compare with actual sum
    actual_sum = sum(1.0 / (-(p * p - 2 * p - 1) / 2.0) for p in primes)
    print(f"\n  Actual sum 1/R(p):      {actual_sum:.16f}")
    print(f"  Series approximation:   {partial:.16f}")
    print(f"  Remaining tail:         {actual_sum - partial:.2e}")

    print(f"\n  KEY INSIGHT:")
    print(f"  sum 1/R(p) = -2 * sum_{{n=0}}^inf a_n * P(n+2)")
    print(f"  where a_n satisfies the PELL RECURRENCE: a_n = 2*a_(n-1) + a_(n-2)")
    print(f"  a_0=1, a_1=2, a_2=5, a_3=12, a_4=29, a_5=70, ...")
    print(f"  These are the COMPANION PELL NUMBERS (OEIS A002203 / half-companion Pell).")
    print(f"  The generating function sum a_n x^n = 1/(1-2x-x^2) has discriminant 8,")
    print(f"  and roots at x = -1 ± √2.")
    print(f"  So the sum 1/R(p) = -2 * F(P) where F folds all prime zeta values")
    print(f"  through the companion Pell numbers. The constant C = 8/√5 from your paper")
    print(f"  may be related: √5 vs √2 (golden ratio vs silver ratio).")


# ══════════════════════════════════════════════════════════════════════════
#  PART 4: Three-prime products (the real frontier)
# ══════════════════════════════════════════════════════════════════════════

def three_prime_hunt(R_cache):
    print("\n\n" + "=" * 100)
    print("  PART 4: THREE-PRIME PRODUCTS — R(pqr) structure")
    print("=" * 100)

    # Three primes: phi(pqr) = (p-1)(q-1)(r-1), half = phi/2
    # 3*5*7 = 105, phi = 2*4*6 = 48, half = 24 -> 24x24 det. Doable.
    # 3*5*11 = 165, phi = 2*4*10 = 80, half = 40 -> 40x40 det. Doable.
    # 3*5*13 = 195, phi = 2*4*12 = 96, half = 48 -> 48x48 det. OK.
    # 3*7*11 = 231, phi = 2*6*10 = 120, half = 60 -> pushing it.
    # 5*7*11 = 385, phi = 4*6*10 = 240, half = 120 -> TOO BIG.

    triples = [
        (3, 5, 7),     # m=105, half=24
        (3, 5, 11),    # m=165, half=40
        (3, 5, 13),    # m=195, half=48
        (3, 7, 11),    # m=231, half=60 — might be slow
    ]

    for p, q, r in triples:
        m = p * q * r
        phi = (p - 1) * (q - 1) * (r - 1)
        half = phi // 2
        print(f"\n  Computing R({p}*{q}*{r}) = R({m})  [half={half}]...", flush=True)
        t0 = time.time()
        res = compute_ratio_exact(m)
        dt = time.time() - t0
        Rpqr = res["R"] if res else None
        R_cache[m] = Rpqr
        print(f"    R({m}) = {Rpqr}   [{dt:.1f}s]")

        # Test: R(pqr) vs R(p)*R(q)*R(r)
        if Rpqr is not None:
            prod3 = R_cache.get(p, R_single(p)) * R_cache.get(q, R_single(q)) * R_cache.get(r, R_single(r))
            print(f"    R(p)*R(q)*R(r) = {prod3}")
            print(f"    R(pqr) / R(p)R(q)R(r) = {Rpqr / prod3 if prod3 != 0 else 'N/A'}")
            print(f"    R(pqr) - R(p)R(q)R(r) = {Rpqr - prod3}")

            # Test vs two-prime sub-products
            pq = p * q
            pr = p * r
            qr = q * r
            for (a, b, ab) in [(p, q, pq), (p, r, pr), (q, r, qr)]:
                Rab = R_cache.get(ab)
                if Rab is not None:
                    Rc = R_cache.get(m // ab, R_single(m // ab))
                    print(f"    R({ab})*R({m//ab}) = {Rab * Rc}  vs R({m}) = {Rpqr}  "
                          f"ratio = {Rpqr / (Rab * Rc) if Rab * Rc != 0 else 'N/A'}")


# ══════════════════════════════════════════════════════════════════════════
#  Main
# ══════════════════════════════════════════════════════════════════════════

def main():
    print("╔" + "═" * 98 + "╗")
    print("║" + "  THE MULTIPLICATIVITY HUNT".center(98) + "║")
    print("║" + "  Is R an arithmetic function? Does its Dirichlet series hit a named constant?".center(98) + "║")
    print("╚" + "═" * 98 + "╝")

    R_cache, results = multiplicativity_hunt()
    dirichlet_hunt()
    correction_analysis()
    three_prime_hunt(R_cache)

    print("\n\n" + "=" * 100)
    print("  HUNT COMPLETE")
    print("=" * 100)


if __name__ == "__main__":
    main()
