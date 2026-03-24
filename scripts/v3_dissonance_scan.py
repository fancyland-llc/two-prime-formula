"""
v3_dissonance_scan.py — Chase the rabbit in the Dissonance Layer

Analytical scan of v₃(R(3p)) for all primes p ≡ 2 (mod 3) up to 500.

Key identity (other Claude's derivation):
    v₃(R(3p)) = 1 + v₃(R(p) − (p+1)/3)

where R(p) = −((p−1)² − 2)/2 for single primes p ≥ 3.

Also verifies: R(3p) = 3·R(p) − (p+1), so v₃(R(3p)) = v₃(3·(R(p) − (p+1)/3))
                                                        = 1 + v₃(R(p) − (p+1)/3).

Then hunts for periodicity in p mod 3^k that determines v₃.
"""

from sympy import isprime, factorint
from collections import defaultdict


def R_single(p):
    """Determinant ratio for a single prime modulus: R(p) = -((p-1)^2 - 2) / 2."""
    return -((p - 1) ** 2 - 2) // 2


def v3(n):
    """3-adic valuation of integer n."""
    if n == 0:
        return float("inf")
    n = abs(int(n))
    count = 0
    while n % 3 == 0:
        n //= 3
        count += 1
    return count


def main():
    LIMIT = 500

    # ── Part 1: Verify against known matrix-computed values ──────────────
    print("=" * 95)
    print("  VERIFICATION: Analytical formula vs matrix-computed v₃(R(3p))")
    print("=" * 95)
    known = {5: 3, 11: 1, 17: 1, 23: 2}
    header = (
        f"  {'p':>4s}  {'R(p)':>10s}  {'(p+1)/3':>8s}  "
        f"{'diff':>14s}  {'v3(diff)':>8s}  {'1+v3':>5s}  {'known':>6s}  {'match':>5s}"
    )
    print(header)
    print("-" * 95)
    for p in sorted(known):
        rp = R_single(p)
        q = (p + 1) // 3
        diff = rp - q
        vd = v3(diff)
        pred = 1 + vd
        k = known[p]
        ok = "YES" if pred == k else "NO"
        print(f"  {p:>4d}  {rp:>10d}  {q:>8d}  {diff:>14d}  {vd:>8d}  {pred:>5d}  {k:>6d}  {ok:>5s}")

    # ── Part 2: Full scan ────────────────────────────────────────────────
    print()
    print("=" * 95)
    print(f"  FULL SCAN: v₃(R(3p)) for all primes p ≡ 2 (mod 3), p ≤ {LIMIT}")
    print("=" * 95)
    header2 = (
        f"  {'p':>4s}  {'p%9':>4s}  {'p%27':>5s}  {'p%81':>5s}  "
        f"{'R(p)':>12s}  {'(p+1)/3':>8s}  {'diff':>14s}  "
        f"{'v3(d)':>5s}  {'v3(R3p)':>7s}  {'R(3p)':>16s}  {'chk':>5s}"
    )
    print(header2)
    print("-" * 120)

    v3_sequence = []
    mismatches = 0

    for p in range(5, LIMIT + 1):
        if not isprime(p):
            continue
        if p % 3 != 2:
            continue

        rp = R_single(p)
        q = (p + 1) // 3
        diff = rp - q
        vd = v3(diff)
        v3_pred = 1 + vd

        # Direct computation of R(3p) = 3*R(p) - (p+1)
        r3p = 3 * rp - (p + 1)
        v3_direct = v3(r3p)

        ok = "OK" if v3_pred == v3_direct else "MISMATCH"
        if v3_pred != v3_direct:
            mismatches += 1

        v3_sequence.append((p, v3_pred, diff))
        print(
            f"  {p:>4d}  {p%9:>4d}  {p%27:>5d}  {p%81:>5d}  "
            f"{rp:>12d}  {q:>8d}  {diff:>14d}  "
            f"{vd:>5d}  {v3_pred:>7d}  {r3p:>16d}  {ok:>5s}"
        )

    print(f"\n  Total primes scanned: {len(v3_sequence)}   Mismatches: {mismatches}")

    # ── Part 3: Visual sequence ──────────────────────────────────────────
    print()
    print("=" * 95)
    print("  v₃ SEQUENCE (p ≡ 2 mod 3):")
    print("=" * 95)
    for p, val, diff in v3_sequence:
        bar = "#" * val
        print(f"  p={p:>4d}  v₃={val:>3d}  |{bar}")

    # ── Part 4: Distribution ─────────────────────────────────────────────
    groups = defaultdict(list)
    for p, val, diff in v3_sequence:
        groups[val].append(p)

    print()
    print("=" * 95)
    print("  v₃ DISTRIBUTION:")
    print("=" * 95)
    for val in sorted(groups):
        ps = groups[val]
        print(f"  v₃ = {val:>2d}: {len(ps):>3d} primes  {ps}")

    # ── Part 5: Residue class analysis ───────────────────────────────────
    for mod in [9, 27, 81, 243]:
        print()
        print("=" * 95)
        print(f"  v₃ vs p mod {mod}:")
        print("=" * 95)
        for val in sorted(groups):
            ps = groups[val]
            residues = [p % mod for p in ps]
            print(f"  v₃={val}: p mod {mod} = {residues}")

    # ── Part 6: Does p mod 3^k determine v₃? ────────────────────────────
    print()
    print("=" * 95)
    print("  PERIODICITY TEST: Does p mod 3^k determine v₃(R(3p))?")
    print("=" * 95)

    for k in range(2, 8):
        mod = 3 ** k
        # Group by residue class
        residue_to_v3 = defaultdict(set)
        for p, val, diff in v3_sequence:
            residue_to_v3[p % mod].add(val)

        # Check if each residue class maps to a unique v₃
        ambiguous = {r: vals for r, vals in residue_to_v3.items() if len(vals) > 1}
        if ambiguous:
            print(f"  mod 3^{k} = {mod:>5d}: AMBIGUOUS in {len(ambiguous)} classes")
            for r in sorted(ambiguous):
                examples = [(p, val) for p, val, _ in v3_sequence if p % mod == r]
                print(f"    r={r}: v₃ values = {ambiguous[r]}   examples: {examples[:6]}")
        else:
            print(f"  mod 3^{k} = {mod:>5d}: DETERMINES v₃ perfectly! *** CLOSED FORM ***")
            mapping = {r: next(iter(vals)) for r, vals in residue_to_v3.items()}
            for r in sorted(mapping):
                print(f"    p ≡ {r} (mod {mod}) => v₃ = {mapping[r]}")
            break  # Found the period!

    # ── Part 7: Factor the diff = R(p) - (p+1)/3 ────────────────────────
    print()
    print("=" * 95)
    print("  FACTORIZATION of diff = R(p) - (p+1)/3:")
    print("=" * 95)
    for p, val, diff in v3_sequence[:20]:  # first 20 for readability
        if diff != 0:
            factors = factorint(abs(diff))
            sign = "-" if diff < 0 else "+"
            factor_str = " * ".join(f"{b}^{e}" if e > 1 else str(b) for b, e in sorted(factors.items()))
            print(f"  p={p:>4d}  diff={diff:>14d} = {sign}{factor_str}   v₃={val}")
        else:
            print(f"  p={p:>4d}  diff=0  v₃=inf")

    # ── Part 8: Algebraic expression analysis ────────────────────────────
    # diff = R(p) - (p+1)/3 = -(p-1)^2/2 + 1 - (p+1)/3
    #       = (-3(p-1)^2 + 6 - 2(p+1)) / 6
    #       = (-3p^2 + 6p - 3 + 6 - 2p - 2) / 6
    #       = (-3p^2 + 4p + 1) / 6
    print()
    print("=" * 95)
    print("  ALGEBRAIC CHECK: diff = (-3p² + 4p + 1) / 6")
    print("=" * 95)
    all_match = True
    for p, val, diff in v3_sequence:
        algebraic = (-3 * p * p + 4 * p + 1) // 6
        remainder = (-3 * p * p + 4 * p + 1) % 6
        ok = "OK" if algebraic == diff and remainder == 0 else "FAIL"
        if ok == "FAIL":
            all_match = False
            print(f"  p={p:>4d}  computed={diff}  algebraic={algebraic}  remainder={remainder}  {ok}")
    if all_match:
        print(f"  All {len(v3_sequence)} values match: diff = (-3p² + 4p + 1) / 6  ✓")
        print()
        print("  Therefore: v₃(R(3p)) = 1 + v₃((-3p² + 4p + 1) / 6)")
        print("           = 1 + v₃(-3p² + 4p + 1) - v₃(6)")
        print("           = 1 + v₃(3p² - 4p - 1) - 1    [since v₃(6) = 1]")
        print("           = v₃(3p² - 4p - 1)")
        print()
        print("  So the ENTIRE problem reduces to: v₃(3p² - 4p - 1) for primes p ≡ 2 mod 3.")

    # ── Part 9: Factor 3p² - 4p - 1 ─────────────────────────────────────
    print()
    print("=" * 95)
    print("  KEY OBJECT: 3p² - 4p - 1 and its 3-adic valuation")
    print("=" * 95)
    for p, val, diff in v3_sequence:
        expr = 3 * p * p - 4 * p - 1
        v3_expr = v3(expr)
        ok = "OK" if v3_expr == val else "FAIL"
        print(f"  p={p:>4d}  3p²-4p-1 = {expr:>14d}  v₃ = {v3_expr:>3d}  expected = {val:>3d}  {ok}")

    # ── Part 10: Discriminant and roots mod 3^k ──────────────────────────
    # 3p² - 4p - 1 ≡ 0 mod 3 iff 3p² ≡ 4p+1 mod 3 iff 0 ≡ p+1 mod 3 iff p ≡ 2 mod 3 ✓
    # So for p ≡ 2 mod 3, we always get at least one factor of 3.
    # Write p = 3k+2, then 3p²-4p-1 = 3(3k+2)²-4(3k+2)-1 = 3(9k²+12k+4)-12k-8-1
    #   = 27k²+36k+12-12k-9 = 27k²+24k+3 = 3(9k²+8k+1)
    # So v₃(3p²-4p-1) = 1 + v₃(9k²+8k+1) where p = 3k+2
    print()
    print("=" * 95)
    print("  SUBSTITUTION p = 3k+2: v₃(3p²-4p-1) = 1 + v₃(9k²+8k+1)")
    print("=" * 95)
    for p, val, diff in v3_sequence:
        k = (p - 2) // 3
        inner = 9 * k * k + 8 * k + 1
        v3_inner = v3(inner)
        predicted = 1 + v3_inner
        ok = "OK" if predicted == val else "FAIL"
        print(f"  p={p:>4d}  k={k:>4d}  9k²+8k+1 = {inner:>12d}  v₃(inner)={v3_inner:>2d}  1+v₃={predicted:>2d}  expected={val:>2d}  {ok}")

    # Now: 9k²+8k+1 mod 3: 0+2k+1 = 2k+1 mod 3
    # v₃(9k²+8k+1) ≥ 1 iff 2k+1 ≡ 0 mod 3 iff k ≡ 1 mod 3
    # i.e. p = 3k+2 with k ≡ 1 mod 3 => p ≡ 5 mod 9
    print()
    print("=" * 95)
    print("  DEPTH 2: 9k²+8k+1 mod 3 = (2k+1) mod 3")
    print("  v₃ ≥ 2 iff k ≡ 1 mod 3 iff p ≡ 5 mod 9")
    print("=" * 95)
    for p, val, diff in v3_sequence:
        k = (p - 2) // 3
        inner = 9 * k * k + 8 * k + 1
        mod3 = inner % 3
        k_mod3 = k % 3
        two_k_plus_1_mod3 = (2 * k + 1) % 3
        print(
            f"  p={p:>4d}  k={k:>3d}  k%3={k_mod3}  (2k+1)%3={two_k_plus_1_mod3}  "
            f"inner%3={mod3}  v₃(R(3p))={val}"
        )

    # Recurse: for k ≡ 1 mod 3, write k = 3j+1
    # inner = 9(3j+1)² + 8(3j+1) + 1 = 9(9j²+6j+1) + 24j+8+1
    #       = 81j² + 54j + 9 + 24j + 9 = 81j² + 78j + 18 = 3(27j² + 26j + 6)
    # So v₃(inner) = 1 + v₃(27j² + 26j + 6)
    # 27j²+26j+6 mod 3: 0+2j+0 = 2j mod 3
    # ≡ 0 mod 3 iff j ≡ 0 mod 3
    print()
    print("=" * 95)
    print("  DEPTH 3: For k ≡ 1 mod 3, k=3j+1:")
    print("  inner = 3(27j²+26j+6), so add another factor of 3 iff j ≡ 0 mod 3")
    print("=" * 95)
    for p, val, diff in v3_sequence:
        k = (p - 2) // 3
        if k % 3 != 1:
            continue
        j = (k - 1) // 3
        inner2 = 27 * j * j + 26 * j + 6
        v3_inner2 = v3(inner2)
        total = 2 + v3_inner2  # 1 (from 3p²-4p-1) + 1 (from inner) + v₃(inner2)
        # Actually: v₃(R(3p)) = 1 + v₃(inner) = 1 + 1 + v₃(inner2) = 2 + v₃(inner2)
        ok = "OK" if total == val else "FAIL"
        print(
            f"  p={p:>4d}  k={k:>3d}  j={j:>3d}  j%3={j%3}  "
            f"27j²+26j+6={inner2:>10d}  v₃={v3_inner2}  total={total}  expected={val}  {ok}"
        )

    print()
    print("=" * 95)
    print("  SUMMARY: Recursive 3-adic descent")
    print("=" * 95)
    print("  v₃(R(3p)) = v₃(3p² - 4p - 1)  for primes p ≡ 2 mod 3")
    print()
    print("  Write p = 3k+2:")
    print("    3p²-4p-1 = 3·(9k²+8k+1)")
    print("    v₃ = 1 + v₃(9k²+8k+1)")
    print()
    print("  9k²+8k+1 ≡ 2k+1 (mod 3)")
    print("    If k ≢ 1 (mod 3) [i.e. p ≢ 5 (mod 9)]: v₃(R(3p)) = 1")
    print("    If k ≡ 1 (mod 3) [i.e. p ≡ 5 (mod 9)]: write k=3j+1, descend further.")
    print()
    print("  For k=3j+1: 9k²+8k+1 = 3·(27j²+26j+6)")
    print("    27j²+26j+6 ≡ 2j (mod 3)")
    print("    If j ≢ 0 (mod 3): v₃(R(3p)) = 2")
    print("    If j ≡ 0 (mod 3): descend further.")
    print()
    print("  CONJECTURE: This generates an infinite recursive descent,")
    print("  and v₃(R(3p)) = depth at which the descent terminates.")
    print("  Termination condition at each level: a linear form ≢ 0 mod 3.")


if __name__ == "__main__":
    main()
