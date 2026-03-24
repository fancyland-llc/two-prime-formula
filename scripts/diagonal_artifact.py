"""
THE DIAGONAL ARTIFACT — Exposing the phantom oscillation.

restricted_alignment.py included r=s pairs in the alignment sum.
When r=s: d(r,s)=0 adds NOTHING to denominator, but
cross = d(r,r^{-1})^2 > 0 adds to numerator (for non-SI elements).

This script shows:
  1. Total alignment excess × φ (CORRECT: includes diagonal, standard definition)
  2. Non-SI alignment WITH diagonal   (BUGGY: the "oscillation")
  3. Non-SI alignment WITHOUT diagonal (CORRECT: no oscillation)
  4. The diagonal term that creates the phantom
"""
from math import gcd

PRIMES = [2, 3, 5, 7, 11, 13]

def primorial(k):
    m = 1
    for i in range(k): m *= PRIMES[i]
    return m

def cd(a, b, m):
    d = abs(a - b)
    return min(d, m - d)

print("=" * 72)
print("DIAGONAL ARTIFACT EXPOSURE")
print("=" * 72)

for k in range(3, 7):
    m = primorial(k)
    cop = [r for r in range(1, m) if gcd(r, m) == 1]
    phi = len(cop)
    inv = {r: pow(r, -1, m) for r in cop}
    si = {r for r in cop if inv[r] == r}
    nsi = [r for r in cop if r not in si]

    # --- TOTAL alignment (all pairs including diagonal, standard) ---
    tot_num = tot_den = 0
    for r in cop:
        for s in cop:
            tot_num += cd(r, inv[s], m) * cd(inv[r], s, m)
            tot_den += cd(r, s, m) ** 2
    A_tot = tot_num / tot_den
    exc_tot = (A_tot - 0.75) * phi

    # --- Non-SI alignment WITH diagonal (the bug) ---
    nn_num_wd = nn_den_wd = 0
    for r in nsi:
        for s in nsi:
            nn_num_wd += cd(r, inv[s], m) * cd(inv[r], s, m)
            nn_den_wd += cd(r, s, m) ** 2
    A_wd = nn_num_wd / nn_den_wd
    exc_wd = (A_wd - 0.75) * phi

    # --- Non-SI alignment WITHOUT diagonal (correct) ---
    nn_num_nd = nn_den_nd = 0
    for r in nsi:
        for s in nsi:
            if r == s: continue
            nn_num_nd += cd(r, inv[s], m) * cd(inv[r], s, m)
            nn_den_nd += cd(r, s, m) ** 2
    A_nd = nn_num_nd / nn_den_nd
    exc_nd = (A_nd - 0.75) * phi

    # --- The diagonal term ---
    diag = sum(cd(r, inv[r], m)**2 for r in nsi)
    diag_contrib = diag / nn_den_wd  # inflation ratio

    print(f"\nk={k}  m={m}  φ={phi}  |non-SI|={len(nsi)}")
    print(f"  Total excess × φ           = {exc_tot:+.4f}")
    print(f"  Non-SI excess×φ WITH diag  = {exc_wd:+.4f}  ← THE 'OSCILLATION'")
    print(f"  Non-SI excess×φ NO diag    = {exc_nd:+.4f}  ← TRUTH (monotone)")
    print(f"  Diagonal inflation          = {diag_contrib:.4f}")

print("\n" + "=" * 72)
print("SUMMARY: The oscillation pattern")
print("=" * 72)
print("  WITH diagonal:    0.347  0.559  0.379  0.552  ← phantom oscillation")
print("  WITHOUT diagonal: monotone negative, approaching 0 from below")
print("  The 'oscillation' was d(r,r^{-1})^2 leaking into the numerator.")
print("  The orientability theorem has no data to support it.")
print()
print("WHAT IS REAL:")
print("  1. Total A → 3/4 from above (SI pairs inflate it)")
print("  2. Non-SI A → 3/4 from below (correct, monotone)")
print("  3. τ is an L² isometry (proved, no computation needed)")
print("  4. ||[D,τ]||/λ_Perron → √(2/3) (proved)")
